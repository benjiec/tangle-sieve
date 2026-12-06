import csv
from itertools import groupby
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from Bio.PDB import Atom, Chain, MMCIFIO, Model, Residue
import numpy as np

from sieve.alphafold_interface import run
from sieve.alphafold_result_format import PatchInput
from sieve.interface import domain, ring_ubc
from sieve.interface.measurements import pdockq2_confidence
from sieve.interface.registry import resolve


FIXTURES = Path(__file__).resolve().parents[1] / 'fixtures' / 'ring_ubc'


def crystal(pdb='3HCT', pair='AB'):
    """Load deposited Cα/4.5 Å contact-residue atoms and mkdssp 4.6.1 assignments."""
    model = Model.Model(0)
    codes, segments = {}, []
    records = json.loads((FIXTURES / f'{pdb}_{pair}.json').read_text())
    for chain_id, chain_records in groupby(records, key=lambda record: record[0]):
        chain = Chain.Chain(chain_id)
        model.add(chain)
        for code, segment in groupby(chain_records, key=lambda record: record[3]):
            numbers = []
            for _, number, name, _, atoms in segment:
                residue = Residue.Residue((' ', number, ' '), name, '')
                chain.add(residue)
                for atom, xyz in atoms.items():
                    residue.add(Atom.Atom(atom, np.array(xyz), 90., 1., ' ', atom, 0, element=atom[0]))
                numbers.append(number)
                codes[chain_id, number] = code
            segments.append({'chain': chain_id, 'code': code, 'start': numbers[0], 'end': numbers[-1],
                             'residues': numbers, 'label': f'{code}{numbers[0]}'})
    return model, codes, segments, {'status': 'assigned'}


def classify(structure, pair='AB', subsets=None, *, reverse=False):
    model = structure[0]
    if subsets is None:
        subsets = {chain: [r.id[1] for r in model[chain]] for chain in pair}
    row = {}
    for side, chain in enumerate(pair[::-1] if reverse else pair, 1):
        row[f'chain {side}'] = chain
        row[f'interface residues {side}'] = ','.join(map(str, subsets[chain]))
    return ring_ubc.classify_interface(row, structure, dict(zip(pair, ('RING', 'Ubc13'))), chains=pair)


class RingUbcTests(TestCase):
    def test_crystal_reference_footprints(self):
        for pdb, pair, spans, contacts in (
            ('3HCT', 'AB', 'alpha=91-101,beta3=118-119', 'loop1=6,alpha1_to_loop1=5,alpha=4'),
            ('3HCU', 'AB', 'alpha=91-99,beta3=118-119', 'loop1=6,alpha1_to_loop1=5,alpha=2'),
            ('3HCU', 'CD', 'alpha=91-96', 'loop1=5,alpha1_to_loop1=4,alpha=2'),
        ):
            with self.subTest(pdb=pdb, pair=pair):
                structure = crystal(pdb, pair)
                result = classify(structure, pair)
                self.assertEqual(classify(structure, pair, reverse=True), result)
                self.assertEqual(result.interface, 'Canonical')
                ring, ubc = (result.sides[chain] for chain in pair)
                self.assertTrue(ring['ring_ubc_spans'].endswith(spans))
                self.assertEqual(ring['ring_ubc_contacts'], contacts)
                self.assertEqual(ring['candidate face'], 'RING loop 1 + central alpha')
                self.assertEqual(ubc['ring_ubc_spans'], 'alpha1=6-17')
                self.assertEqual(ubc['candidate face'], 'Ubc alpha1')

    def test_classifies_the_current_patch_and_counts_distinct_residues(self):
        structure = crystal()
        for ring, ubc, expected, status in (
            ((72, 74, 97, 101), (7, 10, 64, 97), 'Canonical', 'assigned'),
            ((72, 74), (7, 10), 'Variant', 'insufficient RING footprint'),
            ((72, 74, 97, 101), (7, 64, 97), None, 'insufficient RING footprint'),
            ((74, 97, 101), (7, 10, 64, 97), 'Variant', 'insufficient RING footprint'),
            ((72, 74, 97), (7, 10, 64, 97), 'Variant', 'insufficient RING footprint'),
            ((97, 101), (64, 97), 'Atypical', 'insufficient RING footprint'),
            ((97, 101), (64,), None, 'insufficient RING footprint'),
            ((93,), (6,), None, 'no tight contacts'),
        ):
            with self.subTest(ring=ring, ubc=ubc):
                result = classify(structure, subsets={'A': ring, 'B': ubc})
                self.assertEqual(result.interface, expected)
                self.assertEqual(result.sides['A']['face status'], status)

    def test_flanking_helix_and_ambiguous_core(self):
        model, codes, segments, status = structure = crystal()
        segments.insert(0, {'chain': 'A', 'code': 'H', 'start': 55, 'end': 59})
        codes.update({('A', number): 'H' for number in range(55, 60)})
        self.assertEqual(classify(structure).interface, 'Canonical')

        for residue in list(model['A']):
            offset = 200
            extra = residue.copy()
            number = residue.id[1]
            extra.id = (' ', number + offset, ' ')
            for atom in extra:
                atom.coord += (0, 100, 0)
            model['A'].add(extra)
            codes['A', number + offset] = codes['A', number]
        segments.extend({**segment, 'start': segment['start'] + offset, 'end': segment['end'] + offset}
                        for segment in list(segments) if segment['chain'] == 'A')
        result = classify(structure)
        self.assertEqual(result.interface, 'Variant')
        self.assertEqual(result.sides['A']['face status'], 'RING core unresolved')

    def test_central_helix_contacts_to_alpha1_do_not_count_for_the_second_contact(self):
        contacts = dict.fromkeys(((72, 7), (74, 10), (97, 7), (101, 10)), 3.0)
        with patch('sieve.interface.ring_ubc.heavy_contacts', return_value=contacts):
            result = classify(crystal())
        self.assertEqual(result.interface, 'Variant')
        self.assertEqual(result.sides['A']['ring_ubc_contacts'], 'loop1=2,alpha1_to_loop1=2,alpha=0')

    def test_unavailable_or_incomplete_alpha1(self):
        model, codes, segments, status = structure = crystal()
        del codes['B', 6]
        result = classify(structure)
        self.assertIsNone(result.interface)
        self.assertEqual(result.sides['B']['face status'], 'Ubc alpha1 unresolved')
        result = classify((model, {}, [], {'status': 'unavailable', 'reason': 'DSSP unavailable'}))
        self.assertIsNone(result.interface)
        self.assertEqual({side['face status'] for side in result.sides.values()}, {'DSSP unavailable'})

    def test_registry_and_tall_tsv(self):
        profile, oriented = resolve(('B', 'A'), {'A': 'RING', 'B': 'Ubc13'})
        self.assertEqual(oriented, ('A', 'B'))
        self.assertIs(profile.confidence, pdockq2_confidence)
        self.assertIs(profile.feasibility, domain.feasibility)
        structure = crystal()
        model = structure[0]
        with TemporaryDirectory() as directory:
            source = Path(directory) / 'model.cif'
            output = source.with_suffix('.tsv')
            scores = source.with_suffix('.json')
            writer = MMCIFIO()
            writer.set_structure(model)
            writer.save(str(source))
            tokens = [(chain.id, residue.id[1]) for chain in model for residue in chain]
            scores.write_text(json.dumps({'token_chain_ids': [c for c, _ in tokens],
                                          'token_res_ids': [n for _, n in tokens],
                                          'pae': [[1] * len(tokens) for _ in tokens]}))
            with patch('sieve.patch_description_summary.load_secondary', return_value=structure):
                self.assertEqual(run([PatchInput(str(source))], output, chains=('B', 'A'),
                                     domains=('A:RING', 'B:Ubc13'), full_data=scores), 0)
            with output.open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
        canonical = [row for row in rows if row['interface'] == 'Canonical']
        self.assertEqual({row['interface_family'] for row in rows}, {'ring_ubc'})
        self.assertEqual([(row['chain'], row['candidate face']) for row in canonical],
                         [('A', 'RING loop 1 + central alpha'), ('B', 'Ubc alpha1')])
        self.assertEqual({row['face status'] for row in canonical}, {'assigned'})
        self.assertEqual(canonical[1]['ring_ubc_spans'], 'alpha1=6-17')
