import csv
import gzip
import json
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

import numpy as np
from Bio.PDB import MMCIFIO, PDBParser

from sieve.alphafold_interface import COLUMNS, run
from sieve.alphafold_result_format import PatchInput
from sieve.interface import coiled_coil as coil
from sieve.interface.experimental import load_prepared_model
from sieve.interface.registry import resolve


FIXTURES = Path(__file__).resolve().parents[1] / 'fixtures' / 'coiled_coil'


def structure(pdb):
    with gzip.open(FIXTURES / f'{pdb}.pdb.gz', 'rt') as stream:
        model = PDBParser(QUIET=True).get_structure(pdb, stream)[0]
    with (FIXTURES / 'dssp.tsv').open() as stream:
        segments = []
        for index, row in enumerate(csv.DictReader(stream, delimiter='\t'), 1):
            if row['pdb'] == pdb:
                start, end = int(row['start']), int(row['end'])
                segments.append(dict(chain=row['chain'], code=row['code'], start=start, end=end,
                                     residues=list(range(start, end + 1)), label=f'segment{index}'))
    codes = {(s['chain'], n): s['code'] for s in segments for n in range(s['start'], s['end'] + 1)}
    return model, codes, segments, {'status': 'assigned'}


def patch_row(model, chains):
    row = {}
    for side, chain in enumerate(chains, 1):
        row[f'chain {side}'] = chain
        row[f'interface residues {side}'] = ','.join(str(r.id[1]) for r in model[chain])
    return row


def classify(fixture, *, reverse=False, row=None):
    model = fixture[0]
    chains = tuple(chain.id for chain in model)
    if reverse:
        chains = chains[::-1]
    return coil.classify_interface(row or patch_row(model, chains), fixture,
                                   dict.fromkeys(chains, 'coil'), chains=chains)


class CoiledCoilTests(TestCase):
    def test_solved_controls_and_chain_swaps(self):
        examples = (
            ('1FOS', 'Canonical', 'parallel', 52),
            ('1R48', 'Canonical', 'antiparallel', 35),
            ('1ROP', 'Canonical', 'antiparallel', 64),
            ('2HHB', 'Atypical', 'no complementary packing', 36),
        )
        for pdb, label, status, count in examples:
            with self.subTest(pdb=pdb):
                fixture = structure(pdb)
                result = classify(fixture)
                self.assertEqual(result.interface, label)
                self.assertEqual(result, classify(fixture, reverse=True))
                self.assertTrue(all(status in side['face status'] for side in result.sides.values()))
                chains = tuple(chain.id for chain in fixture[0])
                _, pairs = coil.patch_contacts(patch_row(fixture[0], chains), fixture)
                self.assertEqual(len(pairs), count)
        rop = classify(structure('1ROP'))
        self.assertEqual(rop.sides['B']['candidate face'], 'α 3–28 + α 32–55 (loop-linked)')

    def test_polyproline_and_structured_or_unresolved_connectors(self):
        fixture = structure('1ROP')
        codes = fixture[1]
        for code, label, status in (
            ('P', 'Canonical', 'assigned'),
            ('E', 'Atypical', 'structured connector'),
            ('B', 'Atypical', 'structured connector'),
            ('G', 'Atypical', 'structured connector'),
            ('I', 'Atypical', 'structured connector'),
            ('?', None, 'connector unresolved'),
        ):
            with self.subTest(code=code):
                codes['B', 30] = code
                result = classify(fixture)
                self.assertEqual(result.interface, label)
                self.assertTrue(result.sides['B']['face status'].startswith(status))
        del codes['B', 30]
        self.assertIsNone(classify(fixture).interface)
        codes['B', 30] = 'T'
        for atom in fixture[0]['B'][30]:
            atom.coord += (100, 0, 0)
        result = classify(fixture)
        self.assertIsNone(result.interface)
        self.assertTrue(result.sides['B']['face status'].startswith('connector unresolved'))

    def test_axial_shift_preserves_orientation_but_disrupts_packing(self):
        fixture = structure('1R48')
        model = fixture[0]
        helix = coil.Helix('B', 5, 30)
        direction = coil.helix_axis(model, helix, helix.residues)
        for atom in model['B'].get_atoms():
            atom.coord += 1.5 * direction
        result = classify(fixture)
        self.assertEqual(result.interface, 'Atypical')
        self.assertIn('antiparallel', result.sides['B']['face status'])
        self.assertTrue(result.sides['B']['face status'].startswith('no complementary packing'))

    def test_sparse_and_unassigned_contacts(self):
        model, codes, segments, status = structure('1FOS')
        row = patch_row(model, ('E', 'F'))
        row['interface residues 1'] = '165,166'
        sparse = classify((model, codes, segments, status), row=row)
        self.assertIsNone(sparse.interface)
        self.assertEqual(sparse.sides['E']['face status'], 'insufficient helical contact span')
        codes['F', 293] = '?'
        unresolved = classify((model, codes, segments, status))
        self.assertIsNone(unresolved.interface)
        self.assertTrue(unresolved.sides['F']['face status'].startswith('unassigned contact structure'))
        unavailable = classify((model, {}, [], {'status': 'unavailable', 'reason': 'DSSP disabled'}))
        self.assertEqual(unavailable.sides['F']['face status'], 'DSSP disabled')
        self.assertIsNone(unavailable.interface)

    def test_angle_boundaries_and_partial_or_missing_packing(self):
        for angle, direction in ((30.0, 'parallel'), (30.01, 'off-axis'), (90.0, 'off-axis'),
                                 (149.99, 'off-axis'), (150.0, 'antiparallel')):
            self.assertEqual(coil.HelixContact((), (), angle, ()).orientation, direction)
        fixture = structure('1FOS')
        helices = coil.Helix('E', 140, 196), coil.Helix('F', 267, 321)
        layer = frozenset(zip(helices, (165, 289)))
        with patch.object(coil, 'packing', return_value=({layer}, set(helices), False)):
            self.assertEqual(classify(fixture).interface, 'Variant')
        with patch.object(coil, 'packing', return_value=(set(), set(helices), True)):
            self.assertIsNone(classify(fixture).interface)
        with patch.object(coil, 'helix_axis', side_effect=iter((np.eye(3)[0], np.eye(3)[1]))):
            self.assertEqual(classify(fixture).interface, 'Atypical')

    def test_overlapping_and_successive_contacts(self):
        alpha = coil.Helix('A', 1, 80)
        partners = tuple(coil.Helix('B', start, start + 19) for start in (1, 31, 61))
        for base_positions, groups in (
            ((1, 31, 61), {frozenset((0,)), frozenset((1,)), frozenset((2,))}),
            ((1, 2, 3), {frozenset((0, 1, 2))}),
            ((1, 2, 61), {frozenset((0, 1)), frozenset((2,))}),
            ((1, 10, 20), {frozenset((0, 1)), frozenset((1, 2))}),
        ):
            with self.subTest(base_positions=base_positions):
                model = {'A': {n: {'CA': SimpleNamespace(coord=np.array((0, 0, 1.5 * n)))}
                               for n in alpha.residues}, 'B': {}}
                contacts = []
                for partner, position in zip(partners, base_positions):
                    for index, n in enumerate(partner.residues):
                        model['B'][n] = {'CA': SimpleNamespace(coord=np.array((5, 0, 1.5 * (position + index))))}
                    contacts.append(coil.HelixContact((alpha, partner),
                                                      (set(range(position, position + 20)), set(partner.residues)),
                                                      0.0, (28.5, 28.5)))
                self.assertEqual(set(coil.contact_groups(model, contacts)), groups)

    def test_tall_export_and_independent_scoring(self):
        original = structure('1ROP')
        model, codes, segments, status = original
        profile, _ = resolve(('A', 'B'), {'A': 'coil', 'B': 'coil'})
        self.assertEqual(profile.name, 'loop_linked_coiled_coil')
        for atom in model.get_atoms():
            atom.bfactor = 90.0
        writer = MMCIFIO()
        writer.set_structure(model)
        stream = StringIO()
        writer.save(stream)
        tokens = [(c.id, r.id[1]) for c in model for r in c]
        with TemporaryDirectory() as directory:
            source = Path(directory) / 'model.cif'
            source.write_text(stream.getvalue())
            output = source.with_suffix('.tsv')
            full_data = source.with_suffix('.json')
            full_data.write_text(json.dumps({'token_chain_ids': [c for c, _ in tokens],
                                             'token_res_ids': [n for _, n in tokens],
                                             'pae': [[1] * len(tokens) for _ in tokens]}))
            outputs = []
            for connector_code in ('T', 'E'):
                codes['B', 30] = connector_code
                with patch('sieve.patch_description_summary.load_secondary', return_value=original):
                    self.assertEqual(run([PatchInput(str(source))], output, chains=('A', 'B'),
                                         domains=('A:coil', 'B:coil'), full_data=full_data), 0)
                with output.open() as f:
                    reader = csv.DictReader(f, delimiter='\t')
                    self.assertEqual(reader.fieldnames, [*COLUMNS, 'face status'])
                    outputs.append(list(reader))
            codes['B', 30] = 'T'
            with patch('sieve.patch_description_summary.load_secondary', return_value=original):
                self.assertEqual(run([PatchInput(str(source))], output, chains=('A', 'B'),
                                     domains=('A:coil', 'B:coil'), experimental=True), 0)
            with output.open() as f:
                experimental = list(csv.DictReader(f, delimiter='\t'))
        for rows, label in zip(outputs, ('Canonical', 'Atypical')):
            self.assertEqual(len(rows), 2)
            self.assertEqual(len({r['patch_id'] for r in rows}), 1)
            self.assertEqual({r['interface'] for r in rows}, {label})
            self.assertEqual({r['pDockQ2 distance cutoff'] for r in rows}, {'8.000000'})
            self.assertEqual({r['tight-contact cutoff'] for r in rows}, {'4.500000'})
        for first, second in zip(*outputs):
            for column in ('confidence', 'chemical feasibility', 'pDockQ2 to partner'):
                self.assertEqual(first[column], second[column])
        for predicted, observed in zip(outputs[0], experimental, strict=True):
            for column in ('patch_id', 'chain', 'region', 'contact count', 'tight-contact residues',
                           'total buried surface area', 'nonpolar contacts', 'steric overlap candidates',
                           'chemical feasibility', 'interface', 'candidate face', 'face status'):
                self.assertEqual(predicted[column], observed[column], column)
            self.assertNotEqual(predicted['confidence'], 'NULL')
            self.assertEqual(observed['confidence'], 'NULL')
            for column in ('region mean pLDDT', 'pDockQ2 to partner', 'iptm', 'ptm'):
                self.assertEqual(observed[column], '', column)

    def test_experimental_input_validation(self):
        model = structure('1ROP')[0]

        def text_for_model():
            writer = MMCIFIO()
            writer.set_structure(model)
            stream = StringIO()
            writer.save(stream)
            return stream.getvalue()

        model['A'].detach_child((' ', 2, ' '))
        model['A'][3].detach_child('CB')
        loaded = load_prepared_model(text_for_model())
        self.assertEqual([residue.id[1] for residue in loaded['A']][:3], [1, 3, 4])
        self.assertNotIn('CB', loaded['A'][3])
        model['A'][3].id = (' ', 3, 'A')
        with self.assertRaisesRegex(ValueError, 'expected construct numbering'):
            load_prepared_model(text_for_model())
        model['A'][(' ', 3, 'A')].id = (' ', 3, ' ')
        model['A'][3].resname = 'MSE'
        with self.assertRaisesRegex(ValueError, 'unsupported experimental residue'):
            load_prepared_model(text_for_model())
        model['A'][3].resname = 'LYS'
        model['A'][3]['CA'].set_altloc('A')
        with self.assertRaisesRegex(ValueError, 'choose a conformer'):
            load_prepared_model(text_for_model())
