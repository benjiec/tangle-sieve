import csv
import gzip
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np
from Bio.PDB import MMCIFIO, PDBParser

from sieve.alphafold_interface import run
from sieve.alphafold_pdockq2 import Residue
from sieve.alphafold_result_format import PatchInput
from sieve.interface import monoub_nzf
from sieve.interface.registry import resolve
from sieve.patch_description_summary import PatchDescriptions


FIXTURE = Path(__file__).resolve().parents[1] / 'fixtures' / 'monoub_nzf' / '3A9K.pdb.gz'


def crystal(ub='A'):
    with gzip.open(FIXTURE, 'rt') as stream:
        model = PDBParser(QUIET=True).get_structure('3A9K', stream)[0]
    for chain in list(model):
        if chain.id not in ('C', ub):
            model.detach_child(chain.id)
    return model


def patch_row(model, pair=('C', 'A'), selections=None):
    row = {'source': 'fixture', 'model': 0}
    for i, chain in enumerate(pair, 1):
        numbers = selections[chain] if selections else (r.id[1] for r in model[chain])
        row[f'chain {i}'] = chain
        row[f'interface residues {i}'] = ','.join(map(str, numbers))
    return row


def classify(model, ub='A', *, selections=None, reverse=False, codes=None):
    row = patch_row(model, (ub, 'C') if reverse else ('C', ub), selections=selections)
    return monoub_nzf.classify_interface(row, (model, codes or {}, [], {}),
                                         {'C': 'TAB2_NZF', ub: 'mono_Ub'}, chains=('C', ub))


def turn_ub(model, axis, degrees):
    theta = np.radians(degrees)
    a, b = [i for i in range(3) if i != axis]
    rotation = np.eye(3)
    rotation[a, a] = rotation[b, b] = np.cos(theta)
    rotation[a, b], rotation[b, a] = -np.sin(theta), np.sin(theta)
    center = model['A'][44]['CA'].coord.copy()
    for atom in model['A'].get_atoms():
        atom.coord = (atom.coord - center) @ rotation + center


def as_cif(model):
    writer = MMCIFIO()
    writer.set_structure(model)
    stream = StringIO()
    writer.save(stream)
    return stream.getvalue()


def unscored_patch(model):
    row = patch_row(model)
    descriptions = PatchDescriptions({('fixture', 0): as_cif(model)}, None)
    residues = {c.id: [Residue(c.id, r.id[1], -1, 85.0, tuple(r['CA'].coord)) for r in c]
                for c in model}
    mapped, _ = monoub_nzf.map_domains(model, ('C', 'A'))
    return monoub_nzf.score_patch(row, descriptions, mapped, (residues, None))


class MonoUbNzfTests(TestCase):
    def test_held_out_crystal_and_other_face(self):
        model = crystal()
        result = classify(model)
        self.assertEqual(result.interface, 'Canonical')
        self.assertEqual(result, classify(model, reverse=True))
        self.assertEqual(result.sides['C']['candidate face'], 'NZF distal')
        self.assertEqual(result.sides['A']['candidate face'], 'Ub Ile44 patch (distal-like)')
        self.assertEqual(result.sides['C']['monoub_nzf_span'], '691–710')
        self.assertEqual(result.settings['monoub_nzf_contact_recall'], 1.0)
        codes = {('C', n): 'E' for n in (691, 692, 699, 700)}
        self.assertTrue(classify(model, codes=codes).sides['C']['monoub_nzf_secondary'].startswith('EE'))
        for atom in model.get_atoms():
            atom.transform(np.diag([-1, -1, 1]), np.array([17, 0, 31]))
        self.assertEqual(classify(model), result)

        proximal = classify(crystal('B'), 'B')
        self.assertEqual(proximal.interface, 'Variant')
        self.assertEqual(proximal.sides['C']['face status'], 'assigned')
        self.assertEqual(proximal.sides['C']['candidate face'], 'NZF proximal')
        self.assertEqual(proximal.sides['B']['candidate face'], 'Ub Ile44 patch (proximal-like)')
        self.assertEqual(proximal.settings['monoub_nzf_proximal_recall'], 1.0)

    def test_rotations_preserving_the_face_are_canonical(self):
        for degrees in (15, 25):
            with self.subTest(degrees=degrees):
                model = crystal()
                turn_ub(model, 1, degrees)
                result = classify(model)
                self.assertEqual(result.interface, 'Canonical')
                self.assertEqual(result.sides['C']['face status'], 'assigned')
                self.assertIn('674/44=3.', result.settings['monoub_nzf_anchor_distances'])
                self.assertIn('675/44=3.', result.settings['monoub_nzf_anchor_distances'])

    def test_off_face_and_competing_footprints(self):
        model = crystal()
        ub = model['A']
        # Bring the Ub tail into contact with the NZF in place of the Ile44 patch.
        translation = ub[44]['CA'].coord - ub[72]['CA'].coord
        for atom in ub.get_atoms():
            atom.coord += translation
        result = classify(model)
        self.assertEqual(result.interface, 'Atypical')
        self.assertEqual(result.sides['C']['face status'], 'outside known faces')
        self.assertEqual(result.sides['A']['candidate face'], 'none')

        anchors = {(674, 44): 4.5, (675, 44): 4.5, (681, 44): 4.5, (685, 47): 4.5}
        label, face, status = monoub_nzf.face_call(anchors, {}, {'distal': 0.5, 'proximal': 0.5}, anchors, ())
        self.assertIsNone(label)
        self.assertIsNone(face)
        self.assertEqual(status, 'ambiguous face footprint')

    def test_relaxed_anchor_and_discovery_patch_ownership(self):
        model = crystal()
        ub = model['A'][44]
        anchor = model['C'][698]
        a, b = min(((a, b) for a in anchor for b in ub), key=lambda pair: pair[0] - pair[1])
        direction = (a.coord - b.coord) / (a - b)
        for atom in anchor:
            atom.coord += direction * 1.3
        moved = classify(model)
        self.assertEqual(moved.interface, 'Variant')
        self.assertEqual(moved.sides['C']['face status'], 'partial footprint')

        sparse = classify(crystal(), selections={'C': [697, 698], 'A': [44]})
        self.assertIsNone(sparse.interface)
        self.assertEqual(sparse.sides['C']['face status'], 'sparse face footprint')
        distant = classify(crystal(), selections={'C': [697, 698], 'A': [25]})
        self.assertIsNone(distant.interface)
        self.assertEqual(distant.sides['A']['face status'], 'no tight contacts')

    def test_missing_atoms_and_ambiguous_domain_mapping(self):
        model = crystal()
        model['A'][44].detach_child('CD1')
        result = classify(model)
        self.assertIsNone(result.interface)
        self.assertEqual(result.sides['A']['face status'], 'missing anchor atoms')

        model = crystal()
        model['C'].detach_child((' ', 695, ' '))
        result = classify(model)
        self.assertIsNone(result.interface)
        self.assertEqual(result.sides['C']['face status'], 'incomplete domain coordinates')

        model = crystal()
        for residue in list(model['C']):
            duplicate = residue.copy()
            duplicate.id = (' ', residue.id[1] + 1000, ' ')
            model['C'].add(duplicate)
        result = classify(model)
        self.assertIsNone(result.interface)
        self.assertEqual(result.sides['C']['face status'], 'ambiguous domain mapping')

        model = crystal()
        model['C'][693].resname = 'ALA'
        self.assertEqual(classify(model).sides['C']['face status'], 'NZF cysteine motif unresolved')

    def test_flank_does_not_supply_chemistry_or_confidence(self):
        model = crystal()
        baseline = unscored_patch(model)
        self.assertIsNone(baseline['pDockQ2 max'])
        self.assertGreater(baseline['pDockQ2 contact count'], 0)
        self.assertTrue(monoub_nzf.feasibility(baseline))

        flank = model['A'][44].copy()
        flank.id = (' ', 850, ' ')
        model['C'].add(flank)
        result = classify(model)
        self.assertIn('850/44=', result.settings['monoub_nzf_flanking_contacts'])
        self.assertEqual(result.interface, 'Canonical')
        flank_only = classify(model, selections={'C': [850], 'A': [44]})
        self.assertIsNone(flank_only.interface)
        self.assertEqual(flank_only.sides['C']['face status'], 'outside NZF core')

        embedded = unscored_patch(model)
        self.assertEqual(embedded['steric overlap candidates'], baseline['steric overlap candidates'])
        self.assertEqual(embedded['nonpolar contacts'], baseline['nonpolar contacts'])
        self.assertLessEqual(embedded['total buried surface area'], baseline['total buried surface area'])
        self.assertIsNone(embedded['pDockQ2 max'])

    def test_registry_and_tall_tsv(self):
        profile, oriented = resolve(('A', 'C'), {'A': 'mono_Ub', 'C': 'TAB2_NZF'})
        self.assertEqual((profile.name, oriented), ('monoub_nzf', ('C', 'A')))
        model = crystal()
        with TemporaryDirectory() as directory:
            source = Path(directory) / 'model.cif'
            source.write_text(as_cif(model))
            output = source.with_suffix('.tsv')
            full_data = source.with_suffix('.json')
            tokens = [(c.id, r.id[1]) for c in model for r in c]
            full_data.write_text(json.dumps({'token_chain_ids': [c for c, _ in tokens],
                                             'token_res_ids': [n for _, n in tokens],
                                             'pae': [[1] * len(tokens) for _ in tokens]}))
            self.assertEqual(run([PatchInput(str(source))], output, chains=('A', 'C'),
                                 domains=('A:mono_Ub', 'C:TAB2_NZF'), full_data=full_data), 0)
            with output.open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
        self.assertEqual(len(rows), 2)
        self.assertEqual({row['interface_family'] for row in rows}, {'monoub_nzf'})
        self.assertEqual({row['interface'] for row in rows}, {'Canonical'})
        self.assertEqual({row['monoub_nzf_rule'] for row in rows}, {'faces-v2'})
        self.assertTrue(all(not any('rmsd' in column for column in row) for row in rows))
        self.assertEqual({row['distance cutoff'] for row in rows}, {'10.000000'})
        self.assertEqual({row['pDockQ2 distance cutoff'] for row in rows}, {'8.000000'})
        self.assertEqual({row['tight-contact cutoff'] for row in rows}, {'4.500000'})
        self.assertEqual({row['candidate face'] for row in rows},
                         {'Ub Ile44 patch (distal-like)', 'NZF distal'})
        self.assertEqual({row['domain'] for row in rows}, {'mono_Ub', 'TAB2_NZF'})
