import csv
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from Bio.PDB import MMCIFIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np

from sieve.alphafold_interface import run
from sieve.alphafold_result_format import PatchInput
from sieve.alphafold_secondary import load_secondary
from sieve.interface import domain, tir
from sieve.interface.measurements import pdockq2_confidence
from sieve.interface.registry import resolve
from sieve.interface_description import protein_residues
from tests.sieve.test_alphafold_overlap import fixture


STRAND_STARTS = (1, 10, 19, 28, 37)
FACE_RESIDUES = {'BB': (13, 14, 15), 'EE': (40, 41, 42), 'BC': (22, 23, 24),
                 'CD': (31, 32, 33), 'none': (4, 5, 6)}


def synthetic_fold(left=(), right=(), *, offset=0):
    """Two synthetic parallel sheets with optional tight contacts at selected positions."""
    points = np.array([(80, 0, number * 10) for number in range(1, 46)], dtype=float)
    codes = {n: '-' for n in range(1, 46)}
    for start, column in zip(STRAND_STARTS, (1, 0, 2, 3, 4)):
        for i in range(3):
            points[start + i - 1] = (column * 4.5, i * 3.3, 0)
            codes[start + i] = 'E'
    for n in (5, 6, 7, 16, 17, 18, 22, 23, 24, 25, 32, 33, 34, 41, 42, 43):
        codes[n] = 'H'

    with patch('tests.sieve.test_alphafold_overlap.POINTS', points):
        cif = fixture([('A', 'A' * 45, [0, 0, 0]), ('B', 'A' * 45, [300, 0, 0])], auth_offset=offset)
    data = MMCIF2Dict(io.StringIO(cif))
    atom = '_atom_site.'
    for chain, selection, y in (('A', left, 0), ('B', right, 3)):
        positions = {number: (900 + 3 * index, y, 0) for index, number in enumerate(selection)}
        for i, (label, number, name) in enumerate(zip(data[atom + 'label_asym_id'],
                                                       data[atom + 'label_seq_id'],
                                                       data[atom + 'label_atom_id'])):
            if label == chain and int(number) in positions:
                x, y0, z = positions[int(number)]
                data[atom + 'Cartn_x'][i] = str(x - (name == 'N'))
                data[atom + 'Cartn_y'][i] = str(y0 + (name == 'O'))
                data[atom + 'Cartn_z'][i] = str(z)
    stream = io.StringIO()
    writer = MMCIFIO()
    writer.set_dict(data)
    writer.save(stream)
    return stream.getvalue(), {(chain, n + offset): code for chain in 'AB' for n, code in codes.items()}


def classify(left, right, *, offset=0, reverse=False, change_codes=None):
    cif, codes = synthetic_fold(left, right, offset=offset)
    if change_codes:
        codes.update(change_codes)
    model = load_secondary(cif, None)[0]
    selected = dict(zip('AB', (left, right)))
    chains = ('B', 'A') if reverse else ('A', 'B')
    row = {}
    for i, chain in enumerate(chains, 1):
        row[f'chain {i}'] = chain
        row[f'interface residues {i}'] = ','.join(str(n + offset) for n in selected[chain])
    return tir.classify_interface(row, (model, codes, [], {'status': 'assigned'}),
                                  dict.fromkeys('AB', 'TIR'), chains=chains)


class TirTests(TestCase):
    def test_alpha_regions_count_loops_and_multiple_helices(self):
        cif, codes = synthetic_fold()
        model = load_secondary(cif, None)[0]
        residues = protein_residues(model['A'])
        before = tir.find_topology(residues, codes, 'A')
        codes['A', 17] = 'T'
        codes['A', 20] = 'T'
        after = tir.find_topology(residues, codes, 'A')
        self.assertEqual(before, after)
        self.assertEqual(tuple(after.strands.values()), tuple(tuple(range(n, n + 3)) for n in STRAND_STARTS))
        self.assertEqual(after.alpha_regions['B'], tuple(range(13, 19)))
        self.assertEqual(after.alpha_regions['E'], tuple(range(40, 46)))
        side, _ = tir.describe_face(after, codes, 'A', {16, 17, 18, 22})
        self.assertEqual(side['candidate face'], 'BC')
        self.assertEqual(side['tir_alpha_contacts'], 'A=0,B=3,C=1,D=0,E=0')

    def test_unrelated_or_ambiguous_sheets_are_unresolved(self):
        cif, codes = synthetic_fold()
        model = load_secondary(cif, None)[0]
        residues = protein_residues(model['A'])
        without_e = {key: code for key, code in codes.items() if key[1] not in (37, 38, 39)}
        self.assertIsNone(tir.find_topology(residues, without_e, 'A'))
        extra = []
        for residue in residues:
            copy = residue.copy()
            copy.id = (' ', residue.id[1] + 100, ' ')
            copy['CA'].coord += (0, 100, 0)
            extra.append(copy)
            codes['A', copy.id[1]] = codes['A', residue.id[1]]
        self.assertIsNone(tir.find_topology(residues + extra, codes, 'A'))

    def test_pair_calls_keep_chain_faces_when_reversed_or_renumbered(self):
        for left, right, mode, label in (
            ('BB', 'EE', 'BE', 'Canonical'), ('BC', 'CD', 'BCD', 'Canonical'),
            ('BC', 'BC', 'BC–BC', 'Variant'), ('BB', 'CD', None, 'Atypical'),
            ('none', 'EE', None, 'Atypical'),
        ):
            with self.subTest(left=left, right=right):
                result = classify(FACE_RESIDUES[left], FACE_RESIDUES[right], offset=100, reverse=True)
                self.assertEqual(result.interface, label)
                self.assertEqual(result.settings['tir_mode'], mode)
                self.assertEqual(result.sides['A']['candidate face'], left)
                self.assertEqual(result.sides['B']['candidate face'], right)

    def test_interface_is_blank_only_if_a_face_is_missing(self):
        for left, right, changes, expected in (
            ((), (), {}, None), ((13,), (40,), {}, 'BB (partial)'),
            ((16,), (40,), {}, None),
            ((13, 16, 4), FACE_RESIDUES['EE'], {}, 'BB (partial), BC (partial)'),
            (FACE_RESIDUES['BB'], FACE_RESIDUES['EE'], {('A', 15): '?'}, None),
            (FACE_RESIDUES['BB'], FACE_RESIDUES['EE'], {('A', n): '-' for n in (16, 17, 18)}, None),
        ):
            with self.subTest(left=left, changes=changes):
                result = classify(left, right, change_codes=changes)
                self.assertEqual(result.sides['A']['candidate face'], expected)
                self.assertEqual(result.interface, 'Atypical' if expected else None)

    def test_tied_face_candidates_require_a_recognized_contact_majority(self):
        bb, bc, ee = (13, 14), (22, 23), (40, 41)
        recognized = [(a, b) for a in bb for b in ee]
        other = [(a, b) for a in bc for b in ee]
        for contacts, expected, mode in (
            (recognized + other[:-1], 'Variant', 'BE'),
            (recognized + other, 'Atypical', None),
            (recognized[:-1] + other, 'Atypical', None),
        ):
            with self.subTest(expected=expected, contacts=contacts), patch(
                'sieve.interface.tir.heavy_contacts', return_value=dict.fromkeys(contacts, 3.0),
            ):
                result = classify(bb + bc, ee)
                self.assertEqual(result.sides['A']['candidate face'], 'BB (partial), BC (partial)')
                self.assertEqual(result.sides['A']['face status'], 'ambiguous face footprint')
                self.assertEqual(result.sides['B']['candidate face'], 'EE')
                self.assertEqual(result.interface, expected)
                self.assertEqual(result.settings['tir_mode'], mode)

    def test_contact_votes_for_the_same_mode_count_in_both_face_orders(self):
        bb, ee = (13, 14), (40, 41)
        contacts = [(a, b) for left, right in ((bb, ee), (ee, bb)) for a in left for b in right]
        contacts.extend(zip(bb, bb))
        with patch('sieve.interface.tir.heavy_contacts', return_value=dict.fromkeys(contacts, 3.0)):
            result = classify(bb + ee, bb + ee)
        self.assertEqual(result.interface, 'Variant')
        self.assertEqual(result.settings['tir_mode'], 'BE')

    def test_alpha_b_only_footprint_can_support_partial_bc(self):
        result = classify(FACE_RESIDUES['BB'], (16, 17, 18))
        self.assertEqual(result.sides['A']['candidate face'], 'BB')
        self.assertEqual(result.sides['B']['candidate face'], 'BC (partial)')
        self.assertEqual(result.sides['B']['face status'], 'alphaB-only footprint')
        self.assertEqual(result.interface, 'Atypical')

    def test_contacts_before_beta_a_are_ignored_for_face_and_pair_calls(self):
        bc = FACE_RESIDUES['BC']
        result = classify((*bc, 4), (*bc, 1), change_codes={('B', 1): '-'})
        self.assertEqual(result.sides['B']['tir_strands'].split(',')[0], 'A=2-3')
        self.assertEqual([result.sides[chain]['candidate face'] for chain in 'AB'], ['BC', 'BC'])
        self.assertEqual(result.settings['tir_mode'], 'BC–BC')
        self.assertEqual(result.interface, 'Variant')

        tail_only = classify((22,), (1,), change_codes={('B', 1): '-'})
        self.assertIsNone(tail_only.interface)
        self.assertEqual([tail_only.sides[chain]['face status'] for chain in 'AB'],
                         ['no tight contacts', 'no tight contacts'])

    def test_bb_footprint_includes_short_helix_and_bridge_before_main_alpha_b(self):
        result = classify(FACE_RESIDUES['BB'], FACE_RESIDUES['EE'],
                          change_codes={('A', 13): 'H', ('A', 15): 'B'})
        self.assertEqual(result.sides['A']['candidate face'], 'BB')
        self.assertEqual(result.sides['A']['tir_alpha_contacts'], 'A=0,B=3,C=0,D=0,E=0')
        self.assertEqual(result.sides['B']['candidate face'], 'EE')
        self.assertEqual(result.settings['tir_mode'], 'BE')
        self.assertEqual(result.interface, 'Canonical')

    def test_full_face_can_support_pair_with_one_partial_face(self):
        bc, extra = FACE_RESIDUES['BC'], FACE_RESIDUES['none']
        contacts = [(a, b) for a in bc for b in bc] + [(a, bc[0]) for a in extra]
        for reverse in (False, True):
            oriented = [(b, a) for a, b in contacts] if reverse else contacts
            with self.subTest(reverse=reverse), patch(
                'sieve.interface.tir.heavy_contacts', return_value=dict.fromkeys(oriented, 3.0),
            ):
                result = classify(bc + extra, bc, reverse=reverse)
                self.assertEqual(result.sides['A']['candidate face'], 'BC (partial)')
                self.assertEqual(result.sides['B']['candidate face'], 'BC')
                self.assertEqual(result.settings['tir_mode'], 'BC–BC')
                self.assertEqual(result.interface, 'Variant')

    def test_partial_faces_without_a_contact_majority_are_atypical(self):
        left = (22, 23, 24, 4, 5, 6)
        for right, expected in (((4, 5, 22, 23, 24, 25), 'BC'), (left, 'BC (partial)')):
            with self.subTest(right=right):
                result = classify(left, right)
                self.assertEqual(result.sides['A']['candidate face'], 'BC (partial)')
                self.assertEqual(result.sides['B']['candidate face'], expected)
                self.assertEqual(result.interface, 'Atypical')

    def test_canonical_pair_is_variant_with_one_or_two_partial_faces(self):
        for left, right, mode in (('BB', 'EE', 'BE'), ('BC', 'CD', 'BCD')):
            for partial_a, partial_b in ((True, False), (False, True), (True, True)):
                with self.subTest(mode=mode, partial_a=partial_a, partial_b=partial_b):
                    a, b = FACE_RESIDUES[left], FACE_RESIDUES[right]
                    extra_a = FACE_RESIDUES['none'] if partial_a else ()
                    extra_b = FACE_RESIDUES['none'] if partial_b else ()
                    pairs = [(i, j) for i in a for j in b]
                    pairs += [(i, b[0]) for i in extra_a] + [(a[0], j) for j in extra_b]
                    with patch('sieve.interface.tir.heavy_contacts', return_value=dict.fromkeys(pairs, 3.0)):
                        result = classify(a + extra_a, b + extra_b)
                    self.assertEqual(result.sides['A']['candidate face'], left + (' (partial)' if partial_a else ''))
                    self.assertEqual(result.sides['B']['candidate face'], right + (' (partial)' if partial_b else ''))
                    self.assertEqual(result.settings['tir_mode'], mode)
                    self.assertEqual(result.interface, 'Variant')

    def test_unrecognized_partial_pair_is_atypical(self):
        bb, bc, off_face = FACE_RESIDUES['BB'], FACE_RESIDUES['BC'], FACE_RESIDUES['none']
        for right in (bc + off_face, off_face + bc):
            with self.subTest(right=right):
                result = classify(bb + off_face, right)
                self.assertEqual(result.sides['A']['candidate face'], 'BB (partial)')
                self.assertEqual(result.sides['B']['candidate face'], 'BC (partial)')
                self.assertEqual(result.interface, 'Atypical')
                self.assertIsNone(result.settings.get('tir_mode'))

    def test_registry_and_tall_export(self):
        profile, _ = resolve(('B', 'A'), dict.fromkeys('AB', 'TIR'))
        self.assertIs(profile.confidence, pdockq2_confidence)
        self.assertIs(profile.feasibility, domain.feasibility)
        left, right = FACE_RESIDUES['BB'], FACE_RESIDUES['EE']
        cif, codes = synthetic_fold(left, right)
        model = load_secondary(cif, None)[0]
        with TemporaryDirectory() as directory:
            source = Path(directory) / 'model.cif'
            source.write_text(cif)
            full_data = source.with_suffix('.json')
            scores = dict(token_chain_ids=['A'] * 45 + ['B'] * 45,
                          token_res_ids=list(range(1, 46)) * 2,
                          pae=[[1] * 90 for _ in range(90)])
            full_data.write_text(json.dumps(scores))
            output = source.with_suffix('.tsv')
            flags = dict(chains=('B', 'A'), domains=['A:TIR', 'B:TIR'], full_data=full_data)
            request = PatchInput(str(source))
            with patch('sieve.patch_description_summary.load_secondary',
                       return_value=(model, codes, [], {'status': 'assigned'})):
                self.assertEqual(run([request], output, **flags), 0)
            rows = list(csv.DictReader(io.StringIO(output.read_text()), delimiter='\t'))
            self.assertEqual([(row['chain'], row['candidate face']) for row in rows], [('A', 'BB'), ('B', 'EE')])
            self.assertEqual({row['interface'] for row in rows}, {'Canonical'})
            self.assertEqual({row['tir_mode'] for row in rows}, {'BE'})
            self.assertEqual(rows[0]['tir_alpha_contacts'], 'A=0,B=3,C=0,D=0,E=0')
            scores['pae'] = [[30] * 90 for _ in range(90)]
            full_data.write_text(json.dumps(scores))
            with patch('sieve.patch_description_summary.load_secondary',
                       return_value=(model, codes, [], {'status': 'assigned'})):
                self.assertEqual(run([request], output, **flags), 0)
            lower_confidence = list(csv.DictReader(io.StringIO(output.read_text()), delimiter='\t'))
            self.assertNotEqual(rows[0]['confidence'], lower_confidence[0]['confidence'])
            for field in ('patch_id', 'candidate face', 'interface', 'tir_mode', 'chemical feasibility'):
                self.assertEqual([row[field] for row in rows], [row[field] for row in lower_confidence])
            scores['pae'] = [[1] * 90 for _ in range(90)]
            full_data.write_text(json.dumps(scores))
            with patch('sieve.patch_description_summary.load_secondary',
                       return_value=(model, {}, [], {'status': 'unavailable', 'reason': 'DSSP unavailable'})):
                self.assertEqual(run([request], output, **flags), 0)
            unassigned = list(csv.DictReader(io.StringIO(output.read_text()), delimiter='\t'))
        self.assertEqual({row['face status'] for row in unassigned}, {'DSSP unavailable'})
        self.assertEqual({row['interface'] for row in unassigned}, {''})
        for field in ('patch_id', 'confidence', 'chemical feasibility'):
            self.assertEqual([row[field] for row in rows], [row[field] for row in unassigned])
