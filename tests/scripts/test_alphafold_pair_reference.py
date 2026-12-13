import io
from pathlib import Path
import unittest

import numpy as np

from sieve.alphafold_overlap import Options, pair_geometry
from sieve.alphafold_reference_alignment import Chain
from tests.scripts.helpers import load_script


class PairReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[2] / 'scripts' / 'alphafold-pair-reference.py'
        cls.script = load_script(path)

    def setUp(self):
        self.coords = np.array([[0., 0., 0.], [0., 5., 0.], [0., 0., 5.]])
        self.ref_positions = ((10, ''), (10, 'A'), (11, ''))
        self.query_positions = (7, 8, 9)
        self.options = Options()

    def atoms(self, positions, offset):
        return [dict(number=position, name='CA', element='C', coord=coord + [offset, 0, 0])
                for position, coord in zip(positions, self.coords)]

    def hit(self, chain):
        return dict(reference_chain=chain, fold_locator='fold.zip::.', source_path='fold.zip',
                    **{'input chain': 'Q', 'input description': 'DD'}, rmsd_A='0', aligned_ca='3')

    def placement(self, chain, offset, atoms=None):
        reference = Chain('ACD', self.ref_positions, self.coords + [offset, 0, 0])
        query = Chain('ACD', self.query_positions, self.coords)
        if atoms is None:
            atoms = self.atoms(self.query_positions, 0)
        return self.script.place(self.hit(chain), atoms, query, reference)

    def test_transforms_recover_contacts_and_separate_clash_types(self):
        a, b = self.atoms(self.ref_positions, 0), self.atoms(self.ref_positions, 3.6)
        metrics, _, contacts = pair_geometry(a, b, self.options)
        self.assertEqual(len(contacts), 3)
        left = self.placement('A', 0)
        right = self.placement('a', 3.6)
        row = self.script.pair_row(left, right, contacts, metrics, self.options)
        self.assertEqual(row['recovered_reference_contacts'], 3)
        self.assertEqual(row['reference_contact_recall'], 1.0)
        self.assertEqual((row['clash_free'], row['backbone_clear']), ('true', 'true'))

        left_atoms = self.atoms(self.query_positions, 0)
        left_atoms.append(dict(number=7, name='CB', element='C', coord=[2., 0., 0.]))
        left_sidechain = self.placement('A', 0, left_atoms)
        sidechain = self.script.pair_row(left_sidechain, right, contacts, metrics, self.options)
        self.assertEqual((sidechain['clash_free'], sidechain['backbone_clear']), ('false', 'true'))

        colliding = self.placement('a', 2.0)
        overlap = self.script.pair_row(left, colliding, contacts, metrics, self.options)
        self.assertEqual((overlap['clash_free'], overlap['backbone_clear']), ('false', 'false'))
        separated = self.placement('a', 8.0)
        noncontact = self.script.pair_row(left, separated, contacts, metrics, self.options)
        self.assertEqual(noncontact['clash_free'], 'true')
        self.assertEqual(noncontact['recovered_reference_contacts'], 0)
        self.assertLess(self.script.ranking(row), self.script.ranking(sidechain))
        self.assertLess(self.script.ranking(overlap), self.script.ranking(noncontact))

    def test_stale_alignment_metrics_are_rejected(self):
        atoms = self.atoms(self.query_positions, 0)
        query = Chain('ACD', self.query_positions, self.coords)
        reference = Chain('ACD', self.ref_positions, self.coords)
        hit = self.hit('A')
        with self.assertRaisesRegex(ValueError, 'reported aligned length'):
            self.script.place(dict(hit, aligned_ca='4'), atoms, query, reference)
        with self.assertRaisesRegex(ValueError, 'reported RMSD'):
            self.script.place(dict(hit, rmsd_A='1'), atoms, query, reference)

    def test_interface_selection_only_pairs_touching_reference_chains(self):
        chains = {'A': self.atoms(self.ref_positions, 0), 'a': self.atoms(self.ref_positions, 3.6),
                  'B': self.atoms(self.ref_positions, 20)}
        interface, = self.script.pick_interfaces(chains, None, self.options)
        self.assertEqual(interface[:2], ('A', 'a'))
        with self.assertRaisesRegex(ValueError, 'no interchain contacts'):
            list(self.script.pick_interfaces(chains, [('A', 'B')], self.options))
        log = io.StringIO()
        self.assertEqual(list(self.script.ranked_pairs([interface], {'A': [], 'a': []}, self.options, log)), [])
        self.assertIn('A/a: 0 pairs', log.getvalue())

    def test_heavy_atom_cutoff_and_unique_residue_pairs(self):
        left = [dict(number=7, name='CA', element='C', coord=[0., 0., 0.]),
                dict(number=7, name='CB', element='C', coord=[1., 0., 0.]),
                dict(number=8, name='H', element='H', coord=[5., 0., 0.])]
        right = [dict(number=9, name='CA', element='C', coord=[4.5, 0., 0.]),
                 dict(number=10, name='CA', element='C', coord=[-4.501, 0., 0.])]
        metrics, _, contacts = pair_geometry(left, right, self.options)
        self.assertEqual(contacts, {(7, 9)})
        self.assertEqual(metrics['contact_residue_pairs'], 1)
        _, _, contacts = pair_geometry(left[:1], right, self.options)
        self.assertEqual(contacts, {(7, 9)})

    def face_annotation(self, chain, numbers):
        segments = [dict(chain=chain, code='H', start=start, end=start + 2,
                         residues=list(range(start, start + 3))) for start in range(1, 22, 4)]
        codes = {(chain, n): ('-' if n % 4 == 0 else 'H') for n in range(1, 24)}
        elements, status = self.script.elements_for_chain(chain, codes, segments)
        return self.script.ChainAnnotation(chain, numbers, codes, segments, elements, status)

    def test_contact_faces_support_reversed_order_and_partial_calls(self):
        left = self.face_annotation('Q', {100 + n: n for n in range(1, 24)})
        right = self.face_annotation('Q', {(n, ''): n for n in range(1, 24)})
        contacts = set(zip((101, 102, 103, 113, 114, 115),
                           ((n, '') for n in (5, 6, 7, 9, 10, 11))))
        result = self.script.describe_contacts(contacts, left, right)
        self.assertEqual(result['interface_call'], 'Canonical')
        self.assertEqual(result['contact_elements_a'], 'alpha1=3; alpha4=3')
        self.assertEqual(result['contact_elements_b'], 'alpha2=3; alpha3=3')
        reverse = self.script.describe_contacts({(b, a) for a, b in contacts}, right, left, 'reference_')
        self.assertEqual(reverse['reference_interface_call'], 'Canonical')
        self.assertEqual(reverse['reference_faces_a'], result['faces_b'])
        partial = self.script.describe_contacts(contacts - {(115, (11, ''))}, left, right)
        self.assertEqual(partial['interface_call'], 'Variant')

    def test_unavailable_face_calls_and_empty_contacts_are_distinct(self):
        annotation = self.face_annotation('Q', {n: n for n in range(1, 24)})
        missing = self.script.annotate_chain('A', (None, {}, [], {'status': 'unavailable'}), {})
        result = self.script.describe_contacts({(1, 2)}, annotation, missing)
        self.assertIsNone(result['interface_call'])
        self.assertIn('unavailable', result['face_status_b'])
        unmapped = self.script.describe_contacts({(99, 2)}, annotation, annotation)
        self.assertIsNone(unmapped['faces_a'])
        self.assertIn('numbering correspondence', unmapped['face_status_a'])
        empty = self.script.describe_contacts(set(), annotation, annotation)
        self.assertEqual(empty['interface_call'], 'None')
