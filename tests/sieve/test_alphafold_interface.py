import csv
from dataclasses import replace
from functools import partial
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

from sieve.alphafold_interface import COLUMNS, run
from sieve.alphafold_manifest import fold_id, run as build_manifest, sequence_id
from sieve.alphafold_pdockq2_patches import PATCH_COLUMNS, Options, analyze, input_models, patch_export_rows
from sieve.alphafold_patch_metrics import PatchMetrics, extract_patch_metrics
from sieve.alphafold_result_format import PatchInput, ResultRecord, write_result
from sieve.alphafold_secondary import load_secondary
from sieve.interface import death, domain
from sieve.interface.measurements import pdockq2_confidence
from sieve.interface.registry import INTERFACES, resolve
from sieve.interface.results import Confidence, InterfaceLabel, result_fields
from tests.scripts.helpers import load_script
from tests.sieve.test_alphafold_dd_faces import structure
from tests.sieve.test_alphafold_overlap import fixture
from tests.sieve.test_alphafold_results import zip_bytes

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = load_script(ROOT / 'scripts/alphafold-interface.py')


class SharedResultTests(unittest.TestCase):
    def test_shared_result_vocabulary_validates_values_and_missing_fields(self):
        self.assertEqual(result_fields(Confidence.HIGH, False, InterfaceLabel.VARIANT),
                         {'confidence': 'High', 'chemical feasibility': False, 'interface': 'Variant'})
        self.assertEqual(result_fields(None, None, None),
                         {'confidence': None, 'chemical feasibility': None, 'interface': ''})
        for invalid in ((0.7, True, None), (None, 1, None), (None, None, 'traf6')):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                result_fields(*invalid)

    def test_confidence_boundaries(self):
        self.assertIsNone(pdockq2_confidence({}))
        for score, expected in (
            (None, None), (float('nan'), None), (float('inf'), None),
            (float('-inf'), None), ('0.60', None),
            (0, 'Reject'), (0.149999, 'Reject'), (0.15, 'Low'),
            (0.299999, 'Low'), (0.30, 'Medium'), (0.599999, 'Medium'),
            (0.60, 'High'), (1, 'High'),
        ):
            with self.subTest(score=score):
                self.assertEqual(pdockq2_confidence({'pDockQ2 max': score}), expected)

    def test_death_and_traf_share_pdockq2_confidence(self):
        for domains in ({'A': 'DD', 'B': 'DED'}, {'A': 'TRAF6', 'B': 'SLiM'}):
            with self.subTest(domains=domains):
                profile, _ = resolve(('A', 'B'), domains)
                self.assertIs(profile.confidence, pdockq2_confidence)


class DomainFeasibilityTests(unittest.TestCase):
    def test_feasibility_predicates_and_missing_metrics(self):
        zipper = {
            'total buried surface area': 700, 'total C/S contribution percent': 25,
            'nonpolar contacts': 2, 'salt bridge candidates': 2,
            'salt bridge candidate heavy-atom distance min': 3,
            'nominal patch charge difference': -3, 'steric overlap candidates': 1,
            'tight-contact residues 1': 2, 'tight-contact residues 2': 2,
        }
        self.assertTrue(domain.feasibility(zipper))
        for key in zipper:
            if key == 'salt bridge candidate heavy-atom distance min':
                continue
            with self.subTest(missing=key):
                self.assertIsNone(domain.feasibility({**zipper, key: None}))
        for key, value in (
            ('total buried surface area', 699), ('total buried surface area', 1200),
            ('total C/S contribution percent', 24.9), ('nonpolar contacts', 1),
            ('salt bridge candidates', 1), ('salt bridge candidate heavy-atom distance min', 3.01),
            ('nominal patch charge difference', -2.99), ('steric overlap candidates', 2),
        ):
            with self.subTest(key=key, value=value):
                self.assertFalse(domain.feasibility({**zipper, key: value}))
        self.assertTrue(domain.feasibility({**zipper, 'nominal patch charge difference': 3}))
        self.assertIsNone(domain.feasibility({**zipper, 'total buried surface area': 0}))
        self.assertIsNone(domain.feasibility({**zipper, 'nominal patch charge difference': '+2 / +3'}))

        for area, cs, contacts, salts, distance, overlaps, expected in (
            (499, 40, 2, 1, 4, 1, False),
            (500, 40, 2, 1, 4, 1, True),  # lateral
            (600, 40, 5, 0, 5, 1, True),  # lateral, density branch
            (800, 40, 4, 1, 4, 1, True),  # cooperative
            (800, 40, 3, 1, 4, 1, False),
            (800, 40, 7, 0, 5, 1, True),  # cooperative, density branch
            (1000, 40, 4, 0, None, 2, True),  # hydrophobic
            (1000, 40, 5, 0, None, 3, False),  # overlaps
            (1799, 40, 5, 0, None, 2, True),
            (1800, 40, 5, 0, None, 2, False),
            (1800, 45, 10, 1, 3.5, 2, True),  # clamp
            (1800, 45, 9, 1, 3.5, 2, False),
            (1800, 45, 11, 0, 5, 2, True),  # clamp, density branch
        ):
            with self.subTest(area=area, cs=cs, contacts=contacts, distance=distance):
                self.assertIs(domain.feasibility({
                    **zipper, 'total buried surface area': area, 'total C/S contribution percent': cs,
                    'nonpolar contacts': contacts, 'salt bridge candidates': salts,
                    'salt bridge candidate heavy-atom distance min': distance,
                    'steric overlap candidates': overlaps,
                }), expected)

    def test_hovering_uses_contact_coverage_on_both_chains(self):
        base = {
            'total buried surface area': 1000, 'total C/S contribution percent': 40,
            'nonpolar contacts': 4, 'salt bridge candidates': 0,
            'salt bridge candidate heavy-atom distance min': None,
            'nominal patch charge difference': 0, 'steric overlap candidates': 2,
        }
        for first, second, contacts, salts, distance, overlaps, ca, expected in (
            (2, 2, 4, 0, None, 2, 7.0, True),
            (1, 3, 4, 0, None, 2, 4.0, False),
            (3, 1, 4, 0, None, 2, 4.0, False),
            (0, 0, 4, 0, None, 2, 4.0, False),
            (1, 3, 5, 0, None, 2, 7.0, True),
            (1, 3, 4, 1, 4.0, 2, 7.0, True),
            (1, 3, 4, 1, 4.01, 2, 7.0, False),
            (1, 3, 4, 0, 4.0, 2, 7.0, False),
            (2, 2, 4, 1, 3.0, 3, 7.0, False),
            (None, 2, 4, 0, None, 2, 7.0, None),
            (2, float('nan'), 4, 0, None, 2, 7.0, None),
            (None, None, 4, 0, None, 3, 7.0, False),
        ):
            with self.subTest(first=first, second=second, contacts=contacts, salts=salts,
                              distance=distance, overlaps=overlaps, ca=ca):
                self.assertIs(domain.feasibility({
                    **base, 'tight-contact residues 1': first, 'tight-contact residues 2': second,
                    'nonpolar contacts': contacts, 'salt bridge candidates': salts,
                    'salt bridge candidate heavy-atom distance min': distance,
                    'steric overlap candidates': overlaps, 'contact distance min': ca,
                }), expected)

    def test_missing_salt_distance_uses_fallback(self):
        patch_row = {
            'total buried surface area': 598.121699, 'total C/S contribution percent': 41.306076,
            'nonpolar contacts': 1, 'salt bridge candidates': 0,
            'salt bridge candidate heavy-atom distance min': None,
            'nominal patch charge difference': 2, 'steric overlap candidates': 0,
            'tight-contact residues 1': 1, 'tight-contact residues 2': 1,
        }
        self.assertIs(domain.feasibility(patch_row), False)
        self.assertIs(domain.feasibility({**patch_row, 'nonpolar contacts': 5}), True)

    def test_cooperative_polar_support_requires_residue_pairs_and_distinct_donors(self):
        patch_row = {
            'total buried surface area': 800, 'total C/S contribution percent': 40,
            'nonpolar contacts': 2, 'salt bridge candidates': 0,
            'nominal patch charge difference': -1, 'steric overlap candidates': 1,
            'tight-contact residues 1': 3, 'tight-contact residues 2': 2,
            'qualified hydrogen-bond residue pairs': 3, 'hydrogen-bond donor residues': 3,
        }
        self.assertTrue(domain.feasibility(patch_row))
        for changes in (
            {'total buried surface area': 799.99},
            {'total C/S contribution percent': 39.99},
            {'steric overlap candidates': 2},
            {'qualified hydrogen-bond residue pairs': 2},
            {'hydrogen-bond donor residues': 2},
            {'hydrogen-bond donor residues': None},
            {'qualified hydrogen-bond residue pairs': float('nan')},
            {'tight-contact residues 2': 1, 'salt bridge candidates': 1,
             'salt bridge candidate heavy-atom distance min': 4.0},
        ):
            with self.subTest(changes=changes):
                self.assertFalse(domain.feasibility({**patch_row, **changes}))


class DeathTests(unittest.TestCase):
    def test_classification_uses_rule_evidence_and_normalization_defaults(self):
        codes, segments = structure()
        both_codes = {**codes, **{('B', n): code for (_, n), code in codes.items()}}
        both_segments = [*segments, *[dict(segment, chain='B') for segment in segments]]
        patch_row = {
            'chain 1': 'A', 'chain 2': 'B',
            'interface residues 1': '1,2,3,19,20,21', 'interface residues 2': '7,8,9,13,14,15',
        }
        with patch('sieve.interface.death.normalize_helices', return_value=(both_segments, '')) as normalize:
            result = death.classify_interface(
                patch_row, (None, both_codes, both_segments, {'status': 'assigned'}),
                {'A': 'DD', 'B': 'DD'}, chains=('B', 'A'),
            )
        self.assertEqual(result.interface, 'Canonical')
        self.assertTrue(result.sides['A']['candidate face'].startswith('Ia'))
        self.assertTrue(result.sides['B']['candidate face'].startswith('Ib'))
        self.assertTrue(result.sides['A']['evidence'])
        self.assertEqual([call.kwargs for call in normalize.call_args_list],
                         [{'connector_length': 1, 'angle': 75}] * 2)

    def test_registry_orientation_ambiguity_and_unsupported_domains(self):
        death_profile = next(profile for profile in INTERFACES if profile.name == 'death')
        self.assertIs(death_profile.feasibility, domain.feasibility)
        asymmetric = replace(death_profile, name='test', domains_a=frozenset({'TRAF'}),
                             domains_b=frozenset({'SLiM'}),
                             extract=partial(death.extract, distance_cutoff=6.0))
        self.assertEqual(resolve(('A', 'B'), {'A': 'SLiM', 'B': 'TRAF'}, (death_profile, asymmetric)),
                         (asymmetric, ('B', 'A')))
        domains = {'A': 'CARD', 'B': 'DED'}
        self.assertEqual(resolve(('A', 'B'), domains), (death_profile, ('A', 'B')))
        with self.assertRaisesRegex(ValueError, 'ambiguous'):
            resolve(('A', 'B'), domains, (death_profile, replace(death_profile, name='other')))
        with self.assertRaisesRegex(ValueError, 'unsupported'):
            resolve(('A', 'B'), {'A': 'CARD', 'B': 'SLiM'})


class PipelineTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.archive = self.root / 'predictions.zip'
        self.locator = f'{self.archive}::inner.zip!/.'
        self.manifest = self.root / 'manifest.tsv'
        self.domains = self.root / 'domains.tsv'
        self.output = self.root / 'evaluated.tsv'
        self.errors = io.StringIO()
        cif = fixture([('A', 'AAAA', [0, 0, 0]), ('B', 'CCCC', [6, 0, 0]),
                       ('C', 'GGGG', [70, 0, 0])])
        data = json.dumps(dict(token_chain_ids=['A']*4 + ['B']*4 + ['C']*4,
                               token_res_ids=[1, 2, 3, 4]*3, pae=[[1]*12 for _ in range(12)]))
        members = {'fold_job_request.json': '{"modelSeeds":[42]}'}
        for number in (0, 1):
            members[f'fold_model_{number}.cif'] = cif
            members[f'fold_full_data_{number}.json'] = data if number == 1 else 'invalid JSON'
            members[f'fold_summary_confidences_{number}.json'] = '{"iptm":0.6,"ptm":0.7}'
        self.archive.write_bytes(zip_bytes({'inner.zip': zip_bytes(members)}))
        fasta = self.root / 'sequences.faa'
        fasta.write_text('>first sequence\nAAAA\n>second sequence\nCCCC\n>third sequence\nGGGG\n')
        self.assertEqual(build_manifest(self.archive, fasta, self.manifest, io.StringIO()), 0)
        self.domains.write_text('Sequence Name\tDomain Type\nfirst sequence\tDD\nsecond sequence\tDED\n')
        self.dssp = patch('sieve.alphafold_interface.find_dssp', return_value=None)
        self.dssp.start()
        self.addCleanup(self.dssp.stop)

    def read(self):
        with self.output.open() as stream:
            reader = csv.DictReader(stream, delimiter='\t')
            self.assertEqual(reader.fieldnames[:len(COLUMNS)], list(COLUMNS))
            self.assertNotIn('traf_pose_evidence', reader.fieldnames)
            return list(reader)

    def test_piped_model_and_domain_lookup_keep_legacy_columns(self):
        stdin = io.StringIO()
        write_result(csv.writer(stdin, delimiter='\t'), ResultRecord(self.locator, '12345678', 1, None, None))
        stdin.seek(0)
        with patch('sys.stdin', stdin):
            self.assertEqual(SCRIPT.main([
                '-', '--chains', 'B', 'A', '--manifest', str(self.manifest),
                '--domain-file', str(self.domains), '--output', str(self.output),
            ]), 0)
        rows = self.read()
        self.assertEqual([row['chain'] for row in rows], ['A', 'B'])
        self.assertEqual([row['sequence name'] for row in rows], ['first sequence', 'second sequence'])
        self.assertEqual([row['domain'] for row in rows], ['DD', 'DED'])
        self.assertEqual({row['model'] for row in rows}, {'1'})
        self.assertEqual({row['sequence_id'] for row in rows}, {sequence_id(['AAAA', 'CCCC', 'GGGG'])})
        self.assertEqual({row['fold_id'] for row in rows}, {fold_id(42, ['AAAA', 'CCCC', 'GGGG'])})
        self.assertEqual({row['iptm'] for row in rows}, {'0.600000'})
        self.assertEqual({row['interface_family'] for row in rows}, {'death'})
        self.assertEqual({row['interface'] for row in rows}, {''})
        self.assertEqual({row['salt bridge candidate heavy-atom distance min'] for row in rows}, {''})
        self.assertEqual({row['chemical feasibility'] for row in rows}, {'false'})
        self.assertEqual({row['kink angle'] for row in rows}, {'75'})
        self.assertEqual({row['distance cutoff'] for row in rows}, {'10.000000'})

        args = dict(options=Options(cutoff=10.0), chains=('A', 'B'), selected_model=1)
        expected = extract_patch_metrics(self.locator, **args)
        self.assertEqual(
            [{key: row[key] for key in PATCH_COLUMNS} for row in rows],
            [{key: str(value) for key, value in row.items()} for row in patch_export_rows(expected.leaves(), missing_value='')],
        )
        self.assertEqual(rows[0]['patch_id'], next(
            row['patch_id'] for row in analyze(self.locator, **args) if row['status'] == 'leaf'
        ))

    def test_explicit_and_supplied_names_with_batch_errors(self):
        request = PatchInput(self.locator, 1, sequence_names={'B': 'second sequence'})
        self.assertEqual(run([PatchInput(self.locator, 0), request], self.output,
                             manifest=self.manifest, domain_file=self.domains,
                             domains=['A:CARD'], chains=('A', 'B'),
                             stderr=self.errors), 1)
        self.assertIn('model 0', self.errors.getvalue())
        self.assertEqual([row['domain'] for row in self.read()], ['CARD', 'DED'])

    def test_incomplete_mapping_fails_before_opening_inputs(self):
        self.output.write_text('original')
        for flags in (
            {}, {'chains': ('A', 'B')}, {'domains': ['A:DD', 'B:DED']},
            {'chains': ('A', 'B'), 'domains': ['A:DD', 'C:CARD']},
            {'manifest': self.manifest}, {'domain_file': self.domains},
            {'chains': ('A', 'B'), 'domains': ['A:DD'], 'domain_file': self.domains},
        ):
            with self.subTest(flags=flags), patch('sieve.alphafold_interface.jobs_for') as jobs:
                with self.assertRaisesRegex(ValueError, 'domain mapping requires'):
                    run([PatchInput(self.locator, 1)], self.output, **flags)
                jobs.assert_not_called()
        self.assertEqual(self.output.read_text(), 'original')

    def test_lookup_error_identifies_fold_and_unmapped_chain(self):
        self.output.write_text('original')
        self.assertEqual(run([PatchInput(self.locator, 1)], self.output,
                             manifest=self.manifest, domain_file=self.domains,
                             chains=('A', 'C'), stderr=self.errors), 1)
        self.assertIn(self.locator, self.errors.getvalue())
        self.assertIn("missing domain assignment for chain C for sequence 'third sequence'",
                      self.errors.getvalue())
        self.assertEqual(self.output.read_text(), 'original')

    def test_registry_profile_controls_cutoff(self):
        death_profile = next(profile for profile in INTERFACES if profile.name == 'death')
        custom = replace(death_profile, name='narrow', extract=partial(death.extract, distance_cutoff=0.1))
        with patch('sieve.alphafold_interface.resolve', return_value=(custom, ('A', 'B'))):
            self.assertEqual(run([PatchInput(self.locator, 1)], self.output,
                                 domains=['A:DD', 'B:DED'], chains=('A', 'B')), 0)
        self.assertEqual(self.read(), [])

    def test_registry_profile_controls_confidence(self):
        death_profile, chains = resolve(('A', 'B'), {'A': 'DD', 'B': 'DED'})
        confidence = Mock(return_value=Confidence.HIGH)
        custom = replace(death_profile, confidence=confidence)
        with patch('sieve.alphafold_interface.resolve', return_value=(custom, chains)):
            self.assertEqual(run([PatchInput(self.locator, 1)], self.output,
                                 domains=['A:DD', 'B:DED'], chains=chains), 0)
        confidence.assert_called_once()
        self.assertIn('pDockQ2 max', confidence.call_args.args[0])
        self.assertEqual([row['confidence'] for row in self.read()], ['High', 'High'])

    def test_manifest_identity_mismatch_preserves_output(self):
        self.output.write_text('original')
        text = self.manifest.read_text()
        expected_id = fold_id(42, ['AAAA', 'CCCC', 'GGGG'])
        self.manifest.write_text(text.replace(expected_id, '00000000'))
        self.assertEqual(run([PatchInput(self.locator, 1)], self.output,
                             manifest=self.manifest, domain_file=self.domains,
                             chains=('A', 'B'), stderr=self.errors), 1)
        self.assertIn('model/manifest identity mismatch', self.errors.getvalue())
        self.assertEqual(self.output.read_text(), 'original')

    def test_tall_rows_keep_side_specific_face_results_and_patch_identity(self):
        request = PatchInput(self.locator, 1)
        flags = dict(domains=['A:DD', 'B:DED'], chains=('B', 'A'))
        self.assertEqual(run([request], self.output, **flags), 0)
        before = self.read()
        with patch('sieve.patch_description_summary.load_secondary') as load, patch(
                'sieve.interface.death.normalize_helices', return_value=([], 'merged example')), patch(
                'sieve.interface.death.classify',
                side_effect=lambda chain, *_: ('Ia' if chain == 'A' else 'Ib', [], 'eligible')):
            record = next(input_models(self.locator, selected_model=1))
            model, _, _, _ = load_secondary(record[2], None)
            load.return_value = (model, {}, [], {'status': 'assigned'})
            self.assertEqual(run([request], self.output, **flags), 0)
        after = self.read()
        self.assertEqual([row['patch_id'] for row in after], [row['patch_id'] for row in before])
        self.assertEqual([(row['chain'], row['candidate face']) for row in after],
                         [('A', 'Ia'), ('B', 'Ib')])
        self.assertEqual({row['face status'] for row in after}, {'eligible; merged example'})
        self.assertEqual({row['interface'] for row in after}, {'Canonical'})

    def test_death_confidence_depends_only_on_pdockq2_max(self):
        request = PatchInput(self.locator, 1)
        metrics = extract_patch_metrics(self.locator, options=Options(cutoff=10.0),
                                        chains=('A', 'B'), selected_model=1)
        leaf, = metrics.leaves()
        for score, area, expected in (
            (0.40, 999, 'Medium'), (0.40, 1000, 'Medium'),
            (0.60, None, 'High'), (None, 999, 'NULL'),
        ):
            with self.subTest(score=score, area=area), patch.object(
                PatchMetrics, 'leaves', return_value=[{
                    **leaf, 'pDockQ2 max': score, 'total buried surface area': area,
                }],
            ):
                self.assertEqual(run([request], self.output, chains=('A', 'B'),
                                     domains=['A:DD', 'B:DED']), 0)
                self.assertEqual([row['confidence'] for row in self.read()], [expected, expected])

    def test_death_classifications_keep_labels_and_render_no_face_as_blank(self):
        request = PatchInput(self.locator, 1)
        record = next(input_models(self.locator, selected_model=1))
        model, _, _, _ = load_secondary(record[2], None)
        with patch('sieve.patch_description_summary.load_secondary',
                   return_value=(model, {}, [], {'status': 'assigned'})), patch(
                   'sieve.interface.death.normalize_helices', return_value=([], '')), patch(
                   'sieve.interface.death.classify') as classify:
            for second, label in (('Ib (partial)', 'Variant'), ('IIb', 'Atypical'), ('none', '')):
                with self.subTest(second=second):
                    classify.side_effect = lambda chain, *_: ('Ia' if chain == 'A' else second, [], 'eligible')
                    self.assertEqual(run([request], self.output, chains=('A', 'B'),
                                         domains=['A:DD', 'B:DED']), 0)
                    rows = self.read()
                    self.assertEqual([row['candidate face'] for row in rows], ['Ia', second])
                    self.assertEqual({row['interface'] for row in rows}, {label})

    def test_unmatched_pair_and_failed_atomic_write_preserve_output(self):
        self.output.write_text('original')
        request = PatchInput(self.locator, 1)
        self.assertEqual(run([request], self.output, chains=('A', 'B'),
                             domains=['A:CARD', 'B:unknown'], stderr=self.errors), 1)
        self.assertIn('unsupported interface domains', self.errors.getvalue())
        self.assertEqual(self.output.read_text(), 'original')
        with patch('sieve.alphafold_cache.os.replace', side_effect=OSError('disk failure')):
            with self.assertRaisesRegex(OSError, 'disk failure'):
                run([request], self.output, chains=('A', 'B'), domains=['A:CARD', 'B:DED'])
        self.assertEqual(self.output.read_text(), 'original')
