import contextlib
import csv
import gzip
import io
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from sieve.alphafold_cache import write_cache
from sieve.alphafold_manifest import COLUMNS, make_rows
from sieve.alphafold_reference_alignment import Chain
from tests.scripts.helpers import load_script


class AlignReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[2] / 'scripts' / 'alphafold-align-reference.py'
        cls.script = load_script(path)
        cls.pair_script = load_script(path.with_name('alphafold-pair-reference.py'))

    def setUp(self):
        self.xyz = np.array([[0., 0., 0.], [5., 0., 0.], [2., 4., 0.], [1., 1., 4.],
                             [3., 2., 2.], [2., 3., 4.], [4., 3., 1.]])
        self.reference = Chain('LEAFQAG', tuple((i, '') for i in range(51, 58)), self.xyz)
        self.query = Chain('LEAFQAG', tuple(range(11, 18)), self.xyz[:, [2, 0, 1]] + 7)

    def test_gapped_mapping_and_reported_transform(self):
        original = self.query.ca
        coords = np.concatenate([original[:4], [[20., 21., 22.]], original[4:]])
        query = Chain('LEAFWQAG', tuple(range(11, 19)), coords)
        reference = Chain(self.reference.sequence, ((51, 'A'), *self.reference.positions[1:]), self.reference.ca)
        hit = self.script.align_chain(query, reference, 0.70, 3.0)
        self.assertAlmostEqual(hit.rmsd, 0)
        self.assertEqual(hit.residue_map[51, 'A'], 11)
        self.assertEqual(hit.residue_map[55, ''], 16)
        self.assertEqual(len(hit.residue_map), 7)
        placed = coords @ hit.rotation + hit.translation
        np.testing.assert_allclose(placed[[0, 1, 2, 3, 5, 6, 7]], self.xyz, atol=1e-12)

    def test_coverage_and_rmsd_filters(self):
        short = Chain('LEAF', self.query.positions[:4], self.query.ca[:4])
        self.assertIsNone(self.script.align_chain(short, self.reference, 0.70, 3.0))
        distorted = Chain(self.query.sequence, self.query.positions, self.query.ca * 3)
        self.assertIsNone(self.script.align_chain(distorted, self.reference, 0.70, 3.0))

    def test_reference_chain_case_insertion_codes_and_first_model(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'sample.pdb.gz'
            lines = ['MODEL        1\n']
            for number, chain, residue, insertion in ((1, 'A', 'ALA', ' '), (2, 'a', 'CYS', 'B')):
                lines.append(f'ATOM  {number:5d}  CA  {residue} {chain}{41:4d}{insertion}   '
                             f'{0:8.3f}{0:8.3f}{0:8.3f}{1:6.2f}{90:6.2f}           C\n')
            lines.extend(['ENDMDL\n', 'MODEL        2\n'])
            lines.append('ATOM      3  CA  ALA Z  41       0.000   0.000   0.000  1.00 90.00           C\n')
            lines.extend(['ENDMDL\n', 'END\n'])
            with gzip.open(path, 'wt') as stream:
                stream.writelines(lines)
            chains = self.script.reference_chains(path)
        self.assertEqual(list(chains), ['A', 'a'])
        self.assertEqual(chains['a'].sequence, 'C')
        self.assertEqual(chains['a'].positions, ((41, 'B'),))

    def test_cli_writes_ranked_compact_hits_accepted_by_pairing_script(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / 'manifest.tsv'
            output = root / 'hits.tsv'
            rows = make_rows(str(root/'query.zip'), '.', '1234abcd', 'abcdef12', '',
                             [('DD1', 'A'), ('DD2', 'B')], source_type='alphafold', seed=42)
            write_cache(manifest, COLUMNS, rows)
            changed = self.query.ca.copy()
            changed[0, 0] += 0.8
            worse = Chain(self.query.sequence, self.query.positions, changed)
            short = Chain('LE', self.reference.positions[:2], self.reference.ca[:2])
            log = io.StringIO()
            with patch.object(self.script, 'reference_chains', return_value={'A': self.reference, 'a': short}), \
                    patch.object(self.script, 'manifest_chains', return_value=iter(zip(rows, (worse, self.query)))), \
                    contextlib.redirect_stderr(log):
                self.assertEqual(self.script.main(['--manifest', str(manifest), '--reference',
                                                   str(root/'ref.pdb'), '--output', str(output)]), 0)
            with output.open() as stream:
                reader = csv.DictReader(stream, delimiter='\t')
                hits = list(reader)
                self.assertEqual(reader.fieldnames, [
                    'reference_chain', 'source_path', 'fold_locator', 'input chain',
                    'input description', 'rmsd_A', 'aligned_ca',
                ])
            self.assertEqual(self.pair_script.read_hits(output), {'A': hits})
        self.assertEqual([r['input chain'] for r in hits], ['B', 'A'])
        self.assertTrue(all(r['reference_chain'] == 'A' and r['fold_locator'] == rows[0]['fold_locator']
                            for r in hits))
        self.assertIn('Reference chain a: 0/2 hits', log.getvalue())

    def test_directory_cli_aggregates_hits_with_reference_filenames(self):
        fixture = Path(__file__).resolve().parents[1] / 'fixtures' / 'traf_slim' / '1L0A.cif.gz'
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            references = root / 'references'
            references.mkdir()
            shutil.copyfile(fixture, references / 'b.cif.gz')
            shutil.copyfile(fixture, references / 'a.cif.gz')
            (references / 'ignored.pdb').touch()
            (references / 'nested.cif.gz').mkdir()
            (references / 'nested.cif.gz' / 'ignored.cif.gz').touch()
            manifest = root / 'manifest.tsv'
            output = root / 'hits.tsv'
            rows = make_rows(str(root/'query.zip'), '.', '1234abcd', 'abcdef12', '',
                             [('DD1', 'A')], source_type='alphafold', seed=42)
            write_cache(manifest, COLUMNS, rows)
            ref = next(chain for chain in self.script.reference_chains(fixture).values() if len(chain.ca) >= 3)
            query = Chain(ref.sequence, tuple(range(1, len(ref.ca) + 1)), ref.ca)
            log = io.StringIO()
            args = ['--manifest', str(manifest), '--reference', str(references), '--output', str(output)]
            with patch.object(self.script, 'manifest_chains', return_value=iter(zip(rows, (query,)))) as load, \
                    contextlib.redirect_stderr(log):
                self.assertEqual(self.script.main(args), 0)
            load.assert_called_once()
            with output.open() as stream:
                reader = csv.DictReader(stream, delimiter='\t')
                hits = list(reader)
                self.assertEqual(reader.fieldnames, ['reference_file', *self.script.HIT_COLUMNS])
            filenames = [r['reference_file'] for r in hits]
            self.assertEqual(set(filenames), {'a.cif.gz', 'b.cif.gz'})
            self.assertEqual(filenames, sorted(filenames))
            first = [dict(r, reference_file='b.cif.gz') for r in hits if r['reference_file'] == 'a.cif.gz']
            self.assertEqual(first, [r for r in hits if r['reference_file'] == 'b.cif.gz'])
            selected = root / 'a-hits.tsv'
            write_cache(selected, reader.fieldnames, [r for r in hits if r['reference_file'] == 'a.cif.gz'])
            self.assertTrue(self.pair_script.read_hits(selected))
            self.assertIn('Reference file a.cif.gz', log.getvalue())
            self.assertIn('Reference file b.cif.gz', log.getvalue())

    def test_directory_cli_rejects_empty_directory_and_manifest_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / 'manifest.tsv'
            references = root / 'references'
            references.mkdir()
            args = ['--manifest', str(manifest), '--reference', str(references)]
            log = io.StringIO()
            with contextlib.redirect_stderr(log), self.assertRaises(SystemExit):
                self.script.main([*args, '--output', str(root / 'hits.tsv')])
            self.assertIn('no *.cif.gz reference files', log.getvalue())
            self.assertFalse((root / 'hits.tsv').exists())

            (references / 'sample.cif.gz').touch()
            manifest.write_text('keep this manifest')
            log = io.StringIO()
            with contextlib.redirect_stderr(log), self.assertRaises(SystemExit):
                self.script.main([*args, '--output', str(manifest)])
            self.assertIn('--output must be a separate .tsv file', log.getvalue())
            self.assertEqual(manifest.read_text(), 'keep this manifest')

    def test_directory_cli_keeps_previous_output_on_invalid_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            references = root / 'references'
            references.mkdir()
            good, bad = (references / f'{name}.cif.gz' for name in ('a', 'b'))
            good.touch()
            bad.touch()
            manifest = root / 'manifest.tsv'
            output = root / 'hits.tsv'
            output.write_text('previous results\n')
            rows = make_rows(str(root/'query.zip'), '.', '1234abcd', 'abcdef12', '',
                             [('DD1', 'A')], source_type='alphafold', seed=42)
            write_cache(manifest, COLUMNS, rows)
            log = io.StringIO()
            with patch.object(self.script, 'reference_chains', side_effect=[{'A': self.reference},
                                                                            ValueError('invalid CIF')]), \
                    patch.object(self.script, 'manifest_chains', return_value=iter(zip(rows, (self.query,)))), \
                    contextlib.redirect_stderr(log), self.assertRaises(SystemExit):
                self.script.main(['--manifest', str(manifest), '--reference', str(references), '--output', str(output)])
            self.assertIn(f'{bad}: invalid CIF', log.getvalue())
            self.assertEqual(output.read_text(), 'previous results\n')
