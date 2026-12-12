import contextlib
import io
from pathlib import Path
import tempfile
import unittest

import numpy as np

from sieve.alphafold_cache import write_cache
from sieve.alphafold_manifest import COLUMNS, make_rows, read_manifest_groups
from tests.scripts.helpers import load_script
from tests.sieve.test_alphafold_manifest import archive_bytes, cif


class DomainPoseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[2] / 'scripts' / 'alphafold-domain-poses.py'
        cls.script = load_script(path)

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.xyz = np.array([[0., 0., 0.], [5., 0., 0.], [0., 4., 0.], [0., 0., 3.],
                             [1., 2., 3.]])

    def archive(self, name, conformations, sequences=None, model=0):
        path = self.root / f'{name}.zip'
        if sequences is None:
            sequences = ['AAAAA'] * len(conformations)
        header, tail = cif(sequences).split('_atom_site.label_comp_id\n')
        header += ('_atom_site.label_comp_id\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.type_symbol\n'
                   '_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n')
        atoms = []
        for line in tail.splitlines():
            if line == '#':
                continue
            label, _, position, residue = line.split()
            author = label.lower()
            x, y, z = conformations[ord(label) - ord('A')][int(position) - 1]
            if np.isfinite(x):
                atoms.append(f'{label} {author} {position} {residue} {len(atoms) + 1} CA C {x} {y} {z}')
        path.write_bytes(archive_bytes({f'fold_model_{model}.cif': header + '\n'.join(atoms) + '\n#\n'}))
        return path

    def rows(self, archive, inputs):
        return make_rows(str(archive), '.', '1234abcd', 'abcdef12', '', inputs,
                         source_type='alphafold', seed=42)

    def test_alignment_removes_only_rigid_motion(self):
        xyz = self.xyz
        rotated = xyz[:, [1, 2, 0]] + 4
        self.assertAlmostEqual(self.script.aligned_rmsd(xyz, rotated), 0)
        reflected = xyz * [-1, 1, 1]
        self.assertGreater(self.script.aligned_rmsd(xyz, reflected), 0.1)
        sparse = xyz.copy()
        sparse[-1] = np.nan
        self.assertEqual(self.script.aligned_rmsd(xyz, sparse), float('inf'))

    def test_coverage_is_measured_over_shared_sequence_positions(self):
        xyz = np.concatenate([self.xyz, self.xyz + 4])
        first = xyz.copy()
        second = xyz.copy()
        first[0] = second[0] = np.nan
        self.assertAlmostEqual(self.script.aligned_rmsd(first, second), 0)
        second[0] = xyz[0]
        second[1] = np.nan
        self.assertEqual(self.script.aligned_rmsd(first, second), float('inf'))

    def test_keeps_distinct_chains_from_same_fold_and_preserves_manifest_columns(self):
        xyz = self.xyz
        cross = self.archive('cross', (xyz, xyz * 2, xyz + 30, xyz, xyz),
                             ('AAAAA', 'AAAAA', 'AAAAA', 'AAAAA', 'AAAAC'))
        monomer = self.archive('mono', (xyz * 3,))
        tandem = self.archive('tandem', (xyz,))
        manifest = self.root / 'manifest.tsv'
        domains = self.root / 'domains.tsv'
        out = self.root / 'catalog.tsv'
        rows = [
            *self.rows(cross, [('first DD', 'a'), ('first DD', 'b'), ('first DD', 'c'), ('CARD', 'd'),
                              ('first DD', 'e')]),
            *self.rows(monomer, [('first DD', 'a')]),
            *self.rows(tandem, [('second DD', 'a')]),
        ]
        write_cache(manifest, COLUMNS, rows)
        domains.write_text('Sequence Name\tDomain Type\nfirst DD\tDD\nsecond DD\tDD\nCARD\tCARD\n')
        args = ['--manifest', str(manifest), '--domain-file', str(domains), '--output', str(out)]
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(self.script.main(args), 0)
        self.assertEqual(out.read_text().splitlines()[0].split('\t'), COLUMNS)
        observed = list(read_manifest_groups(out).values())
        self.assertEqual({(Path(r['source_path']).stem, r['input chain']) for group in observed for r in group},
                         {('cross', 'a'), ('cross', 'b'), ('cross', 'e'), ('mono', 'a'), ('tandem', 'a')})

    def test_prefers_single_chain_for_equivalent_conformation(self):
        cross = self.archive('cross', (self.xyz, self.xyz))
        monomer = self.archive('mono', (self.xyz + 7,))
        groups = {rows[0]['fold_locator']: rows for rows in
                  (self.rows(cross, [('DD', 'a'), ('DD', 'b')]), self.rows(monomer, [('DD', 'a')]))}
        observed = self.script.scan(groups, {'DD': 'DD'}, 'DD')
        retained, = self.script.representatives(observed, 1.5)
        self.assertEqual(retained['source_path'], str(monomer))

    def test_invalid_chain_and_missing_model_report_fold_locator(self):
        for archive, chain, diagnostic in (
            (self.archive('no-model-zero', (self.xyz,), model=1), 'a', 'model 0'),
            (self.archive('missing-chain', (self.xyz,)), 'z', "chain 'z'"),
        ):
            rows = self.rows(archive, [('DD', chain)])
            locator = rows[0]['fold_locator']
            with self.assertRaises(ValueError) as context:
                self.script.scan({locator: rows}, {'DD': 'DD'}, 'DD')
            self.assertIn(locator, str(context.exception))
            self.assertIn(diagnostic, str(context.exception))
