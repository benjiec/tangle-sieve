import csv
import hashlib
import io
import json
import os
import struct
from datetime import datetime, timezone
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

from sieve.alphafold_files import discover, model_number, zip_timestamp
from sieve.alphafold_manifest import COLUMNS, chain_sequences, fold_id, sequence_id, read_candidates, run


def cif(sequences=('AC', 'AC', 'DE')):
    names = dict(A='ALA', C='CYS', D='ASP', E='GLU')
    text = 'data_test\nloop_\n_entity.id\n_entity.type\n'
    text += ''.join(f'{i} polymer\n' for i in range(1, len(sequences)+1))
    text += '#\nloop_\n_struct_asym.id\n_struct_asym.entity_id\n'
    text += ''.join(f'{chr(64+i)} {i}\n' for i in range(1, len(sequences)+1))
    text += '#\nloop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n'
    text += ''.join(f'{i} {n} {names[a]}\n' for i, seq in enumerate(sequences, 1) for n, a in enumerate(seq, 1))
    text += '#\nloop_\n_atom_site.label_asym_id\n_atom_site.auth_asym_id\n_atom_site.label_seq_id\n_atom_site.label_comp_id\n'
    text += ''.join(f'{chr(64+i)} {chr(64+i)} {n} {names[a]}\n' for i,seq in enumerate(sequences,1) for n,a in enumerate(seq,1))
    return text+'#\n'


def archive_bytes(members):
    from sieve.alphafold_files import request_name
    members = dict(members)
    for name in list(members):
        if model_number(name) is not None:
            members.setdefault(request_name(name), json.dumps([{'modelSeeds': ['42']}]))
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, 'w') as archive:
        for name, text in members.items():
            archive.writestr(name, text)
    return stream.getvalue()


class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.inputs = self.root / 'folds'
        self.inputs.mkdir()
        self.fasta = self.root / 'candidates.faa'
        self.fasta.write_text('>first full header\nAC\n>second full header\nDE\n')
        self.output = self.root / 'manifest.tsv'
        self.log = io.StringIO()

    def fold(self, name='one', sequences=('AC', 'AC', 'DE')):
        folder = self.inputs / name
        folder.mkdir(parents=True, exist_ok=True)
        for i in range(5):
            (folder / f'fold_model_{i}.cif').write_text(cif(sequences))
        (folder / 'fold_job_request.json').write_text(json.dumps([{'modelSeeds': ['42']}]))
        return folder

    def run_manifest(self):
        return run(self.inputs, self.fasta, self.output, self.log)

    def rows(self):
        with self.output.open() as stream:
            return list(csv.DictReader(stream, delimiter='\t'))

    def test_hash(self):
        seqs = ['DE', 'AC', 'AC']
        expected = hashlib.sha1(b'["AC","AC","DE"]').hexdigest()[-8:]
        self.assertEqual(sequence_id(seqs), expected)
        self.assertEqual(sequence_id(seqs), sequence_id(reversed(seqs)))
        self.assertNotEqual(sequence_id(['A', 'CD']), sequence_id(['AC', 'D']))
        self.assertNotEqual(sequence_id(['AC']), sequence_id(['AC', 'AC']))
        self.assertEqual(fold_id(42, seqs), hashlib.sha1(b'[42,["AC","AC","DE"]]').hexdigest()[-8:])
        self.assertEqual(fold_id(42, seqs), fold_id(42, reversed(seqs)))
        self.assertNotEqual(fold_id(42, seqs), fold_id(43, seqs))

    def test_fasta_errors_collect_and_prevent_scan(self):
        self.fasta.write_text('stray\n>one\nac\n>two\nAC\n>\n>bad\nA*\n')
        with patch('sieve.alphafold_manifest.discover', side_effect=AssertionError):
            self.assertEqual(self.run_manifest(), 1)
        for message in ['duplicate sequence', 'empty FASTA header', 'empty sequence', 'invalid sequence', 'before first']:
            self.assertIn(message, self.log.getvalue())
        self.assertFalse(self.output.exists())

    def test_empty_fasta(self):
        self.fasta.write_text('')
        self.assertEqual(self.run_manifest(), 1)
        self.assertIn('no FASTA records', self.log.getvalue())

    def test_full_header_and_normalization(self):
        self.fasta.write_text('>  id description\twith spaces  \n a c\n')
        errors = []
        self.assertEqual(read_candidates(self.fasta, errors.append), {'AC': '  id description\twith spaces  '})
        self.assertEqual(errors, [])

    def test_copies_and_cache_preserved_without_parse(self):
        self.fold()
        self.assertEqual(self.run_manifest(), 0)
        rows = self.rows()
        self.assertEqual(len(rows), 3)
        self.assertEqual(list(rows[0])[-1], 'seed')
        self.assertEqual([r['seed'] for r in rows], ['42'] * 3)
        self.assertEqual([r['input chain'] for r in rows], ['A','B','C'])
        self.assertEqual([r['input description'] for r in rows], ['first full header']*2+['second full header'])
        self.fasta.write_text('>new full header\nAC\n>second\nDE\n>added\nAA\n')
        with patch('sieve.alphafold_manifest.identify', side_effect=AssertionError):
            self.assertEqual(self.run_manifest(), 0)
            self.assertEqual(self.run_manifest(), 0)
        self.assertEqual(self.rows(), rows)

    def test_old_manifest_rejected_without_changes(self):
        self.fold()
        self.assertEqual(self.run_manifest(), 0)
        rows = self.rows()
        for missing_column in ('sequence_id', 'seed'):
            with self.subTest(missing_column=missing_column):
                columns = [column for column in COLUMNS if column != missing_column]
                with self.output.open('w', newline='') as stream:
                    writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', extrasaction='ignore')
                    writer.writeheader()
                    writer.writerows(rows)
                original = self.output.read_bytes()
                with self.assertRaisesRegex(ValueError, 'remove it and regenerate'):
                    self.run_manifest()
                self.assertEqual(self.output.read_bytes(), original)

    def test_fail_continue_then_retry(self):
        self.fold('bad', ('AA',))
        self.fold('good')
        self.assertEqual(self.run_manifest(), 1)
        self.assertIn('ERROR: AA not found in ', self.log.getvalue())
        self.assertEqual(len(self.rows()), 3)
        self.fasta.write_text(self.fasta.read_text()+'>missing\nAA\n')
        self.assertEqual(self.run_manifest(), 0)
        self.assertEqual(len(self.rows()), 4)
        self.assertIn('cached: 1', self.log.getvalue())

    def test_missing_sequences_each_start_error_line(self):
        folder = self.fold('missing', ('AA', 'CC', 'AA'))
        self.assertEqual(self.run_manifest(), 1)
        lines = [line for line in self.log.getvalue().splitlines() if line.startswith('ERROR:')]
        self.assertEqual(lines, [
            f'ERROR: {sequence} not found in {folder.resolve()}::. chain {chain}'
            for chain, sequence in [('A', 'AA'), ('B', 'CC'), ('C', 'AA')]
        ])
        self.assertFalse(self.output.exists())

    def test_changed_fold_stays_cached_until_rows_deleted(self):
        folder = self.fold()
        self.assertEqual(self.run_manifest(), 0)
        original = self.output.read_bytes()
        (folder / 'fold_model_1.cif').write_text(cif(('AA',)))
        with patch.object(Path, 'read_text', side_effect=AssertionError('cached model read')):
            self.assertEqual(self.run_manifest(), 0)
        self.assertEqual(self.output.read_bytes(), original)
        self.output.write_text(original.decode().splitlines()[0] + '\n')
        self.assertEqual(self.run_manifest(), 1)
        self.assertIn('differ across models', self.log.getvalue())

    def test_removed_fasta_sequence_leaves_cache_unchanged(self):
        self.fold()
        self.assertEqual(self.run_manifest(), 0)
        original = self.output.read_bytes()
        self.fasta.write_text('>first\nAC\n')
        self.assertEqual(self.run_manifest(), 0)
        self.assertEqual(self.output.read_bytes(), original)

    def test_invalid_fasta_leaves_legacy_cache_untouched(self):
        self.fold()
        self.assertEqual(self.run_manifest(), 0)
        rows = [dict(row, source_fingerprint='old') for row in self.rows()]
        with self.output.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
        original = self.output.read_bytes()
        self.fasta.write_text('>first\nAC\n>duplicate\nAC\n')
        self.assertEqual(self.run_manifest(), 1)
        self.assertEqual(self.output.read_bytes(), original)

    def test_nested_zip_and_duplicates_and_templates(self):
        self.fold()
        inner = archive_bytes({'deep/fold_model_0.cif': cif(), 'deep/templates/hit.cif': 'bad'})
        (self.inputs / 'outer.zip').write_bytes(archive_bytes({'inside.zip': inner, 'other/fold_model_0.cif': cif()}))
        (self.inputs / '._junk.zip').write_text('ignored')
        self.assertEqual(self.run_manifest(), 0)
        rows = self.rows()
        self.assertEqual(len(rows), 9)
        self.assertEqual({r['seed'] for r in rows}, {'42'})
        self.assertEqual(len({r['fold_id'] for r in rows}), 1)
        self.assertEqual({r['fold_path'] for r in rows}, {'.', 'inside.zip!/deep', 'other'})

    def test_bad_archives_continue(self):
        self.fold()
        (self.inputs / 'bad.zip').write_text('bad')
        (self.inputs / 'nested.zip').write_bytes(archive_bytes({'bad.zip': b'bad', 'ok/fold_model_0.cif': cif()}))
        self.assertEqual(self.run_manifest(), 1)
        self.assertEqual(len(self.rows()), 6)

    def test_duplicate_model_number(self):
        folder = self.fold()
        (folder / 'other_model_0.cif').write_text(cif())
        self.assertEqual(self.run_manifest(), 1)
        self.assertIn('duplicate model numbers', self.log.getvalue())

    def test_unknown_residue_and_nonpolymer_rejected(self):
        for text in [cif().replace('ALA', 'UNK'), cif().replace('1 polymer', '1 non-polymer')]:
            with self.assertRaises(ValueError):
                chain_sequences(text)

    def test_invalid_cache_and_input_overwrite(self):
        self.output.write_text('wrong\n')
        with self.assertRaises(ValueError):
            self.run_manifest()
        with self.assertRaises(ValueError):
            run(self.inputs, self.fasta, self.fasta)

    def test_no_folds(self):
        self.assertEqual(self.run_manifest(), 1)
        self.assertIn('no folds found', self.log.getvalue())

    def test_unrecognized_fold_reports_error(self):
        self.fold('good')
        bad = self.inputs / 'bad'
        bad.mkdir()
        (bad / 'fold_job_request.json').write_text('{}')
        self.assertEqual(self.run_manifest(), 1)
        self.assertIn('no recognized model CIF', self.log.getvalue())
        self.assertEqual(len(self.rows()), 3)

    def test_checkpoint_survives_later_interruption(self):
        from sieve.alphafold_manifest import identify
        self.fold('a')
        self.fold('b')
        calls = []
        def interrupted(fold, candidates):
            calls.append(fold)
            if len(calls) == 2:
                raise KeyboardInterrupt()
            return identify(fold, candidates)
        with patch('sieve.alphafold_manifest.identify', side_effect=interrupted):
            with self.assertRaises(KeyboardInterrupt):
                self.run_manifest()
        self.assertEqual(len(self.rows()), 3)
        self.assertEqual(self.run_manifest(), 0)
        self.assertEqual(len(self.rows()), 6)

    def test_failed_atomic_replace_keeps_previous_manifest(self):
        self.fold('a')
        self.assertEqual(self.run_manifest(), 0)
        original = self.output.read_bytes()
        self.fold('b')
        with patch('sieve.alphafold_cache.os.replace', side_effect=OSError('disk failure')):
            with self.assertRaises(OSError):
                self.run_manifest()
        self.assertEqual(self.output.read_bytes(), original)

    def test_more_than_five_inputs(self):
        seqs = ('A', 'C', 'D', 'E', 'AA', 'CC')
        self.fasta.write_text(''.join(f'>description {seq}\n{seq}\n' for seq in seqs))
        self.fold('six', (*seqs, 'A'))
        self.assertEqual(self.run_manifest(), 0)
        self.assertEqual(len(self.rows()), 7)
        self.assertEqual(len(self.rows()[0]), 10)

    def test_directory_timestamp_latest_model_and_cache_frozen(self):
        folder = self.fold()
        for index, model in enumerate(sorted(folder.glob('*.cif'))):
            os.utime(model, (1700000000 + index, 1700000000 + index))
        self.assertEqual(self.run_manifest(), 0)
        expected = datetime.fromtimestamp(1700000004, timezone.utc).isoformat().replace('+00:00', 'Z')
        self.assertEqual(self.rows()[0]['timestamp'], expected)
        os.utime(folder/'fold_model_0.cif', (1800000000, 1800000000))
        self.assertEqual(self.run_manifest(), 0)
        self.assertEqual(self.rows()[0]['timestamp'], expected)

    def test_zip_timestamp_utc_and_unzoned_fallback(self):
        first = zipfile.ZipInfo('fold_model_0.cif', (2020, 1, 1, 1, 2, 4))
        second = zipfile.ZipInfo('fold_model_1.cif', (2020, 1, 2, 1, 2, 6))
        self.assertEqual(zip_timestamp([first, second]), '2020-01-02T01:02:06')
        for index, info in enumerate((first, second)):
            info.extra = struct.pack('<HHBI', 0x5455, 5, 1, 1700000000 + index)
        expected = datetime.fromtimestamp(1700000001, timezone.utc).isoformat().replace('+00:00', 'Z')
        self.assertEqual(zip_timestamp([first, second]), expected)
        second.extra = b''
        self.assertEqual(zip_timestamp([first, second]), '2020-01-02T01:02:06')
        second.extra = b'\x55\x54\x05\x00\x01'
        self.assertEqual(zip_timestamp([first, second]), '2020-01-02T01:02:06')

    def test_nested_zip_timestamp_uses_model_not_outer_archive(self):
        inner = io.BytesIO()
        with zipfile.ZipFile(inner, 'w') as archive:
            archive.writestr(zipfile.ZipInfo('fold_model_0.cif', (2020, 2, 3, 4, 5, 6)), cif())
            archive.writestr('fold_job_request.json', json.dumps([{'modelSeeds': ['42']}]))
        (self.inputs/'outer.zip').write_bytes(archive_bytes({'inner.zip': inner.getvalue()}))
        self.assertEqual(self.run_manifest(), 0)
        self.assertEqual(self.rows()[0]['timestamp'], '2020-02-03T04:05:06')

    def test_rejects_duplicate_or_incomplete_tall_cache(self):
        self.fold()
        self.assertEqual(self.run_manifest(), 0)
        rows = self.rows()
        for bad_rows in ([rows[0], rows[0]], [dict(rows[0], **{'input chain': ''})]):
            with self.output.open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=COLUMNS, delimiter='\t')
                writer.writeheader()
                writer.writerows(bad_rows)
            with self.assertRaises(ValueError):
                self.run_manifest()

    def test_duplicate_full_headers_stop_before_scan(self):
        self.fasta.write_text('>same full header\nAC\n>same full header\nDE\n>same full header\nAA\n')
        with patch('sieve.alphafold_manifest.discover', side_effect=AssertionError):
            self.assertEqual(self.run_manifest(), 1)
        self.assertEqual(self.log.getvalue().count('duplicate FASTA header'), 2)
        self.assertFalse(self.output.exists())
        self.fasta.write_text('>same different header\nAC\n>same other header\nDE\n')
        errors = []
        read_candidates(self.fasta, errors.append)
        self.assertEqual(errors, [])

    def test_seed_validation_and_continue(self):
        self.fold('good')
        bad = self.fold('bad')
        request = bad/'fold_job_request.json'
        for data in ({}, {'modelSeeds': []}, {'modelSeeds': ['1', '2']},
                     {'modelSeeds': [True]}, {'modelSeeds': [-1]},
                     {'modelSeeds': ['bad']}, {'modelSeeds': [1.2]}, []):
            with self.subTest(data=data):
                request.write_text(json.dumps(data))
                self.assertEqual(self.run_manifest(), 1)
                self.assertEqual(len(self.rows()), 3)
        request.unlink()
        self.assertEqual(self.run_manifest(), 1)
        request.write_text(json.dumps([{'modelSeeds': [42]}]))
        self.assertEqual(self.run_manifest(), 0)
        self.assertEqual(len(self.rows()), 6)
        self.assertEqual(len({r['fold_id'] for r in self.rows()}), 1)

    def test_distinct_seeds_change_fold_id_and_preserve_sequence_id(self):
        first = self.fold('one')
        other = self.fold('two')
        large_seed = '12345678901234567890'
        (first/'fold_job_request.json').write_text(json.dumps({'modelSeeds': [0]}))
        (other/'fold_job_request.json').write_text(json.dumps([{'modelSeeds': [large_seed]}]))
        self.assertEqual(self.run_manifest(), 0)
        rows = self.rows()
        self.assertEqual([row['seed'] for row in rows], ['0'] * 3 + [large_seed] * 3)
        self.assertEqual(len({row['sequence_id'] for row in rows}), 1)
        self.assertEqual(rows[0]['fold_id'], fold_id(0, ['AC', 'AC', 'DE']))
        self.assertEqual(rows[3]['fold_id'], fold_id(int(large_seed), ['AC', 'AC', 'DE']))

    def test_model_filter(self):
        self.assertEqual(model_number('dir/fold_model_4.cif'), 4)
        for name in ['templates/hit.cif', '__MACOSX/fold_model_0.cif', '._fold_model_0.cif']:
            self.assertIsNone(model_number(name))


if __name__ == '__main__':
    unittest.main()

class TallManifestTests(unittest.TestCase):
    def test_author_mapping_matches_patch_parser(self):
        from Bio.PDB import MMCIFIO
        from Bio.PDB.MMCIF2Dict import MMCIF2Dict
        from sieve.alphafold_manifest import author_chain_ids
        from sieve.alphafold_pdockq2 import parse_model
        from tests.sieve.test_alphafold_overlap import fixture
        text=fixture([('A','AAAA',[0,0,0]),('B','CCCC',[6,0,0])])
        data=MMCIF2Dict(io.StringIO(text))
        data['_atom_site.auth_asym_id']=['X' if c=='A' else 'YZ' for c in data['_atom_site.label_asym_id']]
        writer=MMCIFIO();writer.set_dict(data);stream=io.StringIO();writer.save(stream)
        text=stream.getvalue()
        mapping=author_chain_ids(text,chain_sequences(text))
        residues,_=parse_model(text,dict(token_chain_ids=['X']*4+['YZ']*4,
            token_res_ids=[1,2,3,4]*2,pae=[[1]*8 for _ in range(8)]))
        self.assertEqual(mapping,{'A':'X','B':'YZ'})
        self.assertEqual(set(mapping.values()),set(residues))
        data['_atom_site.auth_asym_id']=['X']*len(data['_atom_site.auth_asym_id'])
        writer.set_dict(data);stream=io.StringIO();writer.save(stream)
        with self.assertRaisesRegex(ValueError,'ambiguous'):
            author_chain_ids(stream.getvalue(),{'A':None,'B':None})

    def test_mapping_differs_across_models(self):
        case=ManifestTests();case.setUp()
        try:
            folder=case.fold()
            model=folder/'fold_model_1.cif'
            model.write_text(model.read_text().replace('A A 1','A X 1').replace('A A 2','A X 2'))
            self.assertEqual(case.run_manifest(),1)
            self.assertIn('chain IDs differ across models',case.log.getvalue())
            self.assertFalse(case.output.exists())
        finally:case.doCleanups()

    def test_grouping_noncontiguous_rows_and_validation(self):
        from sieve.alphafold_manifest import group_manifest_rows
        base=dict(fold_locator='/one',fold_id='12345678',sequence_id='aaaaaaaa',
                  **{'input chain':'A','input description':'same header'})
        other=dict(base,fold_locator='/two')
        second=dict(base,**{'input chain':'B'})
        groups=group_manifest_rows([base,other,second])
        self.assertEqual(list(groups),['/one','/two'])
        self.assertEqual(len(groups['/one']),2)
        for bad in (base,dict(second,sequence_id='bbbbbbbb'),dict(second,timestamp='different'),
                    dict(second,**{'input description':''}),dict(second,**{'input chain':''})):
            with self.assertRaises(ValueError):group_manifest_rows([base,bad])
        with self.assertRaisesRegex(ValueError, 'contradictory manifest metadata'):
            group_manifest_rows([dict(base, seed='42'), dict(second, seed='43')])
