import csv
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from tests.scripts.helpers import load_script


ROOT = Path(__file__).resolve().parents[2]
CALIBRATION = load_script(ROOT / 'data' / 'interface-calibration' / 'check.py')


class CalibrationTests(TestCase):
    def test_command_exits_nonzero_for_wrong_expected_verdict(self):
        fixture = {'case': '1rop-crystal', 'model': '1', 'patch label': 'p1',
                   'confidence': 'NULL', 'chemical feasibility': 'false', 'interface': 'Canonical',
                   'total buried surface area': '2154.78', 'pDockQ2 max': '',
                   'tight-contact residues 1': '26', 'tight-contact residues 2': '26'}

        def score(requests, output, **kwargs):
            snapshot = CALIBRATION.DIRECTORY / '1rop' / 'scores.tsv'
            with snapshot.open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
            for row in rows:
                row['source'] = requests[0].locator
            with output.open('w', newline='') as stream:
                writer = csv.DictWriter(stream, rows[0].keys(), delimiter='\t')
                writer.writeheader()
                writer.writerows(rows)
            return 0

        with TemporaryDirectory() as directory:
            expected = Path(directory) / 'expectations.tsv'
            with expected.open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fixture.keys(), delimiter='\t')
                writer.writeheader()
                writer.writerow(fixture)
            output = StringIO()
            with (patch.object(CALIBRATION, 'EXPECTATIONS', expected),
                  patch.dict(CALIBRATION.CASES, {'1rop-crystal': CALIBRATION.CASES['1rop-crystal']}, clear=True),
                  patch.object(CALIBRATION, 'find_dssp', return_value='mkdssp'),
                  patch.object(CALIBRATION, 'run', side_effect=score), redirect_stdout(output)):
                self.assertEqual(CALIBRATION.main([]), 1)
        self.assertIn("FAIL 1rop-crystal model 1 patch p1 chain A: chemical feasibility expected 'false', got 'true'",
                      output.getvalue())
        self.assertIn('0/1 calibration cases passed', output.getvalue())

    def test_comparison_reports_missing_and_extra_patches(self):
        expected = {('0', 'p1'): {}}
        actual = {('1', 'p2'): []}
        self.assertEqual(list(CALIBRATION.compare('1rop-crystal', ('A', 'B'), actual, expected)), [
            '1rop-crystal model 0 patch p1: missing patch',
            '1rop-crystal model 1 patch p2: unexpected patch',
        ])

    def test_comparison_checks_contacts_buried_area_and_absence_of_prediction_confidence(self):
        key = ('2', 'p1')
        row = {'confidence': 'NULL', 'chemical feasibility': 'true', 'interface': 'Variant',
               'patch_id': 'patch', 'total buried surface area': '1002.0', 'pDockQ2 max': '',
               'tight-contact residues': '3'}
        actual = {key: [dict(row, chain='A'), dict(row, chain='B', **{'tight-contact residues': '4'})]}
        reference = {**row, 'total buried surface area': '1000.0',
                     'tight-contact residues 1': '3', 'tight-contact residues 2': '4'}
        self.assertEqual(list(CALIBRATION.compare('2n97-nmr', ('A', 'B'), actual, {key: reference})), [])

        reference.update({'total buried surface area': '999.9', 'tight-contact residues 2': '3'})
        for chain_row in actual[key]:
            chain_row['pDockQ2 max'] = '0.935'
        errors = list(CALIBRATION.compare('2n97-nmr', ('A', 'B'), actual, {key: reference}))
        self.assertEqual(len(errors), 5)
        self.assertTrue(any('chain B: tight-contact residues 2' in error for error in errors))
        self.assertTrue(any('total buried surface area' in error for error in errors))
        self.assertTrue(any('pDockQ2 max' in error for error in errors))
