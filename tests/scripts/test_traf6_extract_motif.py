import io
import unittest

from scripts.traf6_extract_motif import extract
from sieve.interface.traf_motif import RULES, TRAF6_BINDING_STRICT


class ExtractionTest(unittest.TestCase):
    def rows(self, start, end, seq='KQEPQEINFYY', **kwargs):
        data = ('query_accession\tquery_start\tquery_end\ttarget_accession\ttarget_model\n'
                'absent\tx\ty\ttraf6_binding_permissive\t\n'
                f'CD40\t{start}\t{end}\t{TRAF6_BINDING_STRICT}\tPQEINF\n')
        return list(extract(io.StringIO(data), {'CD40': seq}, **kwargs))

    def test_filter_and_coordinates(self):
        self.assertEqual(RULES['traf6'][0].name, TRAF6_BINDING_STRICT)
        self.assertEqual(self.rows(3, 9), [('CD40', '3', '9', 'KQEPQEINF', 3, 0)])
        self.assertEqual(self.rows(3, 9, upstream=1, downstream=4)[0][3:], ('EPQEINFYY', 1, 2))
        self.assertEqual(self.rows(0, 6, 'PQEINF')[0][3:], ('PQEINF', 0, 0))

    def test_invalid_input(self):
        for start, end in [(-1, 5), (2, 8), (3, 8), (6, 12), ('bad', 9)]:
            with self.subTest(start=start, end=end), self.assertRaises(ValueError):
                self.rows(start, end)
        with self.assertRaisesRegex(ValueError, 'missing columns'):
            list(extract(io.StringIO('bad\n'), {}))
        with self.assertRaisesRegex(ValueError, 'missing FASTA'):
            list(extract(io.StringIO('query_accession\tquery_start\tquery_end\ttarget_accession\n'
                                     'missing\t0\t6\ttraf6_binding_strict\n'), {}))
