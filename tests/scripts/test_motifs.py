import csv
from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from tangle.detected import DetectedTable
from tests.scripts.helpers import load_script


class MotifScannerTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[2] / "scripts" / "motifs.py"
        cls.script = load_script(str(path))

    def scan(self, fasta, domains=None, *, gzip_pfam=False):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input.faa"
            output = Path(directory) / "output.tsv"
            source.write_text(fasta)
            args = [str(source), str(output)]
            if domains is not None:
                suffix = ".gz" if gzip_pfam else ""
                pfam_tsv = Path(directory) / f"pfam.tsv{suffix}"
                DetectedTable.write_tsv(str(pfam_tsv), [
                    dict(detection_type="sequence", detection_method="hmm", batch="test-pfam",
                         query_accession=query, query_database="_", target_accession=family,
                         target_database="Pfam-A", query_start=start, query_end=end)
                    for query, family, start, end in domains
                ])
                args += ["--pfam-tsv", str(pfam_tsv)]
            with patch.object(self.script, "unique_batch", return_value="test-batch") as batch:
                self.script.main(args)
                batch.assert_called_once_with()
            with output.open(newline="") as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                self.assertIn("query_accession", reader.fieldnames)
                return list(reader)

    def test_catalytic_patterns_and_coordinates(self):
        rows = self.scan(
            ">kinase description\nVAIKAAIAVK\nHRDDFG\n"
            ">caspase\nQACRGAAQACQG"
        )
        self.assertEqual([
            (row["query_accession"], row["target_accession"], row["target_model"],
             row["query_start"], row["query_end"], row["target_end"])
            for row in rows
        ], [
            ("kinase", "kinase_beta3_lysine", "VAIK", "0", "4", "4"),
            ("kinase", "kinase_beta3_lysine", "IAVK", "6", "10", "4"),
            ("kinase", "kinase_hrd", "HRD", "10", "13", "3"),
            ("kinase", "kinase_dfg", "DFG", "13", "16", "3"),
            ("caspase", "caspase_catalytic_cysteine", "QACRG", "0", "5", "5"),
            ("caspase", "caspase_catalytic_cysteine", "QACQG", "7", "12", "5"),
        ])
        for row in rows:
            self.assertEqual(row["detection_type"], "sequence")
            self.assertEqual(row["detection_method"], "other")
            self.assertEqual(row["batch"], "test-batch")
            self.assertEqual(row["query_database"], "_")
            self.assertEqual(row["target_database"], "Motif")
            self.assertEqual(row["target_start"], "1")

    def test_near_matches_and_short_sequences(self):
        self.assertEqual(self.scan(
            ">kinase\nVAIQAAHRNAADFA\n"
            ">caspase\nQASRGAQACRA\n"
            ">short\nQA\n"
        ), [])

    def test_caspase_bir_patterns_and_coordinates(self):
        rows = self.scan(
            ">caspase\nQQDQQDAVPFWQQDSQEQQACRG\n"
            ">wrong_first\nQQQDAVPF\n"
            ">wrong_aspartate\nDQQEAVPF\n"
            ">wrong_aspartate_neighbor\nDQQDTVPF\n"
            ">wrong_proline_position\nDQQDAVTF\n"
            ">wrong_spacing\nDQDAVPF\n"
            ">truncated\nDQQDAVP\n"
        )
        self.assertEqual([
            (row["query_accession"], row["target_accession"], row["target_model"],
             row["query_start"], row["query_end"])
            for row in rows
        ], [
            ("caspase", "caspase_catalytic_cysteine", "QACRG", "18", "23"),
            ("caspase", "caspase_bir_strict", "DQQDAVPF", "2", "10"),
            ("caspase", "caspase_bir_relaxed", "DQQDAVPF", "2", "10"),
            ("caspase", "caspase_bir_relaxed", "WQQDSQEQ", "10", "18"),
        ])

    def test_caspase_bir_requires_containment_in_one_caspase_domain(self):
        rows = self.scan(
            ">contained\nQDQQDAVPFQ\n"
            ">wrong_family\nQDQQDAVPFQ\n"
            ">no_domain\nQDQQDAVPFQ\n"
            ">crosses_start\nQDQQDAVPFQ\n"
            ">crosses_end\nQDQQDAVPFQ\n"
            ">split\nQDQQDAVPFQ\n",
            [("contained", "PF00656.28", 2, 9), ("wrong_family", "PF00069", 2, 9),
             ("crosses_start", "PF00656", 3, 9), ("crosses_end", "PF00656", 2, 8),
             ("split", "PF00656", 2, 5), ("split", "PF00656", 6, 9)],
        )
        self.assertEqual([
            (row["query_accession"], row["target_accession"], row["query_start"], row["query_end"])
            for row in rows
        ], [
            ("contained", "caspase_bir_strict", "1", "9"),
            ("contained", "caspase_bir_relaxed", "1", "9"),
        ])

    def test_traf_rules_preserve_existing_matches(self):
        rows = self.scan(">traf6\nPQEINF\n>traf2\nAAAPAQAT\n")
        self.assertEqual([
            (row["target_accession"], row["target_model"], row["query_start"], row["query_end"])
            for row in rows
        ], [
            ("traf6_binding_strict", "PQEINF", "0", "6"),
            ("traf2_binding_strict", "PAQAT", "3", "8"),
            ("traf2_binding_variant", "PAQAT", "3", "8"),
        ])

    def test_traf6_strict_excludes_internal_proline_and_terminal_histidine(self):
        sequences = ['PPEINF', 'PQPINF', 'PQEPNF', 'PQEIPF', 'PQEINP', 'PQEINH']
        rows = self.scan(''.join(f'>{seq}\n{seq}\n' for seq in sequences)
                         + '>overlap\nPQEPQEINF\n')
        self.assertEqual([(row['query_accession'], row['query_start'], row['target_model'])
                          for row in rows if row['target_accession'] == 'traf6_binding_strict'],
                         [('overlap', '3', 'PQEINF')])

    def test_permissive_only_traf_sequences_are_excluded(self):
        fasta = ">traf6_permissive_only\nPAQANH\n>traf2_permissive_only\nPAAQAAE\n"
        self.assertEqual(self.scan(fasta), [])
        self.assertEqual(self.scan(fasta, []), [])

    def test_empty_input_writes_header(self):
        self.assertEqual(self.scan(""), [])

    def test_traf_excludes_any_domain_overlap(self):
        rows = self.scan(
            ">traf6.1 description\nPQEINFAPQEINFAPQEINF\n"
            ">traf2\nPAQAT\n>no_hits\nPAQAT\n>non_pfam\nPAQAT\n",
            [("traf6.1", "PF99999", 7, 8), ("traf6.1", "PF99999.1", 20, 20),
             ("traf6", "PF99999", 1, 6), ("traf2", "PF00069", 1, 1),
             ("non_pfam", "K00001", 1, 5)],
        )
        self.assertEqual([(row["query_accession"], row["target_accession"], row["query_start"])
                          for row in rows], [
            ("traf6.1", "traf6_binding_strict", "0"),
            ("no_hits", "traf2_binding_strict", "0"),
            ("no_hits", "traf2_binding_variant", "0"),
            ("non_pfam", "traf2_binding_strict", "0"),
            ("non_pfam", "traf2_binding_variant", "0"),
        ])

    def test_catalytic_motifs_require_containment_in_one_matching_domain(self):
        rows = self.scan(
            ">kinase\nVAIKHRDDFGHRDDFG\n>caspase\nQACRGQACQG\n>unmatched\nHRDQACRG\n",
            [("kinase", "PF00069.32", 1, 4), ("kinase", "PF07714.24", 1, 4),
             ("kinase", "PF00069", 5, 6), ("kinase", "PF00069", 6, 7),
             ("kinase", "PF07714", 8, 10), ("kinase", "PF00656", 11, 13),
             ("kinase", "PF00069", 14, 15), ("caspase", "PF00656.28", 1, 5),
             ("caspase", "PF00656", 7, 10)],
            gzip_pfam=True,
        )
        self.assertEqual([(row["target_accession"], row["query_start"], row["query_end"])
                          for row in rows], [
            ("kinase_beta3_lysine", "0", "4"),
            ("kinase_dfg", "7", "10"),
            ("caspase_catalytic_cysteine", "0", "5"),
        ])

    def test_header_only_pfam_tsv_applies_rules(self):
        rows = self.scan(">traf\nPAQAT\n>catalytic\nHRDQACRG\n", [])
        self.assertEqual([row["target_accession"] for row in rows], [
            "traf2_binding_strict", "traf2_binding_variant",
        ])

    def test_pattern_without_pfam_rule_ignores_domain_overlap(self):
        motif = self.script.Motif("HRD", "unrestricted")
        with patch.object(self.script, "MOTIFS", (motif,)):
            rows = self.scan(">protein\nHRD\n", [("protein", "PF00069", 1, 3)])
        self.assertEqual([row["target_accession"] for row in rows], ["unrestricted"])

    def test_out_of_bounds_pfam_hits_skip_the_entire_protein(self):
        with redirect_stderr(StringIO()) as stderr:
            rows = self.scan(
                ">fragment\nHRDAAAPQEINF\n>valid\nHRDAAAPQEINF\n",
                [("fragment", "PF00069", 1, 3), ("fragment", "PF00069", 10, 13),
                 ("fragment", "PF00069", 20, 25), ("valid", "PF00069", 1, 3)],
            )
        self.assertEqual([(row["query_accession"], row["target_accession"]) for row in rows], [
            ("valid", "traf6_binding_strict"),
            ("valid", "kinase_hrd"),
        ])
        self.assertEqual(stderr.getvalue().splitlines(), [
            "Warning: skipping fragment: Pfam hit extends past the FASTA sequence (12 residues)",
        ])

    def test_invalid_pfam_tsv_reports_cli_error(self):
        header = "query_accession\ttarget_accession\tquery_start\tquery_end\n"
        for contents, message in (
            ("", "missing Pfam TSV columns"),
            ("query_accession\ttarget_accession\n", "missing Pfam TSV columns"),
            (header + "protein\t\t1\t3\n", "missing query or target accession"),
            (header + "protein\tPF00069\tone\t3\n", "query coordinates must be integers"),
            (header + "protein\tPF00069\t1\n", "query coordinates must be integers"),
            (header + "protein\tPF00069\t0\t3\n", "invalid Pfam query interval"),
            (header + "protein\tPF00069\t3\t2\n", "invalid Pfam query interval"),
        ):
            with self.subTest(contents=contents), tempfile.TemporaryDirectory() as directory:
                source = Path(directory) / "input.faa"
                pfam_tsv = Path(directory) / "pfam.tsv"
                output = Path(directory) / "output.tsv"
                source.write_text(">protein\nHRD\n")
                pfam_tsv.write_text(contents)
                with redirect_stderr(StringIO()) as stderr, self.assertRaises(SystemExit) as error:
                    self.script.main([str(source), str(output), "--pfam-tsv", str(pfam_tsv)])
                self.assertEqual(error.exception.code, 2)
                self.assertIn(message, stderr.getvalue())
                self.assertFalse(output.exists())

    def test_fasta_and_pfam_cannot_share_stdin(self):
        with redirect_stderr(StringIO()) as stderr, self.assertRaises(SystemExit) as error:
            self.script.main(["-", "-", "--pfam-tsv", "-"])
        self.assertEqual(error.exception.code, 2)
        self.assertIn("cannot both read from standard input", stderr.getvalue())
