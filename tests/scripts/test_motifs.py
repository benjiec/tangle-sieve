import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from tests.scripts.helpers import load_script


class MotifScannerTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[2] / "scripts" / "motifs.py"
        cls.script = load_script(str(path))

    def scan(self, fasta):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input.faa"
            output = Path(directory) / "output.tsv"
            source.write_text(fasta)
            with patch.object(self.script, "unique_batch", return_value="test-batch") as batch:
                self.script.main([str(source), str(output)])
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

    def test_traf_rules_preserve_existing_matches(self):
        rows = self.scan(">traf6\nPQEINF\n>traf2\nAAAPAQAT\n")
        self.assertEqual([
            (row["target_accession"], row["target_model"], row["query_start"], row["query_end"])
            for row in rows
        ], [
            ("traf6_binding_strict", "PQEINF", "0", "6"),
            ("traf6_binding_permissive", "PQEINF", "0", "6"),
            ("traf2_binding_strict", "PAQAT", "3", "8"),
            ("traf2_binding_variant", "PAQAT", "3", "8"),
            ("traf2_binding_permissive", "PAQAT", "3", "8"),
        ])

    def test_empty_input_writes_header(self):
        self.assertEqual(self.scan(""), [])
