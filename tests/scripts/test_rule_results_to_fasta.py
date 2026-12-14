import csv
import os
from pathlib import Path
import tempfile
import unittest

from tangle.sequence import read_fasta_as_dict, write_fasta_from_dict

from sieve.artifacts import SEQUENCE_HEADERS
from sieve.protein import CuratedProtein
from tests.fixtures import DefaultsFixture
from tests.scripts.helpers import load_script


class TestRuleResultsToFastaScript(unittest.TestCase):

    def setUp(self):
        CuratedProtein.clear_cache()
        self.fx = DefaultsFixture(self)
        self.repo = os.path.dirname(os.path.dirname(os.path.dirname(__file__)))

    def tearDown(self):
        CuratedProtein.clear_cache()
        self.fx.cleanup()

    def write_artifacts(self, artifacts):
        os.makedirs(artifacts, exist_ok=True)
        rule_name = "Leader().upstreamOfPfam('PF00081').betweenAA(-45, 0).is_mTP()"
        with open(os.path.join(artifacts, "rule-results.tsv"), "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=[
                "protein accession",
                "sequence accession",
                "genome accession",
                "contig accession",
                "pass all",
                rule_name,
                "OtherRule",
            ], delimiter="\t")
            writer.writeheader()
            writer.writerows([
                {
                    "protein accession": "p1",
                    "sequence accession": "seq1",
                    "genome accession": "g1",
                    "contig accession": "c1",
                    "pass all": "true",
                    rule_name: "true",
                    "OtherRule": "yes",
                },
                {
                    "protein accession": "p2",
                    "sequence accession": "seq2",
                    "genome accession": "g2",
                    "contig accession": "c2",
                    "pass all": "false",
                    rule_name: "true",
                    "OtherRule": "yes",
                },
                {
                    "protein accession": "p3",
                    "sequence accession": "seq3",
                    "genome accession": "g3",
                    "contig accession": "c3",
                    "pass all": "true",
                    rule_name: "false",
                    "OtherRule": "yes",
                },
            ])
        write_fasta_from_dict({
            "seq1": "MSEQONE",
            "seq2": "MSEQTWO",
            "seq3": "MSEQTHREE",
        }, os.path.join(artifacts, "sequences.faa"))
        return rule_name

    def write_sequence_mappings(self, artifacts, mappings):
        with open(os.path.join(artifacts, "sequences.tsv"), "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=SEQUENCE_HEADERS, delimiter="\t")
            writer.writeheader()
            writer.writerows({"sequence accession": candidate, "protein accession": protein}
                             for candidate, protein in mappings)

    def write_taxonomy(self):
        self.fx.write_taxonomy_rows([
            {
                "Genome Accession": "g1",
                "Genome Name": "g1 genome",
                "TaxID": "101",
                "Organism": "Example one",
                "Domain": "Eukaryota",
                "Kingdom": "Metazoa",
                "Phylum": "Cnidaria",
                "Class": "Hydrozoa",
                "Order": "Anthoathecata",
                "Family": "Hydractiniidae",
                "Genus": "Hydractinia",
                "Species": "Hydractinia symbiolongicarpus",
            },
            {
                "Genome Accession": "g3",
                "Genome Name": "g3 genome",
                "TaxID": "103",
                "Organism": "Example three",
                "Domain": "Eukaryota",
                "Kingdom": "Metazoa",
                "Phylum": "Arthropoda",
                "Class": "Insecta",
                "Order": "Diptera",
                "Family": "Drosophilidae",
                "Genus": "Drosophila",
                "Species": "Drosophila melanogaster",
            },
        ])

    def test_defaults_to_pass_all_true(self):
        script = load_script(os.path.join(self.repo, "scripts", "rule-results-to-fasta.py"))
        with tempfile.TemporaryDirectory() as tmpd:
            artifacts = os.path.join(tmpd, "artifacts")
            self.write_artifacts(artifacts)
            output = os.path.join(tmpd, "passed.faa")

            script.main(["--artifacts-dir", artifacts, "--output", output])

            self.assertEqual(read_fasta_as_dict(output), {
                "seq1": "MSEQONE",
                "seq3": "MSEQTHREE",
            })

    def test_explicit_pass_all_rule_overrides_default(self):
        script = load_script(os.path.join(self.repo, "scripts", "rule-results-to-fasta.py"))
        with tempfile.TemporaryDirectory() as tmpd:
            artifacts = os.path.join(tmpd, "artifacts")
            self.write_artifacts(artifacts)
            output = os.path.join(tmpd, "failed.faa")

            script.main(["--artifacts-dir", artifacts, "--output", output, "--rule", "pass all=false"])

            self.assertEqual(read_fasta_as_dict(output), {
                "seq2": "MSEQTWO",
            })

    def test_ands_rule_filters_with_punctuated_rule_names(self):
        script = load_script(os.path.join(self.repo, "scripts", "rule-results-to-fasta.py"))
        with tempfile.TemporaryDirectory() as tmpd:
            artifacts = os.path.join(tmpd, "artifacts")
            rule_name = self.write_artifacts(artifacts)
            output = os.path.join(tmpd, "filtered.faa")

            script.main([
                "--artifacts-dir", artifacts,
                "--output", output,
                "--rule", f"{rule_name}=true",
                "--rule", "OtherRule=yes",
            ])

            self.assertEqual(read_fasta_as_dict(output), {
                "seq1": "MSEQONE",
            })

    def test_filters_by_any_taxonomy_rank(self):
        script = load_script(os.path.join(self.repo, "scripts", "rule-results-to-fasta.py"))
        self.write_taxonomy()
        with tempfile.TemporaryDirectory() as tmpd:
            artifacts = os.path.join(tmpd, "artifacts")
            self.write_artifacts(artifacts)
            output = os.path.join(tmpd, "cnidaria.faa")

            script.main(["--artifacts-dir", artifacts, "--output", output, "--taxon", "cnidaria"])

            self.assertEqual(read_fasta_as_dict(output), {
                "seq1": "MSEQONE",
            })

    def test_original_protein_uses_mapping_and_emits_unique_originals_in_rule_order(self):
        script = load_script(os.path.join(self.repo, "scripts", "rule-results-to-fasta.py"))
        with tempfile.TemporaryDirectory() as artifacts:
            self.write_artifacts(artifacts)
            os.unlink(os.path.join(artifacts, "sequences.faa"))
            with open(os.path.join(artifacts, "rule-results.tsv"), "a", encoding="utf-8", newline="") as f:
                writer = csv.writer(f, delimiter="\t")
                writer.writerow(("p4", "seq4", "g1", "c1", "true", "true", "yes"))
                writer.writerow(("p5", "", "g1", "c1", "true", "true", "yes"))
            self.write_sequence_mappings(artifacts, [
                ("seq4", "original2"), ("seq3", "original1"), ("seq1", "original1"), ("", "unused"),
            ])
            write_fasta_from_dict({
                "original2": "MFULLTWO", "original1": "MFULLONE", "unused": "MUNUSED",
            }, os.path.join(artifacts, "input.faa"))
            output = Path(artifacts) / "originals.faa"

            script.main(["--artifacts-dir", artifacts, "--original-protein", "--output", str(output)])

            self.assertEqual(output.read_text(), ">original1\nMFULLONE\n>original2\nMFULLTWO\n")

    def test_original_protein_applies_rule_and_taxonomy_filters(self):
        script = load_script(os.path.join(self.repo, "scripts", "rule-results-to-fasta.py"))
        self.write_taxonomy()
        with tempfile.TemporaryDirectory() as artifacts:
            rule_name = self.write_artifacts(artifacts)
            self.write_sequence_mappings(artifacts, [("seq3", "original3")])
            write_fasta_from_dict({"original3": "MFULLTHREE"}, os.path.join(artifacts, "input.faa"))
            output = os.path.join(artifacts, "originals.faa")

            for options in (("--rule", f"{rule_name}=false"), ("--taxon", "insecta")):
                with self.subTest(options=options):
                    script.main([
                        "--artifacts-dir", artifacts, "--output", output, "--original-protein", *options,
                    ])
                    self.assertEqual(read_fasta_as_dict(output), {"original3": "MFULLTHREE"})

    def test_original_protein_lookup_errors_preserve_output(self):
        script = load_script(os.path.join(self.repo, "scripts", "rule-results-to-fasta.py"))
        with tempfile.TemporaryDirectory() as artifacts:
            self.write_artifacts(artifacts)
            write_fasta_from_dict({"p1": "MFULLONE"}, os.path.join(artifacts, "input.faa"))
            output = Path(artifacts) / "originals.faa"
            for mappings, error in (
                ([], "Cannot find sequence accession in sequences.tsv: seq1"),
                ([("seq1", "")], "Missing protein accession in sequences.tsv for sequence accession: seq1"),
                ([("seq1", "p1"), ("seq1", "p2")],
                 "Conflicting protein accessions in sequences.tsv for sequence accession: seq1"),
                ([("seq1", "p1"), ("seq3", "p3")], "Cannot find protein accession in input.faa: p3"),
            ):
                with self.subTest(mappings=mappings):
                    self.write_sequence_mappings(artifacts, mappings)
                    output.write_text("existing output")
                    with self.assertRaisesRegex(ValueError, error):
                        script.main(["--artifacts-dir", artifacts, "--output", str(output), "--original-protein"])
                    self.assertEqual(output.read_text(), "existing output")

