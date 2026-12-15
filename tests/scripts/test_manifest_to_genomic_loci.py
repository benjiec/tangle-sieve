from contextlib import redirect_stderr
import csv
import gzip
from io import StringIO
import os
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

from tangle.manifest import ManifestTable

from tests.fixtures import DefaultsFixture
from tests.scripts.helpers import load_script


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "manifest-to-genomic-loci.py"
HEADER = ["sequence accession", "genome accession", "contig accession", "contig start", "contig end"]
FEATURE_HEADER = ["# feature", "genomic_accession", "start", "end", "strand", "product_accession", "related_accession"]


class TestManifestToGenomicLoci(unittest.TestCase):
    def setUp(self):
        self.fixture = DefaultsFixture(self)
        self.addCleanup(self.fixture.cleanup)
        self.manifest = self.fixture.root / "subset.tsv"
        self.output = self.fixture.root / "loci.tsv"
        self.rna = self.fixture.root / "transcripts.fna"

    def write_manifest(self, rows):
        ManifestTable.write_tsv(str(self.manifest), [
            dict(sequence_accession=accession, sequence_database=genome,
                 sequence_type=kind, sequence_source=source)
            for accession, genome, kind, source in rows
        ])

    def run_script(self, *options, output=None):
        return subprocess.run(
            [sys.executable, SCRIPT, self.manifest, output or self.output, *options],
            capture_output=True, text=True,
        )

    def read_loci(self):
        with self.output.open(newline="") as stream:
            return list(csv.reader(stream, delimiter="\t"))

    def write_features(self, genome, rows, *, header=FEATURE_HEADER):
        with gzip.open(self.fixture.genome_dir(genome) / "feature_table.txt.gz", "wt", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)

    def write_rna(self, genome, content, *, compressed=False):
        directory = self.fixture.genome_dir(genome)
        if compressed:
            with gzip.open(directory / "rna.fna.gz", "wt") as stream:
                stream.write(content)
        else:
            (directory / "rna.fna").write_text(content)

    def write_hmm_fragments(self, accession, genome, contig, intervals):
        self.fixture.write_detected_rows(genome, [
            dict(detection_type="model", detection_method="hmm", batch="b1",
                 query_accession=contig, query_database=genome, query_type="contig",
                 target_accession=accession, target_database=genome, target_type="protein",
                 target_model="HMM1", query_start=start, query_end=end,
                 target_start=index, target_end=index)
            for index, (start, end) in enumerate(intervals, 1)
        ])

    def test_both_sources_and_strands_export_without_gff_or_genomic_fasta(self):
        self.write_features("g1", [
            ("mRNA", "ctg1", 2, 11, "+", "tx1.1", "p"),
            ("CDS", "ctg1", 3, 10, "+", "p", ""),
        ])
        self.write_features("g2", [
            ("mRNA", "ctg2", 1, 10, "-", "tx2.1", ""),
            ("CDS", "ctg2", 2, 9, "-", "p", "tx2.1"),
        ])
        self.write_rna("g1", ">other\nGT\n>tx1.1 transcript description\nAAATG\nGAATT\n")
        self.write_rna("g2", ">tx2.1\nGGATGGACCC\n", compressed=True)
        self.write_hmm_fragments("hmm1", "g1", "ctg1", [(3, 5), (8, 10)])
        self.write_hmm_fragments("hmm2", "g2", "ctg2", [(9, 7), (4, 2)])
        self.write_manifest([
            ("p", "g1", "protein", "ncbi"), ("p", "g2", "protein", "ncbi"),
            ("hmm1", "g1", "protein", "hmm-detected"), ("hmm2", "g2", "protein", "hmm-detected"),
            ("p", "g1", "protein", "ncbi"),
        ])

        result = self.run_script("--rna-fasta", self.rna)

        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, "")
        self.assertEqual([line for line in result.stderr.splitlines() if line.startswith("[genome ")], [
            "[genome 1/2] g1 (2 proteins)", "[genome 2/2] g2 (2 proteins)",
        ])
        self.assertEqual(self.read_loci(), [
            HEADER, ["p", "g1", "ctg1", "2", "11"], ["hmm1", "g1", "ctg1", "3", "10"],
            ["p", "g2", "ctg2", "10", "1"], ["hmm2", "g2", "ctg2", "9", "2"],
        ])
        self.assertEqual(self.rna.read_text(), ">g1|p transcript=tx1.1\nAAATGGAATT\n>g2|p transcript=tx2.1\nGGATGGACCC\n")

    def test_writes_each_record_before_resolving_the_next(self):
        script = load_script(SCRIPT)
        self.write_manifest([("p1", "g1", "protein", "ncbi"), ("p2", "g1", "protein", "ncbi")])
        self.write_features("g1", [
            ("mRNA", "ctg1", 1, 3, "+", "tx1", "p1"), ("mRNA", "ctg1", 1, 3, "+", "tx2", "p2"),
        ])
        self.write_rna("g1", ">tx1\nATG\n>tx2\nACT\n")
        tsv, fasta, log = StringIO(), StringIO(), StringIO()
        original_resolve = script.resolve_locus

        def resolve(row, annotation):
            self.assertEqual(log.getvalue(), "[genome 1/1] g1 (2 proteins)\n")
            if row["sequence_accession"] == "p2":
                self.assertEqual(tsv.getvalue(), "p1\tg1\tctg1\t1\t3\n")
                self.assertEqual(fasta.getvalue(), ">g1|p1 transcript=tx1\nATG\n")
            return original_resolve(row, annotation)

        writer = csv.writer(tsv, delimiter="\t", lineterminator="\n")
        with patch.object(script, "resolve_locus", side_effect=resolve), redirect_stderr(log):
            script.write_loci(script.read_manifest(self.manifest), writer, fasta)

        self.assertEqual(tsv.getvalue(), "p1\tg1\tctg1\t1\t3\np2\tg1\tctg1\t1\t3\n")
        self.assertEqual(fasta.getvalue(), ">g1|p1 transcript=tx1\nATG\n>g1|p2 transcript=tx2\nACT\n")

    def test_uses_cds_bounds_when_transcript_is_absent(self):
        self.write_features("g1", [("CDS", "ctg1", 3, 10, "+", "p", "")])
        self.write_manifest([("p", "g1", "protein", "ncbi")])
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_loci(), [HEADER, ["p", "g1", "ctg1", "3", "10"]])
        self.assertFalse(self.rna.exists())

    def test_missing_and_ambiguous_annotations_keep_tsv_rows(self):
        self.write_manifest([
            ("absent", "g1", "protein", "ncbi"), ("multiple", "g1", "protein", "ncbi"),
            ("wrong_version", "g1", "protein", "ncbi"), ("no_file", "g2", "protein", "ncbi"),
            ("no_table", "g3", "protein", "ncbi"), ("no_hits", "g3", "protein", "hmm-detected"),
        ])
        self.write_features("g1", [
            ("mRNA", "ctg1", 2, 9, "+", "tx1", "multiple"),
            ("mRNA", "ctg1", 3, 9, "+", "tx2", "multiple"),
            ("mRNA", "ctg1", 6, 11, "+", "tx3.1", "wrong_version"),
        ])
        self.write_rna("g1", ">tx1\nAAC\n>tx2\nAC\n>tx3.2\nATC\n")
        self.write_features("g2", [("mRNA", "ctg2", 3, 8, "-", "tx4", "no_file")])
        result = self.run_script("--rna-fasta", self.rna)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_loci(), [
            HEADER, ["absent", "g1", "", "", ""], ["multiple", "g1", "", "", ""],
            ["wrong_version", "g1", "ctg1", "6", "11"], ["no_file", "g2", "ctg2", "8", "3"],
            ["no_table", "g3", "", "", ""], ["no_hits", "g3", "", "", ""],
        ])
        self.assertEqual(self.rna.read_text(), "")
        for message in (
            "absent from g1: no locus found", "multiple from g1: ambiguous locus",
            "multiple from g1: ambiguous RNA matches: tx1, tx2", "wrong_version from g1: no matching record",
            "no_file from g2: no RNA FASTA available", "no_table from g3: no locus found",
            "no_hits from g3: Cannot find detected fragments",
        ):
            self.assertIn(message, result.stderr)

    def test_malformed_feature_table_preserves_existing_outputs_and_cleans_up(self):
        self.write_manifest([("p", "g1", "protein", "ncbi"), ("p", "g2", "protein", "ncbi")])
        self.write_features("g1", [("mRNA", "ctg1", 1, 3, "+", "tx1", "p")])
        self.write_rna("g1", ">tx1\nATG\n")
        self.write_features("g2", [], header=["# feature"])
        self.output.write_text("old loci")
        self.rna.write_text("old rna")
        before = set(self.fixture.root.iterdir())
        result = self.run_script("--rna-fasta", self.rna)
        self.assertEqual(result.returncode, 1)
        self.assertIn("missing NCBI feature table columns", result.stderr)
        self.assertEqual(self.output.read_text(), "old loci")
        self.assertEqual(self.rna.read_text(), "old rna")
        self.assertEqual(set(self.fixture.root.iterdir()), before)

    def test_invalid_manifest_rows_leave_output_unwritten(self):
        for rows, error in (
            ([("tx", "g1", "transcript", "ncbi")], "unsupported sequence type"),
            ([("p", "g1", "protein", "unknown")], "unsupported sequence source"),
            ([("p", "g1", "protein", "ncbi"), ("p", "g1", "protein", "hmm-detected")],
             "conflicting sequence sources"),
        ):
            with self.subTest(error=error):
                self.write_manifest(rows)
                result = self.run_script()
                self.assertEqual(result.returncode, 1)
                self.assertIn(error, result.stderr)
                self.assertFalse(self.output.exists())

    def test_output_cannot_alias_input_or_other_output(self):
        self.write_manifest([])
        manifest = self.manifest.read_bytes()
        alias = self.output.with_suffix(".link")
        os.link(self.manifest, alias)
        for output, options in ((alias, ()), (self.output, ("--rna-fasta", self.output))):
            with self.subTest(output=output, options=options):
                result = self.run_script(*options, output=output)
                self.assertEqual(result.returncode, 1)
                self.assertIn("paths must be distinct", result.stderr)
                self.assertEqual(self.manifest.read_bytes(), manifest)
                self.assertFalse(self.output.exists())

    def test_empty_manifest_writes_header_and_empty_fasta(self):
        self.write_manifest([])
        result = self.run_script("--rna-fasta", self.rna)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_loci(), [HEADER])
        self.assertEqual(self.rna.read_bytes(), b"")

    def test_cds_fasta_option_is_removed(self):
        self.write_manifest([])
        result = self.run_script("--cds-fasta", self.rna)
        self.assertEqual(result.returncode, 2)
        self.assertIn("unrecognized arguments: --cds-fasta", result.stderr)
        self.assertFalse(self.output.exists())
