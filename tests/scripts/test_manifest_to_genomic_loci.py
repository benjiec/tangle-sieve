from contextlib import redirect_stderr
import csv
from io import StringIO
import os
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

from tangle.manifest import ManifestTable
from tangle.sequence import read_fasta_as_dict

from tests.fixtures import DefaultsFixture
from tests.scripts.helpers import load_script


SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "manifest-to-genomic-loci.py"
HEADER = ["sequence accession", "genome accession", "contig accession", "contig start", "contig end"]


class TestManifestToGenomicLoci(unittest.TestCase):
    def setUp(self):
        self.fixture = DefaultsFixture(self)
        self.addCleanup(self.fixture.cleanup)
        self.manifest = self.fixture.root / "subset.tsv"
        self.output = self.fixture.root / "loci.tsv"
        self.cds = self.fixture.root / "cds.fna"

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

    def write_genomes(self):
        self.fixture.write_genomic_fasta("g1", {"ctg1": "AAATGCCGAATT"})
        self.fixture.write_genomic_fasta("g2", {"ctg2": "AGTCGGCATAA"})
        for genome, contig, strand, bounds, parts in (
            ("g1", "ctg1", "+", (2, 11), ((3, 5), (8, 10))),
            ("g2", "ctg2", "-", (1, 10), ((2, 4), (7, 9))),
        ):
            self.fixture.write_gff(genome, "\n".join([
                f"{contig}\tsrc\tgene\t{bounds[0]}\t{bounds[1]}\t.\t{strand}\t.\tID=gene",
                f"{contig}\tsrc\tmRNA\t{bounds[0]}\t{bounds[1]}\t.\t{strand}\t.\tID=tx;Parent=gene",
                *[f"{contig}\tsrc\tCDS\t{start}\t{end}\t.\t{strand}\t0\tParent=tx;protein_id=p"
                  for start, end in parts],
                "",
            ]))

    def write_hmm_protein(self, accession, genome, contig, intervals):
        self.fixture.write_detected_proteins(genome, {accession: "ME"})
        self.fixture.write_detected_rows(genome, [
            dict(detection_type="model", detection_method="hmm", batch="b1",
                 query_accession=contig, query_database=genome, query_type="contig",
                 target_accession=accession, target_database=genome, target_type="protein",
                 target_model="HMM1", query_start=start, query_end=end,
                 target_start=index, target_end=index)
            for index, (start, end) in enumerate(intervals, 1)
        ])

    def test_both_sources_strands_and_shared_accessions_use_supplied_manifest(self):
        self.write_genomes()
        self.write_hmm_protein("hmm1", "g1", "ctg1", [(3, 5), (8, 10)])
        self.write_hmm_protein("hmm2", "g2", "ctg2", [(9, 7), (4, 2)])
        self.write_manifest([
            ("p", "g1", "protein", "ncbi"), ("p", "g2", "protein", "ncbi"),
            ("hmm1", "g1", "protein", "hmm-detected"), ("hmm2", "g2", "protein", "hmm-detected"),
            ("p", "g1", "protein", "ncbi"),
        ])

        result = self.run_script("--cds-fasta", self.cds)

        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, "")
        self.assertEqual(result.stderr.splitlines(), [
            "[genome 1/2] g1 (2 proteins)", "[genome 2/2] g2 (2 proteins)",
        ])
        self.assertEqual(self.read_loci(), [
            HEADER, ["p", "g1", "ctg1", "2", "11"], ["hmm1", "g1", "ctg1", "3", "10"],
            ["p", "g2", "ctg2", "10", "1"], ["hmm2", "g2", "ctg2", "9", "2"],
        ])
        self.assertEqual(list(read_fasta_as_dict(str(self.cds)).items()), [
            ("g1|p", "ATGGAA"), ("g1|hmm1", "ATGGAA"), ("g2|p", "ATGGAC"), ("g2|hmm2", "ATGGAC"),
        ])

    def test_streams_each_resolved_record_before_resolving_the_next(self):
        script = load_script(SCRIPT)
        self.write_manifest([("p1", "g1", "protein", "ncbi"), ("p2", "g1", "protein", "ncbi")])
        tsv, fasta, log = StringIO(), StringIO(), StringIO()

        def resolve(row, include_cds):
            self.assertTrue(include_cds)
            self.assertEqual(log.getvalue(), "[genome 1/1] g1 (2 proteins)\n")
            if row["sequence_accession"] == "p2":
                self.assertEqual(tsv.getvalue(), "p1\tg1\tctg1\t1\t3\n")
                self.assertEqual(fasta.getvalue(), ">g1|p1\nATG\n")
            return ("ctg1", 1, 3), "ATG"

        writer = csv.writer(tsv, delimiter="\t", lineterminator="\n")
        with patch.object(script, "resolve_locus", side_effect=resolve), redirect_stderr(log):
            script.write_loci(script.read_manifest(self.manifest), writer, fasta)

        self.assertEqual(tsv.getvalue(), "p1\tg1\tctg1\t1\t3\np2\tg1\tctg1\t1\t3\n")
        self.assertEqual(fasta.getvalue(), ">g1|p1\nATG\n>g1|p2\nATG\n")

    def test_uses_cds_bounds_when_transcript_is_absent(self):
        self.fixture.write_genomic_fasta("g1", {"ctg1": "AAATGCCGAATT"})
        self.fixture.write_gff("g1", "ctg1\tsrc\tCDS\t3\t10\t.\t+\t0\tprotein_id=p\n")
        self.write_manifest([("p", "g1", "protein", "ncbi")])
        result = self.run_script()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_loci(), [HEADER, ["p", "g1", "ctg1", "3", "10"]])
        self.assertFalse(self.cds.exists())

    def test_unresolved_accession_leaves_both_outputs_intact(self):
        self.write_genomes()
        self.write_manifest([("p", "g1", "protein", "ncbi"), ("missing", "g2", "protein", "ncbi")])
        self.output.write_text("old loci")
        self.cds.write_text("old cds")
        before = set(self.fixture.root.iterdir())
        result = self.run_script("--cds-fasta", self.cds)
        self.assertEqual(result.returncode, 1)
        self.assertEqual(result.stderr.splitlines()[:2], [
            "[genome 1/2] g1 (1 protein)", "[genome 2/2] g2 (1 protein)",
        ])
        self.assertIn(f"{self.manifest}:3: missing from g2: Cannot find CDS rows", result.stderr)
        self.assertEqual(self.output.read_text(), "old loci")
        self.assertEqual(self.cds.read_text(), "old cds")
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
        for output, options in ((alias, ()), (self.output, ("--cds-fasta", self.output))):
            with self.subTest(output=output, options=options):
                result = self.run_script(*options, output=output)
                self.assertEqual(result.returncode, 1)
                self.assertIn("paths must be distinct", result.stderr)
                self.assertEqual(self.manifest.read_bytes(), manifest)
                self.assertFalse(self.output.exists())

    def test_empty_manifest_writes_header_and_empty_fasta(self):
        self.write_manifest([])
        result = self.run_script("--cds-fasta", self.cds)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.read_loci(), [HEADER])
        self.assertEqual(self.cds.read_bytes(), b"")

    def test_overlapping_coding_intervals_fail_fasta_export(self):
        self.fixture.write_genomic_fasta("g1", {"ctg1": "AAATGCCGAATT"})
        self.fixture.write_gff("g1", "ctg1\tsrc\tCDS\t3\t8\t.\t+\t0\tprotein_id=p\n"
                                     "ctg1\tsrc\tCDS\t8\t10\t.\t+\t0\tprotein_id=p\n")
        self.write_manifest([("p", "g1", "protein", "ncbi")])
        result = self.run_script("--cds-fasta", self.cds)
        self.assertEqual(result.returncode, 1)
        self.assertIn("overlapping CDS interval", result.stderr)
        self.assertFalse(self.output.exists())
        self.assertFalse(self.cds.exists())
