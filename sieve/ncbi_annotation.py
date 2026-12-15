"""Protein loci and transcript accessions from NCBI assembly files."""

from collections import defaultdict
from contextlib import contextmanager, ExitStack
import csv
from dataclasses import dataclass
import gzip
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory

from Bio import SeqIO

from tangle import open_file_to_read


FEATURE_COLUMNS = (
    "# feature", "genomic_accession", "start", "end", "strand", "product_accession", "related_accession",
)


@dataclass(frozen=True)
class ProteinAnnotation:
    loci: frozenset
    transcripts: frozenset


def feature_coordinates(row):
    contig = row["genomic_accession"]
    strand = row["strand"]
    try:
        start = int(row["start"])
        end = int(row["end"])
    except ValueError:
        return None
    if not contig or not 1 <= start <= end or strand not in ("+", "-"):
        return None
    return (contig, end, start) if strand == "-" else (contig, start, end)


def read_protein_annotations(path, accessions):
    coding_rows = defaultdict(set)
    rna_by_protein = defaultdict(set)
    rna_by_transcript = defaultdict(set)
    with open_file_to_read(str(path)) as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        missing = [column for column in FEATURE_COLUMNS if column not in fields]
        if missing:
            raise ValueError(f"{path}: missing NCBI feature table columns: {', '.join(missing)}")
        if len(fields) != len(set(fields)):
            raise ValueError(f"{path}: duplicate NCBI feature table column names")
        for row in reader:
            if None in row or any(row[column] is None for column in FEATURE_COLUMNS):
                raise ValueError(f"{path}:{reader.line_num}: invalid NCBI feature row")
            feature, product, related = row["# feature"], row["product_accession"], row["related_accession"]
            if feature == "CDS" and product in accessions:
                coding_rows[product].add((feature_coordinates(row), related))
            elif feature == "mRNA":
                coordinates = feature_coordinates(row)
                if related in accessions:
                    rna_by_protein[related].add((coordinates, product))
                if product:
                    rna_by_transcript[product].add((coordinates, related))

    annotations = {}
    for accession in accessions:
        coding = coding_rows[accession]
        rna_rows = rna_by_protein[accession]
        transcripts = {transcript for _, transcript in coding | rna_rows if transcript}
        rna_loci = {coordinates for coordinates, _ in rna_rows if coordinates is not None}
        for transcript in transcripts:
            rna_loci.update(
                coordinates for coordinates, protein in rna_by_transcript[transcript]
                if coordinates is not None and protein in ("", accession)
            )
        cds_loci = {coordinates for coordinates, _ in coding if coordinates is not None}
        annotations[accession] = ProteinAnnotation(frozenset(rna_loci or cds_loci), frozenset(transcripts))
    return annotations


@contextmanager
def open_rna_index(genome_dir):
    """Index RNA record offsets and retrieve sequences on demand for one assembly."""
    fasta = genome_dir / "rna.fna"
    with ExitStack() as stack:
        if not fasta.is_file():
            compressed = fasta.with_suffix(".fna.gz")
            if not compressed.is_file():
                yield None
                return
            directory = Path(stack.enter_context(TemporaryDirectory()))
            fasta = directory / "rna.fna"
            with gzip.open(compressed, "rb") as source, fasta.open("wb") as destination:
                copyfileobj(source, destination)
        records = SeqIO.index(str(fasta), "fasta")
        stack.callback(records.close)
        yield records
