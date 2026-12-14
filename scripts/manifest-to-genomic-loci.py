#!/usr/bin/env python3

import argparse
from contextlib import ExitStack, nullcontext
import csv
from itertools import combinations
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from duckdb import Error as DuckDBError

from tangle import open_file_to_read, open_file_to_write

from sieve.protein import CuratedProtein, SEQUENCE_SOURCE_HMM_DETECTED, SEQUENCE_SOURCE_NCBI


LOCUS_HEADER = ("sequence accession", "genome accession", "contig accession", "contig start", "contig end")
MANIFEST_COLUMNS = ("sequence_accession", "sequence_database", "sequence_type", "sequence_source")


def read_manifest(path):
    entries = {}
    with open_file_to_read(str(path)) as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        missing = [column for column in MANIFEST_COLUMNS if column not in fields]
        if missing:
            raise ValueError(f"{path}:1: missing manifest columns: {', '.join(missing)}")
        if len(fields) != len(set(fields)):
            raise ValueError(f"{path}:1: duplicate manifest column names")
        for row in reader:
            location = f"{path}:{reader.line_num}"
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{location}: manifest row does not match its header")
            accession, genome, kind, source = (row[column] for column in MANIFEST_COLUMNS)
            if any(not value or any(char.isspace() for char in value) for value in (accession, genome)):
                raise ValueError(f"{location}: expected a sequence accession and genome accession without whitespace")
            if kind != "protein":
                raise ValueError(f"{location}: {accession} from {genome}: unsupported sequence type {kind!r}")
            if source not in (SEQUENCE_SOURCE_NCBI, SEQUENCE_SOURCE_HMM_DETECTED):
                raise ValueError(f"{location}: {accession} from {genome}: unsupported sequence source {source!r}")
            previous, _ = entries.setdefault((accession, genome), (row, location))
            if previous["sequence_source"] != source:
                raise ValueError(f"{location}: conflicting sequence sources for {accession} from {genome}")
    return entries


def resolve_locus(row, include_cds):
    locus = CuratedProtein.from_manifest_row(row).genomic_locus()
    sequence = locus.sequence()
    if not sequence or len(sequence) != abs(locus.end_1b - locus.start_1b) + 1:
        raise ValueError("locus coordinates extend outside the contig")
    coordinates = (locus.contig_accession, locus.start_1b, locus.end_1b)
    return coordinates, locus.cds_sequence() if include_cds else None


def write_loci(entries, writer, fasta):
    by_genome = {}
    for accession, genome in entries:
        by_genome.setdefault(genome, []).append(accession)

    seen_fasta_ids = set()
    for index, (genome, accessions) in enumerate(by_genome.items(), 1):
        count = len(accessions)
        noun = "protein" if count == 1 else "proteins"
        print(f"[genome {index}/{len(by_genome)}] {genome} ({count} {noun})", file=sys.stderr, flush=True)
        try:
            for accession in accessions:
                row, location = entries[accession, genome]
                try:
                    coordinates, cds = resolve_locus(row, fasta is not None)
                except (OSError, ValueError, DuckDBError) as error:
                    raise ValueError(f"{location}: {accession} from {genome}: {error}") from error
                writer.writerow((accession, genome, *coordinates))
                if fasta is not None:
                    identifier = f"{genome}|{accession}"
                    if identifier in seen_fasta_ids:
                        raise ValueError(f"{location}: duplicate CDS FASTA identifier: {identifier}")
                    seen_fasta_ids.add(identifier)
                    fasta.write(f">{identifier}\n{cds}\n")
        finally:
            CuratedProtein.clear_cache()


def write_outputs(manifest, output, cds_fasta):
    destinations = (manifest, output) if cds_fasta is None else (manifest, output, cds_fasta)
    for first, second in combinations(destinations, 2):
        if first.resolve() == second.resolve() or (first.exists() and second.exists() and first.samefile(second)):
            raise ValueError(f"input and output paths must be distinct: {first} and {second}")
    for destination in destinations[1:]:
        if destination.is_dir():
            raise ValueError(f"output path is a directory: {destination}")

    entries = read_manifest(manifest)
    with ExitStack() as stack:
        tsv_dir = Path(stack.enter_context(TemporaryDirectory(dir=output.parent)))
        staged_tsv = tsv_dir / output.name
        staged_fasta = None
        fasta_output = nullcontext()
        if cds_fasta is not None:
            fasta_dir = Path(stack.enter_context(TemporaryDirectory(dir=cds_fasta.parent)))
            staged_fasta = fasta_dir / cds_fasta.name
            fasta_output = open_file_to_write(str(staged_fasta), "wt")
        with open_file_to_write(str(staged_tsv), "wt") as tsv, fasta_output as fasta:
            writer = csv.writer(tsv, delimiter="\t", lineterminator="\n")
            writer.writerow(LOCUS_HEADER)
            write_loci(entries, writer, fasta)
        staged_tsv.replace(output)
        if staged_fasta is not None:
            staged_fasta.replace(cds_fasta)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Write strand-oriented genomic loci for a protein manifest.")
    parser.add_argument("manifest", type=Path, help="sequence manifest TSV")
    parser.add_argument("output", type=Path, help="genomic locus TSV with 1-based inclusive coordinates")
    parser.add_argument("--cds-fasta", type=Path, help="write coding DNA FASTA with genome|sequence accession IDs")
    args = parser.parse_args(argv)
    try:
        write_outputs(args.manifest, args.output, args.cds_fasta)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
