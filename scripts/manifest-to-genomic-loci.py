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
from tangle.defaults import Defaults

from sieve.ncbi_annotation import ProteinAnnotation, open_rna_index, read_protein_annotations
from sieve.protein import CuratedProtein, SEQUENCE_SOURCE_HMM_DETECTED, SEQUENCE_SOURCE_NCBI


LOCUS_HEADER = ("sequence accession", "genome accession", "contig accession", "contig start", "contig end")
MANIFEST_COLUMNS = ("sequence_accession", "sequence_database", "sequence_type", "sequence_source")
UNRESOLVED = ProteinAnnotation(frozenset(), frozenset())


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


def resolve_locus(row, annotation):
    if row["sequence_source"] == SEQUENCE_SOURCE_HMM_DETECTED:
        return CuratedProtein.from_manifest_row(row).hmm_detected_locus_coordinates()
    if not annotation.loci:
        raise ValueError("no locus found in feature table")
    if len(annotation.loci) != 1:
        raise ValueError("ambiguous locus in feature table")
    return next(iter(annotation.loci))


def write_transcript(fasta, rna, annotation, identifier, context, seen):
    if not annotation.transcripts:
        print(f"{context}: no annotated RNA accession", file=sys.stderr)
        return
    if rna is None:
        print(f"{context}: no RNA FASTA available", file=sys.stderr)
        return
    matches = {transcript for transcript in annotation.transcripts if transcript in rna}
    if not matches:
        print(f"{context}: no matching record in RNA FASTA", file=sys.stderr)
        return
    if len(matches) != 1:
        print(f"{context}: ambiguous RNA matches: {', '.join(sorted(matches))}", file=sys.stderr)
        return
    transcript = matches.pop()
    sequence = rna[transcript].seq
    if not sequence:
        print(f"{context}: empty RNA sequence for {transcript}", file=sys.stderr)
        return
    if identifier in seen:
        raise ValueError(f"{context}: duplicate RNA FASTA identifier: {identifier}")
    seen.add(identifier)
    fasta.write(f">{identifier} transcript={transcript}\n{sequence}\n")


def write_loci(entries, writer, fasta):
    by_genome = {}
    for accession, genome in entries:
        by_genome.setdefault(genome, []).append(accession)

    seen_fasta_ids = set()
    for index, (genome, accessions) in enumerate(by_genome.items(), 1):
        count = len(accessions)
        noun = "protein" if count == 1 else "proteins"
        print(f"[genome {index}/{len(by_genome)}] {genome} ({count} {noun})", file=sys.stderr, flush=True)
        ncbi = {
            accession for accession in accessions
            if entries[accession, genome][0]["sequence_source"] == SEQUENCE_SOURCE_NCBI
        }
        annotations = {}
        rna_index = nullcontext()
        if ncbi:
            genome_dir = Defaults.ncbi_genome_dir(genome)
            feature_table = genome_dir / "feature_table.txt.gz"
            if feature_table.is_file():
                annotations = read_protein_annotations(feature_table, ncbi)
            else:
                print(f"{genome}: missing NCBI feature table: {feature_table}", file=sys.stderr)
            if fasta is not None and any(annotation.transcripts for annotation in annotations.values()):
                rna_index = open_rna_index(genome_dir)
        try:
            with rna_index as rna:
                for accession in accessions:
                    row, location = entries[accession, genome]
                    context = f"{location}: {accession} from {genome}"
                    annotation = annotations.get(accession, UNRESOLVED)
                    try:
                        coordinates = resolve_locus(row, annotation)
                    except ValueError as error:
                        print(f"{context}: {error}", file=sys.stderr)
                        coordinates = ("", "", "")
                    except (OSError, DuckDBError) as error:
                        raise ValueError(f"{context}: {error}") from error
                    writer.writerow((accession, genome, *coordinates))
                    if fasta is not None:
                        write_transcript(fasta, rna, annotation, f"{genome}|{accession}", context, seen_fasta_ids)
        finally:
            CuratedProtein.clear_cache()


def write_outputs(manifest, output, rna_fasta):
    destinations = (manifest, output) if rna_fasta is None else (manifest, output, rna_fasta)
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
        if rna_fasta is not None:
            fasta_dir = Path(stack.enter_context(TemporaryDirectory(dir=rna_fasta.parent)))
            staged_fasta = fasta_dir / rna_fasta.name
            fasta_output = open_file_to_write(str(staged_fasta), "wt")
        with open_file_to_write(str(staged_tsv), "wt") as tsv, fasta_output as fasta:
            writer = csv.writer(tsv, delimiter="\t", lineterminator="\n")
            writer.writerow(LOCUS_HEADER)
            write_loci(entries, writer, fasta)
        staged_tsv.replace(output)
        if staged_fasta is not None:
            staged_fasta.replace(rna_fasta)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Write strand-oriented genomic loci for a protein manifest.")
    parser.add_argument("manifest", type=Path, help="sequence manifest TSV")
    parser.add_argument("output", type=Path, help="genomic locus TSV with 1-based inclusive coordinates")
    parser.add_argument("--rna-fasta", type=Path, help="write annotated RNA FASTA with genome|protein accession IDs")
    args = parser.parse_args(argv)
    try:
        write_outputs(args.manifest, args.output, args.rna_fasta)
    except (OSError, ValueError, EOFError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
