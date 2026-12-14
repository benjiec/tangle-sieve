#!/usr/bin/env python3
"""Write accession_id/protein_name TSV from a file of protein accessions.

Input contains one accession per line; blank lines are ignored. Names are FASTA
header descriptions with a trailing [organism] removed. Genome paths use the
current TANGLE_WORLD/TANGLE_AREA manifest. Use --ignore-missing to omit
accessions without a name.
"""

import argparse
import csv
import gzip
import re
import sys

from tangle import open_file_to_read
from tangle.defaults import Defaults
from tangle.manifest import ManifestTable
from sieve.protein import CuratedProtein, _existing_path, _rows_from_table, _sql_string


def read_names(genome, accessions, *, ignore_missing=False):
    path = Defaults.ncbi_genome_proteins(genome)
    if path is None:
        if ignore_missing:
            return {}
        raise FileNotFoundError(f"Cannot find protein.faa for genome {genome}")
    path = str(path)
    names = {}
    opener = gzip.open if path.endswith(".gz") else open
    try:
        source = opener(_existing_path(path), "rt", encoding="utf-8")
    except FileNotFoundError:
        if ignore_missing:
            return {}
        raise
    with source:
        for line in source:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split(maxsplit=1)
            if not parts or parts[0] not in accessions:
                continue
            accession = parts[0]
            name = parts[1] if len(parts) == 2 else ""
            name = re.sub(r"\s*\[[^\[\]]*\]\s*$", "", name).strip()
            if not name:
                if ignore_missing:
                    continue
                raise ValueError(f"Empty protein name for {accession} in {path}")
            if accession in names and names[accession] != name:
                raise ValueError(f"Conflicting protein names for {accession} in {path}")
            names[accession] = name
    missing = accessions - names.keys()
    if missing and not ignore_missing:
        raise ValueError(f"Cannot find proteins in {path}: {', '.join(sorted(missing))}")
    return names


def protein_names(accessions, allow_multiple, *, ignore_missing=False):
    if not accessions:
        return {}
    path = _existing_path(Defaults.area_sequence_manifest_tsv())
    genomes = {}
    for accession in dict.fromkeys(accessions):
        rows = _rows_from_table(ManifestTable, path, column_filters=[
            f"sequence_accession = {_sql_string(accession)}",
            "sequence_type = 'protein'",
        ])
        if not rows and not ignore_missing:
            raise ValueError(f"Cannot find protein {accession} in manifest")
        for row in rows:
            genome = row["sequence_database"]
            if not isinstance(genome, str) or not genome.strip():
                if ignore_missing:
                    continue
                raise ValueError(f"Missing genome for {accession} in manifest")
            genomes.setdefault(genome, set()).add(accession)
    names = {}
    for genome in sorted(genomes):
        genome_names = read_names(genome, genomes[genome], ignore_missing=ignore_missing)
        for accession, name in genome_names.items():
            if accession in names and names[accession] != name:
                if not allow_multiple:
                    raise ValueError(f"Conflicting protein names for {accession} across genomes")
            names[accession] = name
    return names


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("accessions_file", help="text file with one accession per line, or '-' for stdin")
    parser.add_argument("--allow-multiple", help="allow multiple names across genomes and use arbitrary one", default=False, action='store_true')
    parser.add_argument("--ignore-missing", action="store_true", help="omit accessions without a protein name")
    args = parser.parse_args(argv)
    try:
        with open_file_to_read(args.accessions_file) as source:
            accessions = [line.strip() for line in source if line.strip()]
        names = protein_names(accessions, args.allow_multiple, ignore_missing=args.ignore_missing)
    except (OSError, ValueError) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 1
    finally:
        CuratedProtein.clear_cache()
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("accession_id", "protein_name"))
    writer.writerows((accession, names[accession]) for accession in accessions if accession in names)
    return 0


if __name__ == "__main__":
    sys.exit(main())
