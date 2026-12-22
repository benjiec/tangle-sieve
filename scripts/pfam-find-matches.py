#!/usr/bin/env python3

import argparse
from collections import Counter, defaultdict
from itertools import groupby
import os
from operator import itemgetter
import re
import sys

import duckdb

from tangle import open_file_to_write
from tangle.defaults import Defaults
from tangle.manifest import ManifestTable
from tangle.models import CSVSource

from sieve.protein import CuratedProtein
from sieve.taxonomy import read_taxonomy_rows, taxonomy_matches


def _sql_string(value):
    return "'" + str(value).replace("'", "''") + "'"


def parse_targets(accessions, exact_match=False):
    """Parse whole-accession repetition bounds; plain accessions mean one or more."""
    terms = []
    for expression in accessions:
        match = re.fullmatch(r"([^*+?{}\s]+)([?*+]|\{[0-9]+(?:,[0-9]+)?\})?", expression)
        if match is None:
            raise ValueError(f"Invalid Pfam expression: {expression}")
        accession, quantifier = match.groups()
        if not exact_match:
            accession = accession.split(".", 1)[0]
        minimum, maximum = 1, None
        if quantifier == "?":
            minimum, maximum = 0, 1
        elif quantifier == "*":
            minimum = 0
        elif quantifier and quantifier.startswith("{"):
            bounds = [int(n) for n in quantifier[1:-1].split(",")]
            minimum, maximum = bounds[0], bounds[-1]
            if minimum > maximum:
                raise ValueError(f"Invalid repetition bounds: {expression}")
        terms.append((accession, minimum, maximum))
    return terms


def architecture_matches(hits, terms, ordered=False, allow_overlap=False):
    """Consume all distinct requested-domain hits, ignoring unrequested domains."""
    hits = sorted(set(hits), key=lambda hit: (hit[1], hit[2], hit[0]))
    if not allow_overlap and any(a[2] >= b[1] for a, b in zip(hits, hits[1:])):
        return False
    if not ordered:
        counts = Counter(hit[0] for hit in hits)
        bounds = {}
        for accession, minimum, maximum in dict.fromkeys(terms):
            lo, hi = bounds.get(accession, (0, 0))
            bounds[accession] = (lo + minimum, None if hi is None or maximum is None else hi + maximum)
        return all(counts[a] >= lo and (hi is None or counts[a] <= hi)
                   for a, (lo, hi) in bounds.items())
    # Different domains at the same start have no resolvable sequence order.
    if any(a[1] == b[1] and a[0] != b[0] for a, b in zip(hits, hits[1:])):
        return False
    positions = {0}
    for accession, minimum, maximum in terms:
        following = set()
        for start in positions:
            end = start
            while end < len(hits) and hits[end][0] == accession:
                end += 1
            limit = end if maximum is None else min(end, start + maximum)
            following.update(range(start + minimum, limit + 1))
        positions = following
    return len(hits) in positions


def find_matches(pfam_accession, max_evalue=None, taxon=None, include_coordinates=False,
                 exact_match=False, sequence_source=None, ordered=False, allow_overlap=False):
    accessions = [pfam_accession] if isinstance(pfam_accession, str) else list(pfam_accession)
    if not accessions:
        raise ValueError("At least one Pfam accession is required")
    if include_coordinates and len(accessions) > 1:
        raise ValueError("Coordinates require a single Pfam accession")
    terms = parse_targets(accessions, exact_match)
    targets = sorted({term[0] for term in terms})
    target_column = "target_accession" if exact_match else "split_part(target_accession, '.', 1)"
    params = [str(Defaults.area_protein_pfam_tsv())]
    filters = ["TRUE"]
    if max_evalue is not None:
        filters.append("evalue <= ?")
        params.append(float(max_evalue))

    if taxon is not None:
        genomes = [
            genome for genome, row in read_taxonomy_rows().items()
            if taxonomy_matches(row, taxon)
        ]
        filters.append("query_database IN (SELECT unnest(?::VARCHAR[]))")
        params.append(genomes)

    eligible_rows = f"""
        FROM read_csv_auto(?, union_by_name=TRUE, normalize_names=TRUE)
        WHERE {' AND '.join(filters)}
    """
    rows = duckdb.execute(f"""
        SELECT query_accession, query_database, {target_column} AS accession,
               query_start, query_end
          {eligible_rows}
           AND {target_column} IN (SELECT unnest(?::VARCHAR[]))
    """, [*params, targets]).fetchall()
    by_query = defaultdict(set)
    for query, genome, accession, left, right in rows:
        by_query[(query, genome)].add((accession, min(left, right), max(left, right)))

    # All-optional queries can match proteins with only unrelated eligible hits.
    if not include_coordinates and all(minimum == 0 for _, minimum, _ in terms):
        for key in duckdb.execute(f"""
            SELECT DISTINCT query_accession, query_database
              {eligible_rows}
        """, params).fetchall():
            by_query.setdefault(key, ())

    matches = []
    for key, hits in sorted(by_query.items(), key=lambda item: (item[0][1], item[0][0])):
        if architecture_matches(hits, terms, ordered, allow_overlap):
            if include_coordinates:
                matches.extend((*key, start, end) for _, start, end in sorted(hits, key=lambda hit: (hit[1], hit[2])))
            else:
                matches.append(key)
    if sequence_source is not None:
        manifest_rows = CSVSource(
            ManifestTable,
            Defaults.area_sequence_manifest_tsv(),
            load_filters=[
                "sequence_type = 'protein'",
                f"sequence_source = {_sql_string(sequence_source)}",
            ],
        ).values()
        eligible = {
            (row["sequence_accession"], row["sequence_database"])
            for row in manifest_rows
        }
        matches = [match for match in matches if match[:2] in eligible]
    return matches


def _export_manifest_rows(matches):
    keys = {(match[0], match[1]) for match in matches}
    if not keys:
        return {}
    path = Defaults.area_sequence_manifest_tsv()
    if path is None or not os.path.exists(path):
        return {}

    accessions, genomes = zip(*keys)
    rows = duckdb.execute("""
        SELECT matched.accession, matched.genome, manifest.sequence_source
          FROM read_csv_auto(?, union_by_name=TRUE, normalize_names=TRUE) AS manifest
          JOIN (SELECT unnest(?) AS accession, unnest(?) AS genome) AS matched
            ON manifest.sequence_accession = matched.accession
           AND manifest.sequence_database = matched.genome
         WHERE manifest.sequence_type = 'protein'
    """, [str(path), list(accessions), list(genomes)]).fetchall()
    by_protein = defaultdict(list)
    for accession, genome, source in rows:
        by_protein[(accession, genome)].append({
            "sequence_accession": accession,
            "sequence_database": genome,
            "sequence_source": source,
        })
    return by_protein


def write_matches_fasta(matches, output, target_accession=None, match_only=False):
    matches = list(matches)
    genome_key = itemgetter(1)
    genome_count = sum(1 for _ in groupby(matches, genome_key))
    with open_file_to_write(output, "wt") as f:
        manifest_by_protein = _export_manifest_rows(matches)
        for index, (genome, genome_matches) in enumerate(groupby(matches, genome_key), start=1):
            genome_matches = list(genome_matches)
            count = len({match[0] for match in genome_matches})
            noun = "protein" if count == 1 else "proteins"
            print(f"[genome {index}/{genome_count}] {genome} ({count} {noun})", file=sys.stderr, flush=True)
            try:
                for match in genome_matches:
                    protein_accession = match[0]
                    rows = manifest_by_protein.get((protein_accession, genome), [])
                    if not rows:
                        print(
                            f"Ignoring {protein_accession}\t{genome}: Cannot find protein "
                            f"{protein_accession} from {genome} in manifest",
                            file=sys.stderr,
                        )
                        continue
                    if len(rows) > 1:
                        raise ValueError(f"Multiple manifest rows found for protein {protein_accession} from {genome}")
                    sequence = CuratedProtein.from_manifest_row(rows[0]).sequence()
                    output_accession = protein_accession
                    if match_only:
                        query_start, query_end = match[2:]
                        left = min(query_start, query_end)
                        right = max(query_start, query_end)
                        sequence = sequence[left - 1:right]
                        output_accession = (
                            f"{protein_accession}_{target_accession}_{query_start}_{query_end}"
                        )
                    f.write(f">{output_accession}\n{sequence}\n")
            finally:
                CuratedProtein.clear_cache()


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("pfam_accession", nargs="+", help="Pfam accessions that must all match")
    parser.add_argument("--ordered", action="store_true", help="Require the requested domain architecture in argument order")
    parser.add_argument("--allow-overlap", action="store_true", help="Allow overlapping requested-domain hits")
    parser.add_argument("--exact-match", action="store_true", help="Match accession versions exactly")
    parser.add_argument("--max-evalue", type=float)
    parser.add_argument("--taxon")
    parser.add_argument("--sequence-source", help="Require an exact sequence_source match in the protein manifest")
    parser.add_argument("--match-only", action="store_true")
    parser.add_argument("-o", "--output")
    args = parser.parse_args(argv)

    if args.match_only and len(args.pfam_accession) > 1:
        parser.error("--match-only requires a single Pfam accession")
    if args.match_only and args.output is None:
        parser.error("--match-only requires --output")

    try:
        parse_targets(args.pfam_accession, args.exact_match)
    except ValueError as error:
        parser.error(str(error))

    find_kwargs = {
        "taxon": args.taxon,
        "exact_match": args.exact_match,
        "sequence_source": args.sequence_source,
        "ordered": args.ordered,
        "allow_overlap": args.allow_overlap,
    }
    if args.match_only:
        find_kwargs["include_coordinates"] = True
    matches = find_matches(args.pfam_accession, args.max_evalue, **find_kwargs)
    if args.output is not None:
        write_matches_fasta(
            matches,
            args.output,
            target_accession=args.pfam_accession[0],
            match_only=args.match_only,
        )
        return 0
    for protein_accession, genome_accession in matches:
        print(f"{protein_accession}\t{genome_accession}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
