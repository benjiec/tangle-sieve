#!/usr/bin/env python3
"""Find manifest chains that superimpose on each reference protein chain."""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path
import sys

import numpy as np
from Bio.PDB.PDBExceptions import PDBConstructionException

from sieve.alphafold_cache import write_cache
from sieve.alphafold_manifest import author_chain_ids, read_manifest_groups
from sieve.alphafold_patch_metrics import ERRORS
from sieve.alphafold_reference_alignment import (
    HIT_COLUMNS, SOURCE_COLUMNS, align_chain, query_chain, reference_chain,
)
from sieve.alphafold_structure import load_structure, read_reference_chains


def reference_chains(path):
    return {chain: reference_chain(residues) for chain, residues in read_reference_chains(path).items()}


def manifest_chains(groups):
    for locator, rows in groups.items():
        try:
            structure = load_structure(locator, number=0)
            labels = {author: label for label, author in
                      author_chain_ids(structure.content, structure.sequences).items()}
            for row in rows:
                author = row['input chain']
                if not row.get('source_path', '').strip():
                    raise ValueError(f'manifest chain {author!r} has no source_path')
                if author not in labels:
                    raise ValueError(f'manifest chain {author!r} is absent from model 0')
                label = labels[author]
                yield row, query_chain(structure.sequences[label], structure.atoms[label])
        except ERRORS as error:
            raise ValueError(f'{locator}: {error}') from error


def ranked_hits(queries, references, min_coverage, max_rmsd, stderr):
    hits = defaultdict(list)
    query_count = 0
    for row, query in queries:
        query_count += 1
        for reference_id, reference in references.items():
            try:
                alignment = align_chain(query, reference, min_coverage, max_rmsd)
            except (ValueError, np.linalg.LinAlgError) as error:
                raise ValueError(f"{row['fold_locator']} chain {row['input chain']!r} versus "
                                 f'reference chain {reference_id!r}: {error}') from error
            if alignment is not None:
                source = {column: row[column] for column in SOURCE_COLUMNS}
                hits[reference_id].append(dict(reference_chain=reference_id, **source,
                                               rmsd_A=alignment.rmsd, aligned_ca=len(alignment.residue_map)))
    for reference_id in references:
        matches = hits[reference_id]
        print(f'Reference chain {reference_id}: {len(matches)}/{query_count} hits', file=stderr)
        yield from sorted(matches, key=lambda row: (row['rmsd_A'], -row['aligned_ca'],
                                                    row['fold_locator'], row['input chain']))


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=('Sequence correspondence uses BLOSUM62 with free terminal gaps, followed by rigid '
                'C-alpha fitting. Coverage uses residues with C-alpha coordinates. Pairing '
                'recomputes the alignment from the original structures.'),
    )
    parser.add_argument('--manifest', required=True, help='filtered AlphaFold manifest TSV, model 0')
    parser.add_argument('--reference', required=True, help='reference PDB or mmCIF (optionally .gz), first model')
    parser.add_argument('--output', required=True, help='compact TSV of hits ranked for each reference chain')
    parser.add_argument('--min-coverage', type=float, default=0.70,
                        help='minimum aligned C-alpha fraction on each chain (default: 0.70)')
    parser.add_argument('--max-rmsd', type=float, default=3.0,
                        help='maximum superposed C-alpha RMSD in Å (default: 3.0)')
    args = parser.parse_args(argv)
    if not 0 < args.min_coverage <= 1:
        parser.error('--min-coverage must be in (0, 1]')
    if not math.isfinite(args.max_rmsd) or args.max_rmsd <= 0:
        parser.error('--max-rmsd must be finite and positive')
    target = Path(args.output).resolve()
    if target.suffix.lower() != '.tsv' or target in {Path(p).resolve() for p in (args.manifest, args.reference)}:
        parser.error('--output must be a separate .tsv file')
    try:
        groups = read_manifest_groups(args.manifest)
        if not groups:
            raise ValueError('manifest has no chains to align')
        references = reference_chains(Path(args.reference))
        hits = ranked_hits(manifest_chains(groups), references, args.min_coverage, args.max_rmsd, sys.stderr)
        write_cache(target, HIT_COLUMNS, hits)
    except (*ERRORS, csv.Error, EOFError, PDBConstructionException, np.linalg.LinAlgError) as error:
        parser.error(str(error))
    return 0


if __name__ == '__main__':
    sys.exit(main())
