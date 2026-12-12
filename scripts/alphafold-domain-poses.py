#!/usr/bin/env python3
"""Retain distinct model-0 domain conformations as single-chain manifest rows."""
import argparse
from collections import defaultdict
import csv
from dataclasses import dataclass
import math
from pathlib import Path
import sys

import numpy as np

from sieve.alphafold_cache import write_cache
from sieve.alphafold_death_rules import read_domains
from sieve.alphafold_manifest import author_chain_ids, read_manifest_groups
from sieve.alphafold_patch_metrics import ERRORS
from sieve.alphafold_structure import load_structure


MIN_COVERAGE = 0.90


@dataclass(frozen=True)
class Observation:
    row: dict
    ca: np.ndarray
    ca_count: int
    mean_plddt: float
    single_chain: bool

    def preference(self):
        return (
            self.ca_count / len(self.ca) < MIN_COVERAGE,
            not self.single_chain,
            -self.mean_plddt,
            -self.ca_count,
            self.row['fold_locator'],
            self.row['input chain'],
        )


def scan(groups, domains, domain_type):
    observations = defaultdict(list)
    for locator, rows in groups.items():
        selected = [row for row in rows if domains.get(row['input description']) == domain_type]
        if not selected:
            continue

        try:
            structure = load_structure(locator, number=0)
            labels = {author: label for label, author in
                      author_chain_ids(structure.content, structure.sequences).items()}
            for row in selected:
                chain = labels.get(row['input chain'])
                if chain is None:
                    raise ValueError(f"manifest chain {row['input chain']!r} is absent from model 0")
                sequence = structure.sequences[chain]
                atoms = [atom for atom in structure.atoms[chain] if atom['name'] == 'CA']
                if not atoms:
                    raise ValueError(f"manifest chain {row['input chain']!r} has no C-alpha coordinates")
                ca = np.full((len(sequence), 3), np.nan)
                for atom in atoms:
                    ca[atom['number'] - 1] = atom['coord']
                mean_plddt = -math.inf
                if structure.plddt_known[chain]:
                    mean_plddt = sum(atom['bfactor'] for atom in atoms) / len(atoms)
                key = (row['input description'], sequence, structure.modifications.get(chain, ()))
                observations[key].append(Observation(row, ca, len(atoms), mean_plddt, len(labels) == 1))
        except ERRORS as error:
            raise ValueError(f'{locator}: {error}') from error
    if not observations:
        raise ValueError(f'no manifest chains match domain type {domain_type!r}')
    return observations


def aligned_rmsd(first, second):
    """Compare the same sequence positions, allowing only rigid rotations."""
    shared = np.isfinite(first[:, 0]) & np.isfinite(second[:, 0])
    if shared.sum() < max(3, math.ceil(MIN_COVERAGE * len(first))):
        return math.inf
    a, b = first[shared], second[shared]
    a -= a.mean(axis=0)
    b -= b.mean(axis=0)
    left, _, right = np.linalg.svd(a.T @ b)
    if np.linalg.det(left @ right) < 0:
        left[:, -1] *= -1
    residuals = a @ (left @ right) - b
    return float(np.sqrt(np.mean(np.sum(residuals**2, axis=1))))


def representatives(observations, cutoff):
    """Retain the preferred observation among conformations within the cutoff."""
    for group in observations.values():
        retained = []
        for candidate in sorted(group, key=Observation.preference):
            if any(aligned_rmsd(candidate.ca, other.ca) <= cutoff for other in retained):
                continue
            retained.append(candidate)
            yield candidate.row


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', required=True, help='AlphaFold manifest TSV')
    parser.add_argument('--domain-file', required=True, help='TSV with Sequence Name and Domain Type columns')
    parser.add_argument('--domain', default='DD', help='domain type to select (default: DD)')
    parser.add_argument('--rmsd-cutoff', type=float, default=1.5,
                        help='maximum aligned C-alpha RMSD in angstroms for merging (default: 1.5)')
    parser.add_argument('--output', required=True, help='output catalog TSV with the input manifest columns')
    args = parser.parse_args(argv)
    if not math.isfinite(args.rmsd_cutoff) or args.rmsd_cutoff <= 0:
        parser.error('--rmsd-cutoff must be finite and positive')
    target = Path(args.output).resolve()
    if target.suffix.lower() != '.tsv' or target in {Path(p).resolve() for p in (args.manifest, args.domain_file)}:
        parser.error('--output must be a separate .tsv file')
    try:
        groups = read_manifest_groups(args.manifest)
        domains = read_domains(args.domain_file)
        observed = scan(groups, domains, args.domain)
        rows = list(representatives(observed, args.rmsd_cutoff))
        write_cache(target, rows[0].keys(), rows)
    except (*ERRORS, csv.Error, np.linalg.LinAlgError) as error:
        parser.error(str(error))
    print(f'{sum(map(len, observed.values()))} chains in {len(observed)} domain groups; '
          f'{len(rows)} representatives at {args.rmsd_cutoff:g} Å RMSD', file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
