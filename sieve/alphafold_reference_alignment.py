"""Sequence correspondence and rigid C-alpha fits for reference-chain placements."""
from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.PDBData import protein_letters_3to1_extended

from sieve.alphafold_overlap import fit, rmsd


SOURCE_COLUMNS = ('source_path', 'fold_locator', 'input chain', 'input description')
HIT_COLUMNS = ('reference_chain', *SOURCE_COLUMNS, 'rmsd_A', 'aligned_ca')
SUBSTITUTIONS = substitution_matrices.load('BLOSUM62')


@dataclass(frozen=True)
class Chain:
    sequence: str
    positions: tuple
    ca: np.ndarray


@dataclass(frozen=True)
class Alignment:
    residue_map: dict
    rotation: np.ndarray
    translation: np.ndarray
    rmsd: float


def reference_chain(protein):
    residues = [r for r in protein if 'CA' in r]
    sequence = ''.join(protein_letters_3to1_extended.get(r.resname, 'X') for r in residues)
    positions = tuple((r.id[1], r.id[2].strip()) for r in residues)
    ca = np.array([r['CA'].coord for r in residues], dtype=float)
    if not np.isfinite(ca).all():
        raise ValueError('reference chain has nonfinite C-alpha coordinates')
    return Chain(sequence, positions, ca)


def query_chain(sequence, atoms):
    ca_atoms = sorted((atom for atom in atoms if atom['name'] == 'CA'), key=lambda atom: atom['number'])
    if not ca_atoms:
        raise ValueError('query chain has no C-alpha coordinates')
    positions = tuple(atom['number'] for atom in ca_atoms)
    observed = ''.join(sequence[pos - 1] for pos in positions)
    return Chain(observed, positions, np.array([atom['coord'] for atom in ca_atoms]))


@lru_cache(maxsize=4096)
def aligned_indices(query, reference):
    """Map observed residues with BLOSUM62 and free terminal gaps."""
    aligner = PairwiseAligner()
    aligner.substitution_matrix = SUBSTITUTIONS
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.end_gap_score = 0
    indices = aligner.align(query, reference)[0].indices
    return indices[:, (indices >= 0).all(axis=0)]


def align_chain(query, reference, min_coverage=0, max_rmsd=math.inf):
    query_indices, reference_indices = aligned_indices(query.sequence, reference.sequence)
    aligned = len(query_indices)
    if aligned < 3 or aligned / max(len(query.ca), len(reference.ca)) < min_coverage:
        return None
    mobile, fixed = query.ca[query_indices], reference.ca[reference_indices]
    rotation, translation = fit(fixed, mobile)
    deviation = rmsd(np.linalg.norm(mobile @ rotation + translation - fixed, axis=1))
    if deviation > max_rmsd:
        return None
    residue_map = {reference.positions[r]: query.positions[q]
                   for q, r in zip(query_indices, reference_indices)}
    return Alignment(residue_map, rotation, translation, deviation)
