"""Coordinate-only input for interface scoring."""
import io
from pathlib import Path

import numpy as np
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import MMCIFParser
from Bio.PDB.PDBExceptions import PDBConstructionException


def experimental_record(locator):
    path = Path(locator).resolve()
    if path.suffix.lower() != '.cif':
        raise ValueError('--experimental requires a prepared mmCIF (.cif)')
    return str(path), None, path.read_text(), {'_experimental': True}


def load_prepared_model(cif_text):
    """Read one protein model whose residue numbers are construct positions."""
    try:
        structure = MMCIFParser(QUIET=True).get_structure('experimental', io.StringIO(cif_text))
    except PDBConstructionException as exc:
        raise ValueError(f'invalid experimental mmCIF: {exc}') from exc
    if len(structure) != 1:
        raise ValueError('expected one model in the prepared experimental mmCIF')
    model = next(iter(structure))
    for chain in model:
        for residue in chain:
            hetero, number, insertion = residue.id
            if hetero != ' ' or residue.resname not in protein_letters_3to1:
                raise ValueError(f'unsupported experimental residue {chain.id}:{number} {residue.resname}')
            if number < 1 or insertion != ' ':
                raise ValueError(f'expected construct numbering at {chain.id}:{number}{insertion.strip()}')
            if residue.is_disordered():
                raise ValueError(f'choose a conformer before scoring {chain.id}:{number}')
            if any(not np.isfinite(atom.coord).all() for atom in residue):
                raise ValueError(f'nonfinite coordinates at {chain.id}:{number}')
    return model
