"""Build the 1ROP pilot inputs from the deposited asymmetric unit."""
import csv
from copy import deepcopy
from pathlib import Path

import numpy as np
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import MMCIFIO, MMCIFParser, Model
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from sieve.interface.experimental import load_prepared_model


DIRECTORY = Path(__file__).resolve().parent
ASSEMBLY = '1'
SOURCE_CHAIN = 'A'  # label_asym_id of the protein
COPIES = {'A': '1', 'B': '2'}  # output chain to deposited assembly operator


def rows(cif, category, *fields):
    return zip(*(cif[f'_{category}.{field}'] for field in fields), strict=True)


def prepare():
    source = DIRECTORY / '1rop-source.cif'
    cif = MMCIF2Dict(source)
    operators = [expression for assembly, expression, chains in rows(
        cif, 'pdbx_struct_assembly_gen', 'assembly_id', 'oper_expression', 'asym_id_list',
    ) if assembly == ASSEMBLY and SOURCE_CHAIN in chains.split(',')]
    if len(operators) != 1 or set(operators[0].split(',')) != set(COPIES.values()):
        raise ValueError('1ROP assembly definition differs from the pilot selection')

    positions = {int(n): (monomer, author_chain, author_number, insertion)
                 for chain, n, monomer, author_chain, author_number, insertion in rows(
                     cif, 'pdbx_poly_seq_scheme', 'asym_id', 'seq_id', 'mon_id',
                     'pdb_strand_id', 'auth_seq_num', 'pdb_ins_code',
                 ) if chain == SOURCE_CHAIN}
    if sorted(positions) != list(range(1, len(positions) + 1)):
        raise ValueError('expected consecutive deposited construct positions')
    sequence = ''.join(protein_letters_3to1[positions[n][0]] for n in sorted(positions))

    # label_seq_id gives construct positions while preserving coordinate gaps.
    structure = MMCIFParser(auth_chains=False, auth_residues=False, QUIET=True).get_structure('1rop', source)
    source_chain = structure[0][SOURCE_CHAIN]
    observed = {r.id[1]: r.resname for r in source_chain if 'CA' in r}
    if any(positions[n][0] != monomer for n, monomer in observed.items()):
        raise ValueError('observed residue disagrees with deposited construct')
    operation_rows = {operator: index for index, operator in enumerate(cif['_pdbx_struct_oper_list.id'])}
    assembly = Model.Model(0)
    for chain, operator in COPIES.items():
        index = operation_rows[operator]
        rotation = np.array([[float(cif[f'_pdbx_struct_oper_list.matrix[{i}][{j}]'][index])
                              for j in (1, 2, 3)] for i in (1, 2, 3)])
        translation = np.array([float(cif[f'_pdbx_struct_oper_list.vector[{i}]'][index]) for i in (1, 2, 3)])
        copy = deepcopy(source_chain)
        copy.detach_parent()
        copy.id = chain
        copy.transform(rotation.T, translation)  # Bio.PDB right-multiplies row vectors.
        assembly.add(copy)

    prepared = DIRECTORY / '1rop-prepared.cif'
    writer = MMCIFIO()
    writer.set_structure(assembly)
    writer.save(str(prepared))
    load_prepared_model(prepared.read_text())

    (DIRECTORY / 'construct.fasta').write_text(f'>1rop deposited ROP construct; assembly 1 has two copies\n{sequence}\n')
    with (DIRECTORY / 'residue-map.tsv').open('w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['prepared_chain', 'construct_position', 'residue', 'source_label_asym_id',
                         'source_auth_asym_id', 'source_auth_seq_id', 'insertion_code', 'operator', 'ca_resolved'])
        for chain, operator in COPIES.items():
            for number, (monomer, author_chain, author_number, insertion) in sorted(positions.items()):
                writer.writerow([chain, number, monomer, SOURCE_CHAIN, author_chain,
                                 '' if author_number in ('.', '?') else author_number,
                                 '' if insertion in ('.', '?') else insertion, operator, int(number in observed)])


if __name__ == '__main__':
    prepare()
