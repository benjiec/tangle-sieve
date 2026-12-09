"""Reproduce the 3MOP FASTA, coordinate pair, and residue map."""
import csv
import gzip
from pathlib import Path

from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import MMCIFIO, MMCIFParser, Model
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from sieve.interface.experimental import load_prepared_model


DIRECTORY = Path(__file__).resolve().parent


def table(cif, category, *fields):
    return zip(*(cif[f'_{category}.{field}'] for field in fields), strict=True)


def prepare():
    entry = '3MOP'
    chain_names = {'C': 'MyD88', 'G': 'IRAK4'}
    assembly = '1'
    directory = DIRECTORY
    source = directory / f'{entry.lower()}-source.cif.gz'
    with gzip.open(source, 'rt') as stream:
        cif = MMCIF2Dict(stream)
        stream.seek(0)
        model = MMCIFParser(auth_chains=False, auth_residues=False, QUIET=True).get_structure(entry, stream)[0]
    if cif['_entry.id'] != [entry]:
        raise ValueError(f'{source} does not contain {entry}')

    chains_in_assembly = [chains.split(',') for number, operator, chains in table(
        cif, 'pdbx_struct_assembly_gen', 'assembly_id', 'oper_expression', 'asym_id_list',
    ) if number == assembly and operator == '1']
    if len(chains_in_assembly) != 1 or not set(chain_names) <= set(chains_in_assembly[0]):
        raise ValueError(f'{entry} assembly {assembly} does not contain both selected chains under operator 1')
    operations = dict(table(cif, 'pdbx_struct_oper_list', 'id', 'symmetry_operation'))
    if operations.get('1') != 'x,y,z':
        raise ValueError(f'{entry} operator 1 must be the identity')

    scheme = list(table(cif, 'pdbx_poly_seq_scheme', 'asym_id', 'seq_id', 'mon_id',
                        'pdb_strand_id', 'pdb_seq_num', 'auth_seq_num', 'pdb_ins_code'))
    fasta, mapping = [], []
    for chain, name in chain_names.items():
        positions = {int(r[1]): r[2:] for r in scheme if r[0] == chain}
        indices = sorted(positions)
        if not indices or indices != list(range(1, len(positions) + 1)):
            raise ValueError(f'{entry} chain {chain} lacks a consecutive construct sequence')
        observed = {r.id[1]: r.resname for r in model[chain] if 'CA' in r}
        if any(positions[n][0] != monomer for n, monomer in observed.items()):
            raise ValueError(f'{entry} chain {chain} observed sequence disagrees with its construct')
        sequence = ''.join(protein_letters_3to1[positions[n][0]] for n in indices)
        fasta.append(f'>{entry}_{name}_{chain}\n{sequence}\n')
        for n in indices:
            fields = ['' if value in ('.', '?') else value for value in positions[n]]
            mapping.append([chain, n, *fields, int(n in observed)])

    (directory / 'construct.fasta').write_text(''.join(fasta))
    pair = Model.Model(0)
    for chain in chain_names:
        pair.add(model[chain].copy())
    prepared = directory / f'{entry.lower()}-prepared.cif'
    writer = MMCIFIO()
    writer.set_structure(pair)
    writer.save(str(prepared))
    load_prepared_model(prepared.read_text())
    with (directory / 'residue-map.tsv').open('w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['chain', 'construct_position', 'residue', 'source_auth_asym_id',
                         'source_pdb_seq_num', 'source_auth_seq_id', 'insertion_code', 'ca_resolved'])
        writer.writerows(mapping)


if __name__ == '__main__':
    prepare()
