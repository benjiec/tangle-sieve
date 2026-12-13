#!/usr/bin/env python3
"""Place pairs of aligned chains on PDB interfaces and score contacts and clashes."""
import argparse
from collections import defaultdict
import csv
from dataclasses import dataclass
import gzip
import io
from itertools import combinations, product
import math
from pathlib import Path
import sys

import numpy as np
from Bio.PDB import MMCIFIO, MMCIFParser
from Bio.PDB.PDBExceptions import PDBConstructionException

from sieve.alphafold_cache import write_cache
from sieve.alphafold_death_rules import candidate_interface, classify, elements_for_chain
from sieve.alphafold_helix_normalization import normalize_helices
from sieve.alphafold_manifest import author_chain_ids
from sieve.alphafold_overlap import Options, pair_geometry, transformed
from sieve.alphafold_patch_metrics import ERRORS
from sieve.alphafold_reference_alignment import HIT_COLUMNS, align_chain, query_chain, reference_chain
from sieve.alphafold_secondary import find_dssp
from sieve.alphafold_structure import load_structure, read_reference_chains
from sieve.interface.death import RULES
from sieve.interface_description import secondary_structure


PAIRING_ERRORS = (*ERRORS, csv.Error, EOFError, PDBConstructionException, np.linalg.LinAlgError)
SOURCE_FIELDS = ('source_path', 'fold_locator', 'input chain', 'input description', 'rmsd_A')
FACE_FIELDS = ('contact_elements', 'faces', 'face_status')
COLUMNS = (
    'reference_chain_a', 'reference_chain_b',
    *(f'{name}_{side}' for side in ('a', 'b') for name in SOURCE_FIELDS),
    'reference_contacts', 'mapped_reference_contacts', 'recovered_reference_contacts',
    'reference_contact_recall', 'contact_residue_pairs', 'min_distance_A', 'max_overlap_A',
    'clash_atom_pairs', 'clash_residue_pairs', 'backbone_backbone_clashes', 'clash_free',
    'backbone_clear', 'reference_clash_atom_pairs', 'reference_backbone_backbone_clashes',
    'contact_distance_A',
    *(f'{prefix}{name}_{side}' for prefix in ('', 'reference_')
      for side in ('a', 'b') for name in FACE_FIELDS),
    'interface_call', 'reference_interface_call',
)


@dataclass(frozen=True)
class ChainAnnotation:
    chain: str
    numbers: dict
    codes: dict
    segments: list
    elements: dict | None
    status: str

    def describe(self, positions):
        if self.elements is None:
            return '', None, self.status
        if not positions <= self.numbers.keys():
            return '', None, 'unavailable: contacting residues lack numbering correspondence'
        selected = {self.numbers[position] for position in positions}
        counts = {name: len(selected & residues) for name, residues in self.elements.items()}
        counts['other'] = len(selected) - sum(counts.values())
        elements = '; '.join(f'{name}={count}' for name, count in counts.items() if count)
        faces, _, _ = classify(self.chain, selected, self.codes, self.segments, RULES['DD'])
        return elements, faces, self.status


@dataclass(frozen=True)
class Placement:
    hit: dict
    atoms: list
    residue_map: dict
    annotation: ChainAnnotation | None = None


def annotate_chain(chain, structure, numbers):
    model, codes, segments, dssp_status = structure
    status = f"unavailable: {dssp_status.get('reason', 'DSSP not assigned')}"
    if dssp_status['status'] != 'assigned':
        return ChainAnnotation(chain, numbers, codes, [], None, status)
    if any(residue.id[2].strip() for residue in model[chain] if 'CA' in residue):
        return ChainAnnotation(chain, numbers, codes, [], None, 'unavailable: insertion codes')
    segments, _ = normalize_helices(model, chain, codes, segments, connector_length=1, angle=75)
    elements, status = elements_for_chain(chain, codes, segments)
    return ChainAnnotation(chain, numbers, codes, segments, elements, status)


def reference_annotations(path, proteins, dssp):
    path = Path(path)
    compressed = path.suffix.lower() == '.gz'
    suffix = (Path(path.stem).suffix if compressed else path.suffix).lower()
    model = next(iter(proteins.values()))[0].parent.parent
    cif = ''
    if dssp and suffix in ('.cif', '.mmcif'):
        with (gzip.open if compressed else open)(path, 'rt', encoding='utf-8') as stream:
            cif = stream.read()
    elif dssp:
        writer = MMCIFIO()
        writer.set_structure(model)
        stream = io.StringIO()
        writer.save(stream)
        cif = stream.getvalue()
    structure = (model, *secondary_structure(model, cif, dssp))
    return {chain: annotate_chain(chain, structure, {(r.id[1], ''): r.id[1] for r in residues})
            for chain, residues in proteins.items()}


def query_annotation(author, label, source, structure):
    origins = source.residue_origins[label]
    numbers = {int(position): int(origin['auth_seq_id']) for position, origin in origins.items()
               if origin['insertion_code'] in ('.', '?', '')
               and origin['auth_seq_id'] not in ('.', '?', '')}
    return annotate_chain(author, structure, numbers)


def describe_contacts(contacts, left, right, prefix=''):
    fields, faces = {}, []
    for index, (side, annotation) in enumerate((('a', left), ('b', right))):
        positions = {pair[index] for pair in contacts}
        description = (annotation.describe(positions) if annotation else
                       ('', None, 'unavailable: DSSP not assigned'))
        for name, value in zip(FACE_FIELDS, description):
            fields[f'{prefix}{name}_{side}'] = value
        faces.append(description[1])
    fields[f'{prefix}interface_call'] = candidate_interface(*faces)
    return fields


def read_alignment_groups(path, *, by_file=False):
    groups = defaultdict(lambda: defaultdict(list))
    required = (*HIT_COLUMNS, 'reference_file') if by_file else HIT_COLUMNS
    seen = set()
    with open(path, encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t', strict=True)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not set(HIT_COLUMNS) <= set(fields):
            raise ValueError('alignment TSV lacks required columns from alphafold-align-reference.py')
        if by_file and 'reference_file' not in fields:
            raise ValueError('directory mode requires the reference_file column in the alignment TSV')
        for line, row in enumerate(reader, 2):
            if None in row or any(not row[column] for column in required):
                raise ValueError(f'alignment TSV row {line} is incomplete')
            filename = row['reference_file'] if by_file else None
            key = (filename, row['reference_chain'], row['fold_locator'], row['input chain'])
            if key in seen:
                raise ValueError(f'alignment TSV row {line} repeats a query and reference chain')
            seen.add(key)
            groups[filename][row['reference_chain']].append(row)
    return groups


def read_hits(path):
    return read_alignment_groups(path)[None]


def reference_atoms(residues):
    atoms = [dict(number=(r.id[1], r.id[2].strip()), name=atom.name, element=atom.element,
                  coord=atom.coord) for r in residues for atom in r]
    if not np.isfinite([a['coord'] for a in atoms]).all():
        raise ValueError('reference contains nonfinite atom coordinates')
    return atoms


def pick_interfaces(chains, requested, options):
    for a, b in requested or combinations(chains, 2):
        if a == b or a not in chains or b not in chains:
            raise ValueError(f'expected two distinct reference chains, got {a!r} and {b!r}')
        metrics, _, contacts = pair_geometry(chains[a], chains[b], options)
        if contacts:
            yield a, b, metrics, contacts
        elif requested:
            raise ValueError(f'reference chains {a!r} and {b!r} have no interchain contacts')


def place(hit, atoms, query, reference, annotation=None):
    alignment = align_chain(query, reference)
    if alignment is None or len(alignment.residue_map) != int(hit['aligned_ca']):
        raise ValueError('recomputed alignment does not reproduce the reported aligned length')
    if not math.isclose(alignment.rmsd, float(hit['rmsd_A']), abs_tol=0.001, rel_tol=0):
        raise ValueError('recomputed alignment does not reproduce the reported RMSD against this reference')
    return Placement(hit, transformed(atoms, alignment.rotation, alignment.translation),
                     alignment.residue_map, annotation)


def build_placements(hits, references, proteins, dssp=None):
    by_locator = defaultdict(list)
    placements = defaultdict(list)
    reference_structures = {chain: reference_chain(proteins[chain]) for chain in references}
    for chain in references:
        for hit in hits[chain]:
            by_locator[hit['fold_locator']].append(hit)
    for locator, rows in by_locator.items():
        structure = load_structure(locator, number=0)
        labels = {author: label for label, author in
                  author_chain_ids(structure.content, structure.sequences).items()}
        queries = {}
        annotations = {}
        if dssp:
            model = MMCIFParser(QUIET=True).get_structure('query', io.StringIO(structure.content))[0]
            secondary = (model, *secondary_structure(model, structure.content, dssp))
        for hit in rows:
            reference = hit['reference_chain']
            author = hit['input chain']
            try:
                if author not in labels:
                    raise ValueError('query chain missing from model 0')
                label = labels[author]
                atoms = structure.atoms[label]
                if label not in queries:
                    queries[label] = query_chain(structure.sequences[label], atoms)
                    if dssp:
                        annotations[label] = query_annotation(author, label, structure, secondary)
                placements[reference].append(place(hit, atoms, queries[label], reference_structures[reference],
                                                   annotations.get(label)))
            except (ValueError, TypeError, KeyError) as error:
                raise ValueError(f'{locator} chain {author!r} on reference chain {reference!r}: {error}') from error
    return placements


def pair_row(left, right, ref_contacts, ref_metrics, options):
    metrics, _, contacts = pair_geometry(left.atoms, right.atoms, options)
    mapped = {(left.residue_map[a], right.residue_map[b])
              for a, b in ref_contacts if a in left.residue_map and b in right.residue_map}
    recovered = len(mapped & contacts)
    row = dict(reference_chain_a=left.hit['reference_chain'], reference_chain_b=right.hit['reference_chain'])
    for side, placement in (('a', left), ('b', right)):
        row.update({f'{key}_{side}': placement.hit[key] for key in SOURCE_FIELDS})
    row.update(reference_contacts=len(ref_contacts), mapped_reference_contacts=len(mapped),
               recovered_reference_contacts=recovered, reference_contact_recall=recovered / len(ref_contacts),
               clash_free=str(metrics['clash_atom_pairs'] == 0).lower(),
               backbone_clear=str(metrics['backbone_backbone_clashes'] == 0).lower(),
               reference_clash_atom_pairs=ref_metrics['clash_atom_pairs'],
               reference_backbone_backbone_clashes=ref_metrics['backbone_backbone_clashes'],
               contact_distance_A=options.contact_distance,
               **metrics)
    row.update(describe_contacts(contacts, left.annotation, right.annotation))
    return row


def ranking(row):
    return (row['recovered_reference_contacts'] == 0, row['backbone_clear'] != 'true',
            row['clash_free'] != 'true', -row['reference_contact_recall'],
            row['clash_atom_pairs'], float(row['rmsd_A_a']) + float(row['rmsd_A_b']))


def ranked_pairs(interfaces, placements, options, stderr, annotations=None):
    annotations = annotations or {}
    for a, b, metrics, contacts in interfaces:
        reference = describe_contacts(contacts, annotations.get(a), annotations.get(b), 'reference_')
        rows = [dict(pair_row(left, right, contacts, metrics, options), **reference)
                for left, right in product(placements[a], placements[b])]
        recovering = [row for row in rows if row['recovered_reference_contacts']]
        strict = sum(row['clash_free'] == 'true' for row in recovering)
        backbone = sum(row['backbone_clear'] == 'true' for row in recovering)
        print(f'{a}/{b}: {len(rows)} pairs, {len(recovering)} recover reference contacts, '
              f'{strict} clash-free and {backbone} backbone-clear among those', file=stderr)
        yield from sorted(rows, key=ranking)


def reference_placements(path, hits, requested, options, dssp, stderr, *, allow_empty=False):
    proteins = read_reference_chains(path)
    chains = {chain: reference_atoms(residues) for chain, residues in proteins.items()}
    missing = hits.keys() - chains.keys()
    if missing:
        raise ValueError(f'alignment TSV contains unknown reference chains: {sorted(missing)}')
    interfaces = list(pick_interfaces(chains, requested, options))
    if not interfaces:
        if allow_empty:
            print('No contacting reference chain pairs', file=stderr)
            return
        raise ValueError('reference has no contacting chain pairs')
    references = dict.fromkeys(chain for a, b, _, _ in interfaces for chain in (a, b))
    annotations = reference_annotations(path, proteins, dssp)
    placements = build_placements(hits, references, proteins, dssp)
    yield from ranked_pairs(interfaces, placements, options, stderr, annotations)


def directory_placements(paths, groups, requested, options, dssp, stderr):
    for path in paths:
        print(f'Reference file {path.name}', file=stderr)
        hits = groups.get(path.name)
        if not hits:
            print('No alignment hits', file=stderr)
            continue
        try:
            for row in reference_placements(path, hits, requested, options, dssp, stderr, allow_empty=True):
                yield dict(row, reference_file=path.name)
        except PAIRING_ERRORS as error:
            raise ValueError(f'{path}: {error}') from error


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--alignments', required=True, help='TSV from alphafold-align-reference.py')
    parser.add_argument('--reference', required=True,
                        help='same PDB/mmCIF file or directory of *.cif.gz files used for the alignments')
    parser.add_argument('--reference-chains', nargs=2, action='append', metavar=('A', 'B'),
                        help='restrict to this contacting reference pair, repeatable (default: all interfaces)')
    parser.add_argument('--output', required=True,
                        help='single TSV with all ranked pairs and clash flags, with reference_file in directory mode')
    parser.add_argument('--clash-overlap', type=float, default=0.4, help='heavy-atom VDW overlap in Å (default: 0.4)')
    parser.add_argument('--contact-distance', type=float, default=4.5, help='heavy-atom contact distance in Å (default: 4.5)')
    parser.add_argument('--dssp', help='mkdssp executable for DD face calls (otherwise SIEVE_DSSP, then PATH)')
    args = parser.parse_args(argv)
    try:
        reference = Path(args.reference)
        is_directory = reference.is_dir()
        paths = sorted(path for path in reference.glob('*.cif.gz') if path.is_file()) if is_directory else [reference]
        if not paths:
            raise ValueError(f'no *.cif.gz reference files in {reference}')
        target = Path(args.output).resolve()
        if target.suffix.lower() != '.tsv' or target in {p.resolve() for p in (Path(args.alignments), *paths)}:
            raise ValueError('--output must be a separate .tsv file')
        options = Options(clash_overlap=args.clash_overlap, contact_distance=args.contact_distance)
        dssp = find_dssp(args.dssp)
        if is_directory:
            groups = read_alignment_groups(args.alignments, by_file=True)
            missing = groups.keys() - {path.name for path in paths}
            if missing:
                raise ValueError(f'alignment TSV contains reference files outside {reference}: {sorted(missing)}')
            rows = directory_placements(paths, groups, args.reference_chains, options, dssp, sys.stderr)
            write_cache(target, ('reference_file', *COLUMNS), rows)
        else:
            hits = read_hits(args.alignments)
            rows = reference_placements(reference, hits, args.reference_chains, options, dssp, sys.stderr)
            write_cache(target, COLUMNS, rows)
    except PAIRING_ERRORS as error:
        parser.error(str(error))
    return 0


if __name__ == '__main__':
    sys.exit(main())
