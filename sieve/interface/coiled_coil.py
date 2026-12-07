"""Classify helix packing and linkers within a single chain-pair patch."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations

from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB.ic_data import residue_atom_bond_state
import numpy as np

from sieve.alphafold_patch_metrics import extract_patch_metrics
from sieve.alphafold_pdockq2 import parse_model
from sieve.alphafold_pdockq2_patches import Options
from sieve.interface import domain
from sieve.interface.measurements import TIGHT_CONTACT_CUTOFF, heavy_contacts, selected_confidence
from sieve.interface.results import Classification, Evaluation, InterfaceLabel
from sieve.interface_description import BACKBONE, protein_residues


DOMAINS = frozenset({'coil'})
DISCOVERY_CUTOFF = 10.0
SCORING_CUTOFF = 8.0
PACKING_CUTOFF = 7.0
MIN_HELIX_LENGTH = 14
MIN_CONTACT_RESIDUES = 4
MIN_CONTACT_SPAN = 10.0
PARALLEL_ANGLE = 30.0
ANTIPARALLEL_ANGLE = 150.0
PEPTIDE_BOND_CUTOFF = 1.75
LOOP_CODES = frozenset(('-', 'T', 'S', 'P'))
STRUCTURED_CODES = frozenset(('H', 'G', 'I', 'E', 'B'))
SCORE_FIELDS = (
    'pDockQ2 max', 'pDockQ2 1 to 2', 'pDockQ2 2 to 1',
    'normalized PAE 1 to 2', 'normalized PAE 2 to 1', 'interface pLDDT 1', 'interface pLDDT 2',
    'region mean pLDDT 1', 'region mean pLDDT 2',
)


@dataclass(frozen=True, order=True)
class Helix:
    chain: str
    start: int
    end: int

    @property
    def residues(self):
        return range(self.start, self.end + 1)


@dataclass
class HelixContact:
    helices: tuple[Helix, Helix]
    footprints: tuple[set, set]
    angle: float
    spans: tuple[float, float]

    @property
    def orientation(self):
        if self.angle <= PARALLEL_ANGLE:
            return 'parallel'
        if self.angle >= ANTIPARALLEL_ANGLE:
            return 'antiparallel'
        return 'off-axis'


def patch_contacts(row, structure):
    model, codes, _, _ = structure
    chains = row['chain 1'], row['chain 2']
    selections = []
    for chain, side in zip(chains, (1, 2)):
        selected = {int(n) for n in row[f'interface residues {side}'].split(',') if n}
        selections.append([r for r in protein_residues(model[chain]) if r.id[1] in selected])
    contacts = heavy_contacts(*selections, TIGHT_CONTACT_CUTOFF)
    tight = {pair: distance for pair, distance in contacts.items()
             if all(codes.get((chain, n)) == 'H' for chain, n in zip(chains, pair))}
    return contacts, tight


def footprint(pairs):
    return {a for a, _ in pairs}, {b for _, b in pairs}


def helix_axis(model, helix, residues):
    coords = np.array([model[helix.chain][n]['CA'].coord for n in residues], dtype=float)
    axis = np.linalg.svd(coords - coords.mean(axis=0), full_matrices=False)[2][0]
    return axis if axis @ (coords[-1] - coords[0]) > 0 else -axis


def projection(model, helix, residues, axis):
    values = [model[helix.chain][n]['CA'].coord @ axis for n in residues]
    return min(values), max(values)


def helix_contacts(model, segments, chains, tight):
    helices = [Helix(s['chain'], s['start'], s['end']) for s in segments if s['code'] == 'H']
    by_residue = {(h.chain, n): h for h in helices if len(h.residues) >= MIN_HELIX_LENGTH
                  for n in h.residues}
    groups = defaultdict(dict)
    for pair, distance in tight.items():
        left, right = (by_residue.get((c, n)) for c, n in zip(chains, pair))
        if left is not None and right is not None:
            groups[left, right][pair] = distance
    result = []
    for pair, contacts in groups.items():
        ids = footprint(contacts)
        if min(map(len, ids)) < MIN_CONTACT_RESIDUES:
            continue
        axes = [helix_axis(model, h, range(min(ns), max(ns) + 1)) for h, ns in zip(pair, ids)]
        angle = float(np.degrees(np.arccos(np.clip(axes[0] @ axes[1], -1, 1))))
        spans = tuple(hi - lo for lo, hi in (projection(model, h, ns, axis)
                                            for h, ns, axis in zip(pair, ids, axes)))
        result.append(HelixContact(pair, ids, angle, spans))
    return result


def sidechain_center(residue):
    code = protein_letters_3to1.get(residue.resname)
    atoms = {a.name: a for a in residue if a.name not in BACKBONE and a.element not in ('H', 'D')}
    if code == 'G':
        return residue['CA'].coord
    expected = {'CB'} | (set(residue_atom_bond_state.get(code, ())) - BACKBONE)
    if code is not None and expected <= atoms.keys():
        return np.mean([a.coord for a in atoms.values()], axis=0)
    return None


def complementarity(centers, residues):
    """Find reciprocal or cyclic knobs whose holes contain the partner knob."""
    directed = defaultdict(set)
    for knob_helix, knobs in residues.items():
        for hole_helix, hole_centers in centers.items():
            if knob_helix == hole_helix:
                continue
            # The middle positions are consecutive. Either edge can span 3 or 4 residues.
            holes = [(i, i + left, i + left + 1, i + left + 1 + right)
                     for i in hole_centers for left in (3, 4) for right in (3, 4)]
            holes = [hole for hole in holes if all(n in hole_centers for n in hole)]
            if not holes:
                continue
            coords = np.array([[hole_centers[n] for n in hole] for hole in holes])
            for n in sorted(knobs & centers[knob_helix].keys()):
                distance = np.linalg.norm(coords - centers[knob_helix][n], axis=2)
                hits = np.flatnonzero(distance.max(axis=1) <= PACKING_CUTOFF)
                for hit in hits:
                    directed[knob_helix, n].update((hole_helix, member) for member in holes[hit][1:3]
                                                  if member in residues[hole_helix])

    def cycles(start, path):
        for other in directed.get(path[-1], ()):
            if other == start and len(path) > 1:
                yield frozenset(path)
            elif other[0] not in {helix for helix, _ in path} and other > start:
                yield from cycles(start, (*path, other))

    return {layer for knob in directed for layer in cycles(knob, (knob,))}


def contact_groups(model, contacts):
    """Keep overlapping contacts together, with a common axial interval per group."""
    neighbors = defaultdict(set)
    for (i, first), (j, second) in combinations(enumerate(contacts), 2):
        linked = bool(set(first.helices) & set(second.helices))
        if not linked:
            # Two cross-chain edges can belong to one bundle through same-chain packing.
            for a, b in zip(first.helices, second.helices):
                contacts_on_chain = heavy_contacts(
                    [model[a.chain][n] for n in a.residues], [model[b.chain][n] for n in b.residues],
                    TIGHT_CONTACT_CUTOFF,
                )
                if min(map(len, footprint(contacts_on_chain))) >= MIN_CONTACT_RESIDUES:
                    linked = True
                    break
        if linked:
            neighbors[i].add(j)
            neighbors[j].add(i)
    groups = {}
    for helix in sorted({h for contact in contacts for h in contact.helices}):
        axis = helix_axis(model, helix, helix.residues)
        intervals = []
        for index, contact in enumerate(contacts):
            left, right = (projection(model, h, ids, axis)
                           for h, ids in zip(contact.helices, contact.footprints))
            intervals.append((index, max(left[0], right[0]), min(left[1], right[1])))
        for _, start, _ in intervals:
            active = {i for i, lo, hi in intervals if lo <= start <= hi - MIN_CONTACT_SPAN}
            while active:
                pending = {active.pop()}
                component = set()
                while pending:
                    member = pending.pop()
                    component.add(member)
                    following = neighbors[member] & active
                    active.difference_update(following)
                    pending.update(following)
                if len(component) > 1:
                    lo = max(lo for i, lo, _ in intervals if i in component)
                    hi = min(hi for i, _, hi in intervals if i in component)
                    group = frozenset(component)
                    previous = groups.get(group)
                    if previous is None or hi - lo > previous[2] - previous[1]:
                        groups[group] = axis, lo, hi
    maximal = {group: window for group, window in groups.items()
               if not any(group < other for other in groups)}
    covered = set().union(*maximal)
    maximal.update({frozenset((i,)): None for i in range(len(contacts)) if i not in covered})
    return maximal


def connected_layers(layers, helices):
    """Require a connected network of repeated layers covering the participating helices."""
    by_topology = defaultdict(set)
    for layer in layers:
        by_topology[frozenset(h for h, _ in layer)].add(layer)
    repeated = []
    for members, observed in by_topology.items():
        positions = [dict(layer) for layer in observed]
        if any(all(abs(first[h] - second[h]) >= 3 for h in members)
               for first, second in combinations(positions, 2)):
            repeated.append(members)
    connected = {min(helices)}
    while True:
        expanded = connected.union(*(members for members in repeated if members & connected))
        if expanded == connected:
            return connected == helices
        connected = expanded


def packing(model, contacts, axial_window=None):
    """Return layers and whether the contacting side chains can be assessed."""
    residues = defaultdict(set)
    for contact in contacts:
        for helix, ids in zip(contact.helices, contact.footprints):
            # Packing can involve a position between two observed heavy-atom contacts.
            residues[helix].update(range(min(ids), max(ids) + 1))
    centers = {}
    for helix, ids in residues.items():
        if axial_window is not None:
            axis, lo, hi = axial_window
            ids.intersection_update(n for n in helix.residues
                                    if lo <= model[helix.chain][n]['CA'].coord @ axis <= hi)
        window = (range(max(helix.start, min(ids) - 4), min(helix.end, max(ids) + 4) + 1)
                  if ids else ())
        centers[helix] = {n: center for n in window
                          if (center := sidechain_center(model[helix.chain][n])) is not None}
    unresolved = any(ids - centers[helix].keys() for helix, ids in residues.items())
    return complementarity(centers, residues), set(residues), unresolved


def connector(codes, chain, helices):
    if len(helices) < 2:
        return None
    gaps = [(first.end, second.start) for first, second in zip(helices, helices[1:])]
    assignments = {codes.get((chain.id, n)) for end, start in gaps for n in range(end + 1, start)}
    if assignments & STRUCTURED_CODES:
        return 'structured connector'
    if assignments - LOOP_CODES:
        return 'connector unresolved'
    for end, start in gaps:
        if start <= end + 1:
            return 'connector unresolved'
        for n in range(end, start):
            if (n not in chain or n + 1 not in chain or 'C' not in chain[n] or 'N' not in chain[n + 1]
                    or chain[n]['C'] - chain[n + 1]['N'] > PEPTIDE_BOND_CUTOFF):
                return 'connector unresolved'
    return 'loop-linked'


def classify_interface(row, structure, domains, *, chains):
    if structure is None or structure[3]['status'] != 'assigned':
        reason = structure[3].get('reason', structure[3]['status']) if structure else 'structure unavailable'
        return Classification(None, {chain: {'face status': reason} for chain in chains}, {})

    model, codes, segments, _ = structure
    ordered = row['chain 1'], row['chain 2']
    all_pairs, tight = patch_contacts(row, structure)
    contacts = helix_contacts(model, segments, ordered, tight)
    substantial = [c for c in contacts if min(c.spans) >= MIN_CONTACT_SPAN]
    if not substantial:
        substantial = [c for c in contacts if c.orientation == 'off-axis']

    sides = {}
    connectors = {}
    for chain in ordered:
        helices = sorted({h for c in substantial for h in c.helices if h.chain == chain})
        linkage = connectors[chain] = connector(codes, model[chain], helices)
        face = ' + '.join(f'α {h.start}–{h.end}' for h in helices)
        if linkage:
            face += f' ({linkage})'
        sides[chain] = {'candidate face': face or None,
                        'face status': 'assigned' if linkage in (None, 'loop-linked') else linkage}

    def outcome(label, reason=None):
        if reason:
            for side in sides.values():
                if side['face status'] == 'assigned':
                    side['face status'] = reason
        for chain, side in sides.items():
            pairs = []
            for contact in substantial:
                local, partner = sorted(contact.helices, key=lambda helix: helix.chain != chain)
                pairs.append(f'{local.start}–{local.end}/{partner.chain}:{partner.start}–{partner.end} '
                             f'{contact.orientation} {contact.angle:.1f}°')
            if pairs:
                side['face status'] += ' [' + ', '.join(sorted(pairs)) + ']'
        return Classification(label, sides, {})

    if not all_pairs:
        return outcome(None, 'no tight contacts')
    if 'structured connector' in connectors.values():
        return outcome(InterfaceLabel.ATYPICAL)
    if 'connector unresolved' in connectors.values():
        return outcome(None)
    if any(codes.get((chain, n)) in (None, '?') for chain, ids in zip(ordered, footprint(all_pairs))
           for n in ids):
        return outcome(None, 'unassigned contact structure')
    if any(contact.orientation == 'off-axis' for contact in substantial):
        return outcome(InterfaceLabel.ATYPICAL, 'off-axis contacts')
    if not substantial:
        if not tight and min(map(len, footprint(all_pairs))) >= MIN_CONTACT_RESIDUES:
            return outcome(InterfaceLabel.ATYPICAL, 'no helical contacts')
        return outcome(None, 'insufficient helical contact span')
    evidence = [packing(model, [substantial[i] for i in sorted(group)], window)
                for group, window in contact_groups(model, substantial).items()]
    complete = [connected_layers(layers, helices) for layers, helices, _ in evidence]
    if all(complete):
        return outcome(InterfaceLabel.CANONICAL)
    if any(unresolved and not passed for (_, _, unresolved), passed in zip(evidence, complete)):
        return outcome(None, 'packing atoms unresolved')
    has_layers = any(layers for layers, _, _ in evidence)
    if any(complete) or (len(evidence) == 1 and has_layers):
        return outcome(InterfaceLabel.VARIANT, 'partial packing')
    reason = 'insufficient complementary packing' if has_layers else 'no complementary packing'
    return outcome(InterfaceLabel.ATYPICAL, reason)


def score_patch(row, descriptions, parsed):
    structure = descriptions.models[(row['source'], row['model'])]
    chains = row['chain 1'], row['chain 2']
    patch = {**row, **dict.fromkeys(SCORE_FIELDS), 'pDockQ2 distance cutoff': SCORING_CUTOFF,
             'pDockQ2 contact count': 0, 'tight-contact cutoff': TIGHT_CONTACT_CUTOFF}
    _, tight = patch_contacts(row, structure)
    if not tight:
        return patch
    ids = footprint(tight)
    patch.update(selected_confidence(chains, ids, parsed, cutoff=SCORING_CUTOFF))
    scope = dict(zip(chains, ids))
    selection = {f'interface residues {i}': ','.join(map(str, sorted(numbers)))
                 for i, numbers in enumerate(ids, 1)}
    metrics = descriptions.describe({**row, **selection}, context=scope, tight_contacts=tight,
                                    full_chain_context=True)['metrics']
    patch.update(metrics)
    model = structure[0]
    nearest = min(float(model[chains[0]][a]['CA'] - model[chains[1]][b]['CA'])
                  for a in ids[0] for b in ids[1])
    patch['_coiled_coil_feasibility'] = domain.feasibility({**metrics, 'contact distance min': nearest})
    return patch


def feasibility(patch):
    return patch.get('_coiled_coil_feasibility')


def extract(locator, chains, *, record, seeds, model_scores, dssp):
    result = extract_patch_metrics(locator, options=Options(cutoff=DISCOVERY_CUTOFF), chains=chains,
                                   model_records=[record], model_seeds=seeds, model_scores=model_scores,
                                   dssp=dssp)
    parsed = parse_model(record[2], record[3])
    rows = []
    for row in result.rows:
        if row['scope'] == 'patch' and row['status'] == 'leaf':
            source = row['source']
            patch = score_patch(row, result.descriptions, parsed)
            patch.update(sequence_id=result.sequence_ids[source], fold_id=result.fold_ids[source],
                         **result.model_scores.get((source, row['model']), {}))
            rows.append(patch)
    return Evaluation(rows, result.fold_ids, result.sequence_ids, result.descriptions.models)
