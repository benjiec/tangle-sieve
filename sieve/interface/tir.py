"""Assign TIR faces from DSSP strand topology and patch contacts."""
from dataclasses import dataclass
from itertools import combinations, groupby

import numpy as np

from sieve.alphafold_patch_metrics import extract_interface_patches as extract
from sieve.interface.measurements import TIGHT_CONTACT_CUTOFF, heavy_contacts
from sieve.interface.results import Classification, InterfaceLabel
from sieve.interface.traf_topology import dssp_strands
from sieve.interface_description import protein_residues


DOMAINS = frozenset({'TIR'})
ELEMENTS = 'ABCDE'
PAIR_TYPES = {
    frozenset(('BB', 'EE')): ('BE', InterfaceLabel.CANONICAL),
    frozenset(('BC', 'CD')): ('BCD', InterfaceLabel.CANONICAL),
    frozenset(('BC',)): ('BC–BC', InterfaceLabel.VARIANT),
}


@dataclass(frozen=True)
class Topology:
    strands: dict
    alpha_regions: dict

    @property
    def mapped_range(self):
        end = (self.alpha_regions['E'] or self.strands['E'])[-1]
        return range(self.strands['A'][0], end + 1)


def parallel_neighbors(residues, spans):
    coordinates = [np.array([r['CA'].coord for r in residues[start:end + 1]]) for start, end in spans]
    neighbors = {index: set() for index in range(len(spans))}
    for i, j in combinations(neighbors, 2):
        a, b = coordinates[i], coordinates[j]
        if np.dot(a[-1] - a[0], b[-1] - b[0]) <= 0:
            continue
        pairs = np.argwhere(np.linalg.norm(a[:, None] - b[None, :], axis=2) <= 6)
        if any(k < m and l < n for (k, l), (m, n) in combinations(pairs, 2)):
            neighbors[i].add(j)
            neighbors[j].add(i)
    return neighbors


def find_topology(residues, codes, chain):
    """Find a unique parallel B–A–C–D–E sheet, naming strands in sequence order."""
    spans = sorted(dssp_strands(residues, codes, chain))
    neighbors = parallel_neighbors(residues, spans)
    candidates = []
    for a, adjacent in neighbors.items():
        for b, c in ((b, c) for b in adjacent for c in adjacent if a < b < c):
            for d in neighbors[c]:
                if d <= c:
                    continue
                for e in neighbors[d]:
                    if e > d:
                        candidates.append((a, b, c, d, e))
                        if len(candidates) > 1:
                            return None
    if not candidates:
        return None

    selected = [spans[index] for index in candidates[0]]
    numbers = [r.id[1] for r in residues]
    strands = {name: tuple(numbers[start:end + 1]) for name, (start, end) in zip(ELEMENTS, selected)}
    ends = [start for start, _ in selected[1:]] + [len(numbers)]
    regions = {
        name: tuple(n for n in numbers[end + 1:stop] if codes.get((chain, n)) != 'E')
        for name, (_, end), stop in zip(ELEMENTS, selected, ends)
    }
    return Topology(strands, regions)


def face_regions(topology, codes, chain):
    """Separate the BB and CD loops from their neighboring helical regions."""
    alpha = topology.alpha_regions
    b_helical = (n for n in alpha['B'] if codes.get((chain, n)) == 'H')
    b_helices = [tuple(n for _, n in run) for _, run in groupby(
        enumerate(b_helical), key=lambda item: item[1] - item[0],
    )]
    c_helices = [i for i, n in enumerate(alpha['C']) if codes.get((chain, n)) == 'H']
    # A short helix within the BB loop can precede the main αB helix.
    b_start = alpha['B'].index(max(b_helices, key=len)[0]) if b_helices else 0
    c_end = c_helices[-1] + 1 if c_helices else 0
    bb = alpha['B'][:b_start]
    bc_b = alpha['B'][b_start:] if b_helices else ()
    bc_c = alpha['C'][:c_end]
    cd_loop = alpha['C'][c_end:] if c_helices else ()
    faces = {
        'BB': set(bb),
        'EE': set(topology.strands['D'] + topology.strands['E'] + alpha['E']),
        'BC': set(bc_b + bc_c),
        'CD': set(cd_loop + alpha['D']),
    }
    ambiguous = set(alpha['B'] if not b_helices else ()) | set(alpha['C'] if not c_helices else ())
    return faces, ambiguous, set(bc_c)


def describe_face(topology, codes, chain, contacts):
    strands = ','.join(f'{name}={span[0]}-{span[-1]}' for name, span in topology.strands.items())
    counts = ','.join(f'{name}={len(contacts.intersection(region))}'
                      for name, region in topology.alpha_regions.items())
    details = {'candidate face': None, 'tir_strands': strands, 'tir_alpha_contacts': counts}
    if not contacts:
        return {**details, 'face status': 'no tight contacts'}, set()

    faces, ambiguous, bc_anchor = face_regions(topology, codes, chain)
    if contacts & ambiguous or any(codes.get((chain, n), '?') == '?' for n in contacts):
        return {**details, 'face status': 'unresolved contact region'}, set()

    support = {face: contacts & region for face, region in faces.items()}
    count = max(map(len, support.values()))
    if not count:
        if len(contacts) >= 2:
            return {**details, 'candidate face': 'none', 'face status': 'outside named faces'}, contacts
        return {**details, 'face status': 'sparse contact footprint'}, set()

    best = [face for face, residues in support.items() if len(residues) == count]
    if len(best) != 1:
        candidates = ', '.join(f'{face} (partial)' for face in sorted(best))
        return {**details, 'candidate face': candidates, 'face status': 'ambiguous face footprint'}, set()
    face, = best
    if face == 'BC' and not contacts & bc_anchor:
        if count < 2:
            return {**details, 'face status': 'sparse alphaB-only footprint'}, set()
        return {**details, 'candidate face': 'BC (partial)', 'face status': 'alphaB-only footprint'}, support[face]
    if count < 2 or 2 * count <= len(contacts):
        return {**details, 'candidate face': f'{face} (partial)', 'face status': 'partial footprint'}, support[face]
    return {**details, 'candidate face': face, 'face status': 'assigned'}, support[face]


def classify_interface(patch, structure, domains, *, chains):
    if structure is None or structure[3]['status'] != 'assigned':
        status = structure[3].get('reason', structure[3]['status']) if structure else 'structure unavailable'
        return Classification(None, {chain: {'face status': status} for chain in chains}, {})

    model, codes, _, _ = structure
    ordered = (patch['chain 1'], patch['chain 2'])
    residues = [protein_residues(model[chain]) for chain in ordered]
    topologies = [find_topology(chain_residues, codes, chain)
                  for chain, chain_residues in zip(ordered, residues)]
    selections = []
    for side, (chain_residues, topology) in enumerate(zip(residues, topologies), 1):
        selected = {int(n) for n in patch[f'interface residues {side}'].split(',') if n}
        if topology is not None:
            mapped = topology.mapped_range
            selected = {n for n in selected if n in mapped}
        selections.append([r for r in chain_residues if r.id[1] in selected])
    contacts = heavy_contacts(*selections, TIGHT_CONTACT_CUTOFF)
    sides, footprints = {}, []
    for index, (chain, topology) in enumerate(zip(ordered, topologies)):
        if topology is None:
            sides[chain], footprint = {'face status': 'TIR sheet unresolved'}, set()
        else:
            sides[chain], footprint = describe_face(topology, codes, chain, {pair[index] for pair in contacts})
        footprints.append(footprint)

    if not all(footprints):
        return Classification(None, sides, {})
    paired = [(a, b) for a, b in contacts if a in footprints[0] and b in footprints[1]]
    if any(len({pair[i] for pair in paired}) < 2 for i in (0, 1)):
        return Classification(None, sides, {})
    calls = [sides[chain]['candidate face'] for chain in ordered]
    faces = frozenset(call.removesuffix(' (partial)') for call in calls)
    mode, label = PAIR_TYPES.get(faces, (None, InterfaceLabel.ATYPICAL))
    partial = [i for i, call in enumerate(calls) if call.endswith(' (partial)')]
    if label is InterfaceLabel.CANONICAL and partial:
        label = InterfaceLabel.VARIANT
    elif label is InterfaceLabel.VARIANT and partial:
        if len(partial) != 1:
            return Classification(None, sides, {})
        partner = 1 - partial[0]
        partner_contacts = sum(pair[partner] in footprints[partner] for pair in contacts)
        if 2 * len(paired) <= partner_contacts:
            return Classification(None, sides, {})
    return Classification(label, sides, {'tir_mode': mode})
