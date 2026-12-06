"""Assign the TRAF6-like RING–Ubc13 footprint using DSSP and patch contacts."""
from dataclasses import dataclass

from sieve.alphafold_patch_metrics import extract_interface_patches as extract
from sieve.interface.measurements import TIGHT_CONTACT_CUTOFF, heavy_contacts
from sieve.interface.results import Classification, InterfaceLabel
from sieve.interface.traf_topology import dssp_strands, strand_neighbors
from sieve.interface_description import protein_residues


RING_DOMAINS = frozenset({'RING'})
UBC_DOMAINS = frozenset({'Ubc13'})
SIDE_FIELDS = ('face status', 'ring_ubc_spans', 'ring_ubc_contacts')


@dataclass(frozen=True)
class RingCore:
    loop: range
    beta1: range
    beta2: range
    alpha: range
    beta3: range | None


def ubc_alpha1(residues, codes, segments, chain):
    """Find the unique DSSP α helix before the first strand of full-length Ubc13."""
    elements = [segment for segment in segments if segment['chain'] == chain]
    beta = next((segment for segment in elements if segment['code'] == 'E'), None)
    if beta is None or not residues:
        return None
    prefix = range(residues[0].id[1], beta['start'])
    if any(codes.get((chain, number), '?') == '?' for number in prefix):
        return None
    helices = [segment for segment in elements if segment['code'] == 'H' and segment['end'] in prefix]
    if len(helices) == 1:
        helix, = helices
        return range(helix['start'], helix['end'] + 1)
    return None


def ring_core(residues, codes, segments, chain):
    """Find a unique CxxC–β–β–α core with optional downstream sheet support."""
    strands = sorted(dssp_strands(residues, codes, chain))
    neighbors = strand_neighbors(residues, strands)
    numbers = [residue.id[1] for residue in residues]
    cysteines = {residue.id[1] for residue in residues if residue.resname == 'CYS'}
    helices = [segment for segment in segments if segment['chain'] == chain and segment['code'] == 'H']
    candidates = []
    for index, (first, second) in enumerate(zip(strands, strands[1:])):
        if index + 1 not in neighbors[index]:
            continue
        beta1, beta2 = (range(numbers[start], numbers[end] + 1) for start, end in (first, second))
        # The first zinc loop ends at β1 and starts one residue before its CxxC pair.
        starts = [number - 1 for number in range(beta1.start - 9, beta1.start - 3)
                  if number in cysteines and number + 3 in cysteines]
        if len(starts) != 1:
            continue
        loop = range(starts[0], beta1.start)
        helix = next((segment for segment in helices if segment['start'] >= beta2.stop), None)
        if helix is None or helix['start'] - beta2.stop > 4 or helix['end'] - helix['start'] < 4:
            continue
        alpha = range(helix['start'], helix['end'] + 1)
        if any(codes.get((chain, number), '?') == '?' for number in range(loop.start, alpha.stop)):
            continue
        after = sorted(j for j in neighbors[index] | neighbors[index + 1]
                       if numbers[strands[j][0]] >= alpha.stop)
        beta3 = None
        if after:
            start, end = strands[after[0]]
            beta3 = range(numbers[start], numbers[end] + 1)
        candidates.append(RingCore(loop, beta1, beta2, alpha, beta3))
    return candidates[0] if len(candidates) == 1 else None


def describe_spans(**spans):
    return ','.join(f'{name}={span.start}-{span.stop - 1}' for name, span in spans.items() if span)


def classify_interface(patch, structure, domains, *, chains):
    if structure is None or structure[3]['status'] != 'assigned':
        status = structure[3].get('reason', structure[3]['status']) if structure else 'structure unavailable'
        return Classification(None, {chain: {'face status': status} for chain in chains}, {})

    ring, ubc = chains
    model, codes, segments, _ = structure
    residues = {chain: protein_residues(model[chain]) for chain in chains}
    alpha1 = ubc_alpha1(residues[ubc], codes, segments, ubc)
    core = ring_core(residues[ring], codes, segments, ring)
    sides = {ring: {'face status': 'RING core unresolved'}, ubc: {'face status': 'Ubc alpha1 unresolved'}}
    if alpha1 is not None:
        sides[ubc]['ring_ubc_spans'] = describe_spans(alpha1=alpha1)
    if core is not None:
        sides[ring]['ring_ubc_spans'] = describe_spans(
            loop1=core.loop, beta1=core.beta1, beta2=core.beta2, alpha=core.alpha, beta3=core.beta3,
        )

    selections = {}
    for side in (1, 2):
        chain = patch[f'chain {side}']
        selected = {int(number) for number in patch[f'interface residues {side}'].split(',') if number}
        selections[chain] = [residue for residue in residues[chain] if residue.id[1] in selected]
    contacts = heavy_contacts(selections[ring], selections[ubc], TIGHT_CONTACT_CUTOFF)
    if not contacts:
        for side in sides.values():
            side['face status'] = 'no tight contacts'
        return Classification(None, sides, {})
    if alpha1 is None:
        if core is not None:
            sides[ring]['face status'] = 'Ubc alpha1 required for footprint'
        return Classification(None, sides, {})

    alpha1_contacts = {j for _, j in contacts if j in alpha1}
    ubc_side = sides[ubc]
    ubc_side['ring_ubc_contacts'] = f'alpha1={len(alpha1_contacts)}'
    if len(alpha1_contacts) >= 2:
        ubc_side.update({'candidate face': 'Ubc alpha1', 'face status': 'assigned'})
    else:
        ubc_side['face status'] = 'sparse Ubc alpha1 contacts' if alpha1_contacts else 'outside Ubc alpha1'

    ring_face = False
    if core is not None:
        loop_pairs = [(i, j) for i, j in contacts if i in core.loop and j in alpha1]
        loop_count = len({i for i, _ in loop_pairs})
        loop_alpha1_count = len({j for _, j in loop_pairs})
        helix_count = len({i for i, j in contacts if i in core.alpha and j not in alpha1})
        ring_face = min(loop_count, loop_alpha1_count, helix_count) >= 2
        sides[ring].update({
            'face status': 'assigned' if ring_face else 'insufficient RING footprint',
            'ring_ubc_contacts': f'loop1={loop_count},alpha1_to_loop1={loop_alpha1_count},alpha={helix_count}',
        })
        if ring_face:
            sides[ring]['candidate face'] = 'RING loop 1 + central alpha'

    label = None
    if len(alpha1_contacts) >= 2:
        label = InterfaceLabel.CANONICAL if ring_face else InterfaceLabel.VARIANT
    elif not alpha1_contacts and all(len({pair[i] for pair in contacts}) >= 2 for i in (0, 1)):
        label = InterfaceLabel.ATYPICAL
    return Classification(label, sides, {})
