"""Classify a single ubiquitin footprint on the faces of a TAB2/3-like NZF."""

from functools import cache
from importlib.resources import files
import json

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB.ic_data import residue_atom_bond_state

from sieve.alphafold_patch_metrics import extract_patch_metrics
from sieve.alphafold_pdockq2 import parse_model
from sieve.alphafold_pdockq2_patches import Options
from sieve.interface import domain
from sieve.interface.measurements import TIGHT_CONTACT_CUTOFF, heavy_contacts, selected_confidence
from sieve.interface.results import Classification, Evaluation, InterfaceLabel
from sieve.interface_description import protein_residues
from sieve.patch_description_summary import residue_ranges


NZF_DOMAINS = frozenset({'TAB2_NZF'})
UB_DOMAINS = frozenset({'mono_Ub'})
NZF_SEQUENCE = 'WNCTACTFLNHPALIRCEQC'
UB_SEQUENCE = 'MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG'
NZF_CORE = range(668, 688)
UB_CORE = range(1, 73)  # Exclude the flexible ubiquitin C-terminal tail.
ZINC_POSITIONS = (670, 673, 684, 687)
# Each group needs a contact. The proximal groups allow alternate pairs.
FACE_ANCHORS = {
    'distal': (((674, 44),), ((675, 44),)),
    'proximal': (((678, 44), (681, 44)), ((685, 46), (685, 47))),
}
DISCOVERY_CUTOFF = 10.0
SCORING_CUTOFF = 8.0
RELAXED_CONTACT_CUTOFF = 5.5
MIN_CONTACT_RECALL = 0.5
RULE_ID = 'faces-v2'

COLUMNS = (
    'monoub_nzf_rule', 'monoub_nzf_reference', 'monoub_nzf_anchor_distances', 'monoub_nzf_core_contacts',
    'monoub_nzf_matched_contacts', 'monoub_nzf_missing_contacts',
    'monoub_nzf_flanking_contacts', 'monoub_nzf_contact_recall', 'monoub_nzf_distal_recall',
    'monoub_nzf_proximal_recall', 'monoub_nzf_chemistry_ca_min',
)
SIDE_FIELDS = ('face status', 'monoub_nzf_span', 'monoub_nzf_secondary')
SCORE_FIELDS = (
    'pDockQ2 max', 'pDockQ2 1 to 2', 'pDockQ2 2 to 1',
    'normalized PAE 1 to 2', 'normalized PAE 2 to 1', 'interface pLDDT 1', 'interface pLDDT 2',
    'region mean pLDDT 1', 'region mean pLDDT 2',
)


@cache
def reference_data():
    path = files('sieve.interface').joinpath('monoub_nzf_reference.json')
    data = json.loads(path.read_text())
    return ','.join(data['references']), {face: tuple(map(tuple, data[face])) for face in FACE_ANCHORS}


@cache
def domain_aligner():
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -1
    # Allow the annotated domain to be embedded within a longer chain.
    if hasattr(type(aligner), 'end_insertion_score'):
        aligner.end_insertion_score = 0
    else:
        aligner.target_end_gap_score = 0
    return aligner


def mapped_residues(chain, reference, start, required, identity):
    residues = protein_residues(chain)
    if not residues:
        return None, 'unresolved domain mapping'
    sequence = ''.join(protein_letters_3to1.get(r.resname, 'X') for r in residues)
    alignments = iter(domain_aligner().align(reference, sequence))

    def placement(alignment):
        return tuple((start + int(i), int(j)) for i, j in zip(*alignment.indices)
                     if i >= 0 and j >= 0)

    best = placement(next(alignments))
    if sum(reference[i - start] == sequence[j] for i, j in best) < identity * len(reference):
        return None, 'unresolved domain mapping'
    for alternative in alignments:
        if placement(alternative) != best:
            return None, 'ambiguous domain mapping'
    mapping = {i: residues[j] for i, j in best}
    first = min(required)
    if first not in mapping or not all(
        i in mapping and mapping[i].id[1] - mapping[first].id[1] == i - first for i in required
    ):
        return None, 'incomplete domain coordinates'
    return mapping, None


def map_domains(model, chains):
    nzf, ub = chains
    maps = {}
    status = {}
    maps[nzf], status[nzf] = mapped_residues(model[nzf], NZF_SEQUENCE, NZF_CORE.start, NZF_CORE, 0.40)
    if maps[nzf] and any(maps[nzf][i].resname != 'CYS' for i in ZINC_POSITIONS):
        maps[nzf], status[nzf] = None, 'NZF cysteine motif unresolved'
    maps[ub], status[ub] = mapped_residues(model[ub], UB_SEQUENCE, 1, UB_CORE, 0.85)
    if maps[ub] and len(maps[ub]) < len(protein_residues(model[ub])) - 1:
        maps[ub], status[ub] = None, 'mono_Ub chain contains additional residues'
    return maps, status


def patch_selections(row):
    return {row[f'chain {i}']: {int(n) for n in row[f'interface residues {i}'].split(',') if n}
            for i in (1, 2)}


def anchor_atoms_present(residue):
    code = protein_letters_3to1.get(residue.resname, 'X')
    if code == 'X':
        return False
    atoms = {'N', 'CA', 'C', 'O'} if code == 'G' else {'N', 'CA', 'C', 'O', 'CB'}
    atoms.update(residue_atom_bond_state.get(code, {}))
    return all(atom in residue for atom in atoms)


def contact_text(contacts):
    return ','.join(f'{i}/{j}={distance:.2f}' for (i, j), distance in sorted(contacts.items())) or None


def anchor_distances(nzf, ub, pairs):
    distances = {}
    for i, j in pairs:
        first, second = nzf[i], ub[j]
        if anchor_atoms_present(first) and anchor_atoms_present(second):
            distances[i, j] = min(float(a - b) for a in first for b in second
                                  if a.element not in ('H', 'D') and b.element not in ('H', 'D'))
    return distances


def face_call(core, flanking, recall, anchors, missing):
    tight = {face: [any(anchors.get(pair, float('inf')) <= TIGHT_CONTACT_CUTOFF for pair in group)
                    for group in groups] for face, groups in FACE_ANCHORS.items()}
    matches = [face for face in FACE_ANCHORS if all(tight[face]) and recall[face] >= MIN_CONTACT_RECALL]
    if not core:
        return None, None, 'outside NZF core' if flanking else 'no tight contacts'
    if len(matches) > 1:
        return None, None, 'ambiguous face footprint'
    if matches:
        face, = matches
        if face == 'distal':
            return InterfaceLabel.CANONICAL, face, 'assigned'
        return InterfaceLabel.VARIANT, face, 'assigned'

    if (recall['distal'] >= MIN_CONTACT_RECALL and any(tight['distal'])
            and all(anchors.get(group[0], float('inf')) <= RELAXED_CONTACT_CUTOFF
                    for group in FACE_ANCHORS['distal'])):
        return InterfaceLabel.VARIANT, 'distal', 'partial footprint'
    if missing:
        return None, None, 'missing anchor atoms'
    substantial = len(core) >= 5 and all(len({p[i] for p in core}) >= 3 for i in (0, 1))
    if substantial and not any(any(groups) for groups in tight.values()) and max(recall.values()) < 0.25:
        return InterfaceLabel.ATYPICAL, None, 'outside known faces'
    if any(recall.values()) or any(any(groups) for groups in tight.values()):
        return None, None, 'sparse face footprint'
    return None, None, 'sparse contact footprint'


def classify_interface(patch, structure, domains, *, chains):
    nzf, ub = chains
    sides = {chain: {'face status': 'structure unavailable'} for chain in chains}
    settings = {'monoub_nzf_rule': RULE_ID}
    if structure is None:
        return Classification(None, sides, settings)

    model, codes, _, _ = structure
    mapped, status = map_domains(model, chains)
    for chain in chains:
        mapping = mapped[chain]
        sides[chain]['face status'] = status[chain] or 'partner domain unresolved'
        if mapping:
            numbers = [residue.id[1] for residue in mapping.values()]
            sides[chain]['monoub_nzf_span'] = residue_ranges(numbers)
            sides[chain]['monoub_nzf_secondary'] = ''.join(codes.get((chain, n), '?') for n in numbers)
    if not all(mapped.values()):
        return Classification(None, sides, settings)

    selections = patch_selections(patch)
    reverse = [{residue.id[1]: i for i, residue in mapped[c].items()} for c in chains]
    contacts = heavy_contacts(
        *[[r for r in protein_residues(model[c]) if r.id[1] in selections[c]] for c in chains],
        TIGHT_CONTACT_CUTOFF,
    )
    core = {(reverse[0][i], reverse[1][j]): d for (i, j), d in contacts.items()
            if i in reverse[0] and j in reverse[1]}
    flanking = {(i, j): d for (i, j), d in contacts.items()
                if i not in reverse[0] or j not in reverse[1]}

    reference, recurrent = reference_data()
    matched = {face: {pair: core[pair] for pair in pairs if pair in core} for face, pairs in recurrent.items()}
    recall = {face: len(matched[face]) / len(pairs) for face, pairs in recurrent.items()}
    nzf_residues, ub_residues = mapped[nzf], mapped[ub]
    pairs = {pair for groups in FACE_ANCHORS.values() for group in groups for pair in group}
    anchors = anchor_distances(nzf_residues, ub_residues, pairs)
    in_patch = {pair: distance for pair, distance in anchors.items()
                if nzf_residues[pair[0]].id[1] in selections[nzf]
                and ub_residues[pair[1]].id[1] in selections[ub]}
    label, face, reason = face_call(core, flanking, recall, in_patch, pairs - anchors.keys())
    audited = face or max(recall, key=recall.get)
    settings.update(monoub_nzf_reference=reference, monoub_nzf_anchor_distances=contact_text(anchors),
                    monoub_nzf_core_contacts=contact_text(core),
                    monoub_nzf_matched_contacts=contact_text(matched[audited]),
                    monoub_nzf_missing_contacts=','.join(f'{a}/{b}' for a, b in recurrent[audited]
                                                         if (a, b) not in matched[audited]) or None,
                    monoub_nzf_flanking_contacts=contact_text(flanking),
                    monoub_nzf_contact_recall=recall[audited], monoub_nzf_distal_recall=recall['distal'],
                    monoub_nzf_proximal_recall=recall['proximal'])
    for side in sides.values():
        side['face status'] = reason
    if face:
        sides[nzf]['candidate face'] = f'NZF {face}'
        sides[ub]['candidate face'] = f'Ub Ile44 patch ({face}-like)'
    elif label == InterfaceLabel.ATYPICAL:
        for side in sides.values():
            side['candidate face'] = 'none'
    return Classification(label, sides, settings)


def score_patch(row, descriptions, mapped, parsed):
    chains = row['chain 1'], row['chain 2']
    patch = {**row, **dict.fromkeys(SCORE_FIELDS), 'pDockQ2 distance cutoff': SCORING_CUTOFF,
             'pDockQ2 contact count': 0, 'tight-contact cutoff': TIGHT_CONTACT_CUTOFF}
    if not all(mapped.values()):
        return patch
    graph = patch_selections(row)
    selections = [[r for r in mapped[c].values() if r.id[1] in graph[c]] for c in chains]
    scope = {c: {r.id[1] for r in residues} for c, residues in zip(chains, selections)}
    if not all(scope.values()):
        return patch
    patch.update(selected_confidence(chains, tuple(scope[c] for c in chains), parsed,
                                     cutoff=SCORING_CUTOFF))
    chemistry_row = {**row, **{f'interface residues {i}': ','.join(map(str, sorted(scope[c])))
                             for i, c in enumerate(chains, 1)}}
    tight = heavy_contacts(*selections, TIGHT_CONTACT_CUTOFF)
    metrics = descriptions.describe(chemistry_row, context=scope, tight_contacts=tight,
                                    full_chain_context=True)['metrics']
    patch.update(metrics)
    nearest = min(float(first['CA'] - second['CA']) for first in selections[0] for second in selections[1])
    patch['monoub_nzf_chemistry_ca_min'] = nearest
    patch['_monoub_nzf_feasibility'] = domain.feasibility({**metrics, 'contact distance min': nearest})
    return patch


def feasibility(patch):
    return patch.get('_monoub_nzf_feasibility')


def extract(locator, chains, *, record, seeds, model_scores, dssp):
    result = extract_patch_metrics(
        locator, options=Options(cutoff=DISCOVERY_CUTOFF), chains=chains,
        model_records=[record], model_seeds=seeds, model_scores=model_scores, dssp=dssp,
    )
    parsed = parse_model(record[2], record[3])
    source, model_number = record[:2]
    model_key = (source, '' if model_number is None else model_number)
    mapped, _ = map_domains(result.descriptions.models[model_key][0], chains)
    rows = []
    for row in result.rows:
        if row['scope'] != 'patch' or row['status'] != 'leaf':
            continue
        patch = score_patch(row, result.descriptions, mapped, parsed)
        patch.update(sequence_id=result.sequence_ids[source], fold_id=result.fold_ids[source],
                     **result.model_scores.get(model_key, {}))
        rows.append(patch)
    return Evaluation(rows, result.fold_ids, result.sequence_ids, result.descriptions.models)
