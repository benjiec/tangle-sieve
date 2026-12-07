"""Select one interface profile for a pair of annotated chains."""
from collections.abc import Callable
from dataclasses import dataclass

from sieve.interface import coiled_coil, death, domain, monoub_nzf, ring_ubc, tir, traf_slim
from sieve.interface.measurements import pdockq2_confidence


@dataclass(frozen=True)
class InterfaceProfile:
    name: str
    domains_a: frozenset[str]
    domains_b: frozenset[str]
    extract: Callable
    confidence: Callable
    feasibility: Callable
    classify: Callable
    columns: tuple[str, ...] = ()
    side_fields: tuple[str, ...] = ()


DEATH_DOMAINS = frozenset(death.RULES)
INTERFACES = (
    InterfaceProfile('death', DEATH_DOMAINS, DEATH_DOMAINS, death.extract,
                     pdockq2_confidence, domain.feasibility, death.classify_interface,
                     ('rules_id', 'merge kinked helices', 'kink connector length', 'kink angle'),
                     ('face status',)),
    InterfaceProfile('traf_slim', traf_slim.TRAF_DOMAINS, traf_slim.MOTIF_DOMAINS,
                     traf_slim.extract, pdockq2_confidence, traf_slim.feasibility,
                     traf_slim.classify_interface, traf_slim.COLUMNS),
    InterfaceProfile('tir', tir.DOMAINS, tir.DOMAINS, tir.extract,
                     pdockq2_confidence, domain.feasibility, tir.classify_interface,
                     ('tir_mode',), ('face status', 'tir_strands', 'tir_alpha_contacts')),
    InterfaceProfile('ring_ubc', ring_ubc.RING_DOMAINS, ring_ubc.UBC_DOMAINS, ring_ubc.extract,
                     pdockq2_confidence, domain.feasibility, ring_ubc.classify_interface,
                     side_fields=ring_ubc.SIDE_FIELDS),
    InterfaceProfile('monoub_nzf', monoub_nzf.NZF_DOMAINS, monoub_nzf.UB_DOMAINS, monoub_nzf.extract,
                     pdockq2_confidence, monoub_nzf.feasibility, monoub_nzf.classify_interface,
                     monoub_nzf.COLUMNS, monoub_nzf.SIDE_FIELDS),
    InterfaceProfile('loop_linked_coiled_coil', coiled_coil.DOMAINS, coiled_coil.DOMAINS, coiled_coil.extract,
                     pdockq2_confidence, coiled_coil.feasibility, coiled_coil.classify_interface,
                     side_fields=('face status',)),
)


def resolve(chains, domains, profiles=INTERFACES, *, allow_unmatched=False):
    left, right = chains
    a, b = domains[left], domains[right]
    matches = []
    for profile in profiles:
        if a in profile.domains_a and b in profile.domains_b:
            matches.append((profile, chains))
        elif b in profile.domains_a and a in profile.domains_b:
            matches.append((profile, (right, left)))
    pair = f'{left}:{a}, {right}:{b}'
    if not matches:
        known = {domain for profile in profiles for domain in profile.domains_a | profile.domains_b}
        if allow_unmatched and {a, b} <= known:
            return None
        raise ValueError(f'unsupported interface domains ({pair})')
    if len(matches) > 1:
        names = ', '.join(profile.name for profile, _ in matches)
        raise ValueError(f'ambiguous interface domains ({pair}): {names}')
    return matches[0]
