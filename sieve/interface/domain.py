"""Chemical feasibility for domain–domain interfaces."""
from sieve.interface.results import available_number


def feasibility(patch):
    area = patch.get('total buried surface area')
    carbon_sulfur = patch.get('total C/S contribution percent')
    contacts = patch.get('nonpolar contacts')
    salts = patch.get('salt bridge candidates')
    salt_distance = patch.get('salt bridge candidate heavy-atom distance min')
    if salt_distance is None:
        salt_distance = 100.0
    charge = patch.get('nominal patch charge difference')
    overlaps = patch.get('steric overlap candidates')
    if not all(available_number(value) for value in (
        area, carbon_sulfur, contacts, salts, salt_distance, charge, overlaps,
    )) or area <= 0:
        return None
    if overlaps >= 3:
        return False

    tight_residues = (patch.get('tight-contact residues 1'), patch.get('tight-contact residues 2'))
    if not all(available_number(count) for count in tight_residues):
        return None

    density = 100 * contacts / area
    short_salt = salts >= 1 and salt_distance <= 4
    has_contact_footprint = min(tight_residues) >= 2
    if density <= 0.4 and not has_contact_footprint and not short_salt:
        return False
    lateral = (
        500 <= area < 800 and carbon_sulfur >= 40 and overlaps <= 1
        and ((density > 0.25 and short_salt) or density > 0.70)
    )
    hydrogen_bond_counts = (patch.get('qualified hydrogen-bond residue pairs'),
                            patch.get('hydrogen-bond donor residues'))
    polar_support = has_contact_footprint and all(
        available_number(count) and count >= 3 for count in hydrogen_bond_counts
    )
    cooperative = (
        800 <= area < 1400 and carbon_sulfur >= 40 and overlaps <= 1
        and ((density > 0.45 and short_salt) or density > 0.70 or polar_support)
    )
    zipper = (
        700 <= area < 1200 and carbon_sulfur >= 25 and salts >= 2 and salt_distance <= 3
        and abs(charge) >= 3 and density > 0.2 and overlaps <= 1
    )
    clamp = (
        area >= 1800 and carbon_sulfur >= 45 and density > 0.5 and overlaps <= 2
        and (density > 0.6 or (salts >= 1 and salt_distance <= 3.5))
    )
    hydrophobic = 1000 <= area < 1800 and carbon_sulfur >= 40 and salts >= 0 and overlaps <= 2
    return lateral or cooperative or zipper or clamp or hydrophobic
