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
    ca_distance = patch.get('contact distance min')
    if not all(available_number(value) for value in (
        area, carbon_sulfur, contacts, salts, salt_distance, charge, overlaps, ca_distance,
    )) or area <= 0:
        return None

    density = 100 * contacts / area
    hovering = (density <= 0.4 and ca_distance > 4.5 and salt_distance > 4) or overlaps >= 3
    short_salt = salts >= 1 and salt_distance <= 4
    lateral = (
        500 <= area < 800 and carbon_sulfur >= 40 and overlaps <= 1
        and ((density > 0.25 and short_salt) or density > 0.70)
    )
    cooperative = (
        800 <= area < 1400 and carbon_sulfur >= 40 and overlaps <= 1
        and ((density > 0.45 and short_salt) or density > 0.70)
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
    return not hovering and (lateral or cooperative or zipper or clamp or hydrophobic)
