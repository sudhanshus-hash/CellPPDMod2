"""
Physicochemical properties for the result table.

These are display-only columns -- the model does not use them, so an error
here cannot change a prediction.

Four of the ten are computed from first principles and are safe to trust:
molecular weight, net charge, isoelectric point, hydropathicity.

The other six depend on a specific published residue scale. Your group's
existing code already has those tables; drop them into SCALES below and the
columns start working. Until then they report null and the results page
shows a dash, which is honest rather than wrong.
"""

# --- residue data -----------------------------------------------------------

MONO_MASS = {  # average residue masses, daltons
    "A": 71.0788,  "C": 103.1388, "D": 115.0886, "E": 129.1155, "F": 147.1766,
    "G": 57.0519,  "H": 137.1411, "I": 113.1594, "K": 128.1741, "L": 113.1594,
    "M": 131.1926, "N": 114.1038, "P": 97.1167,  "Q": 128.1307, "R": 156.1875,
    "S": 87.0782,  "T": 101.1051, "V": 99.1326,  "W": 186.2132, "Y": 163.1760,
}
WATER = 18.0153

KYTE_DOOLITTLE = {  # hydropathy index
    "A": 1.8,  "C": 2.5,  "D": -3.5, "E": -3.5, "F": 2.8,
    "G": -0.4, "H": -3.2, "I": 4.5,  "K": -3.9, "L": 3.8,
    "M": 1.9,  "N": -3.5, "P": -1.6, "Q": -3.5, "R": -4.5,
    "S": -0.8, "T": -0.7, "V": 4.2,  "W": -0.9, "Y": -1.3,
}

PKA_SIDE = {"C": 8.5, "D": 3.9, "E": 4.3, "H": 6.0, "K": 10.5, "R": 12.5, "Y": 10.1}
PKA_NTERM, PKA_CTERM = 9.6, 2.3
POSITIVE = ("K", "R", "H")
NEGATIVE = ("D", "E", "C", "Y")

# --- fill these in from your existing property tables -----------------------
SCALES = {
    "hydrophobicity": {},    # e.g. Eisenberg consensus
    "hydrophilicity": {},    # e.g. Hopp-Woods
    "sterichinderance": {},
    "sidebulk": {},
    "amphipathicity": {},
    "nethydrogen": {},
}


# --- helpers ----------------------------------------------------------------

def _charge_at(seq, ph):
    charge = 1.0 / (1.0 + 10 ** (ph - PKA_NTERM))
    charge -= 1.0 / (1.0 + 10 ** (PKA_CTERM - ph))
    for residue in seq:
        pka = PKA_SIDE.get(residue)
        if pka is None:
            continue
        if residue in POSITIVE:
            charge += 1.0 / (1.0 + 10 ** (ph - pka))
        else:
            charge -= 1.0 / (1.0 + 10 ** (pka - ph))
    return charge


def _mean_scale(seq, table):
    usable = [table[r] for r in seq if r in table]
    return round(sum(usable) / len(usable), 3) if usable else None


# --- individual properties --------------------------------------------------

def molecular_weight(seq):
    known = [MONO_MASS[r] for r in seq if r in MONO_MASS]
    return round(sum(known) + WATER, 2) if known else None


def charge(seq):
    return round(_charge_at(seq, 7.0), 2)


def pi(seq):
    low, high = 0.0, 14.0
    for _ in range(100):
        mid = (low + high) / 2
        if _charge_at(seq, mid) > 0:
            low = mid
        else:
            high = mid
    return round((low + high) / 2, 2)


def hydropathicity(seq):
    return _mean_scale(seq, KYTE_DOOLITTLE)


# --- dispatch ---------------------------------------------------------------

COMPUTED = {
    "molecularweight": ("Molecular weight", molecular_weight),
    "charge":          ("Charge", charge),
    "pi":              ("pI", pi),
    "hydropathicity":  ("Hydropathicity", hydropathicity),
}

SCALE_BASED = {
    "hydrophobicity":   "Hydrophobicity",
    "hydrophilicity":   "Hydrophilicity",
    "sterichinderance": "Steric hinderance",
    "sidebulk":         "Side bulk",
    "amphipathicity":   "Amphipathicity",
    "nethydrogen":      "Net hydrogen",
}


def compute(seq, wanted):
    """Returns {key: {"label": str, "value": number or None}}."""
    out = {}
    for key in wanted:
        key = key.lower().replace(" ", "").replace("_", "")
        if key in COMPUTED:
            label, fn = COMPUTED[key]
            out[key] = {"label": label, "value": fn(seq)}
        elif key in SCALE_BASED:
            table = SCALES.get(key) or {}
            out[key] = {"label": SCALE_BASED[key],
                        "value": _mean_scale(seq, table) if table else None}
    return out
