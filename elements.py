"""Element symbols by proton number, for nuclide labels like 56-Fe.

Presentation-only lookup — the SEMF itself never needs it.
"""

from __future__ import annotations

SYMBOLS: tuple[str, ...] = (
    "n",  # Z = 0, a bare neutron drop
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds",
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
)

_SUPERSCRIPTS = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def symbol(atomic_number: int) -> str:
    """Element symbol for Z, or ``Z=<n>`` past the named elements."""
    if 0 <= atomic_number < len(SYMBOLS):
        return SYMBOLS[atomic_number]
    return f"Z={atomic_number}"


def nuclide_label(mass_number: int, atomic_number: int) -> str:
    """A nuclide in superscript notation, e.g. ``⁵⁶Fe``."""
    return f"{str(mass_number).translate(_SUPERSCRIPTS)}{symbol(atomic_number)}"
