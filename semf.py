"""Bethe-Weizsaecker semi-empirical mass formula (SEMF).

Pure domain logic: no Streamlit, no I/O, no hidden state. Every public function is
deterministic — output derives only from its arguments (CODE-14), so the physics can
be tested independently of the UI (CODE-13).

Sign convention
---------------
Binding energy ``BE`` is reported as a **positive** quantity: the energy that must
be supplied to disassemble the nucleus into free nucleons.

    BE(A, Z) = a_V·A
             - a_S·A^(2/3)
             - a_C·Z(Z-1)/A^(1/3)
             - a_A·(A - 2Z)^2/A
             + delta(A, Z)

The Coulomb term uses the ``Z(Z-1)`` form (each proton repels the other Z-1, not
itself). The pairing term ``delta`` is ``+a_P/A^p`` for even-even nuclei, ``0`` for
odd-A, and ``-a_P/A^p`` for odd-odd; the exponent ``p`` belongs to the coefficient
set, since published fits disagree on it (A^-1/2 vs A^-3/4).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

# Below roughly this mass number the liquid-drop picture has no shell structure to
# lean on and the formula is quantitatively wrong (badly so for 4-He). Surfaced by
# the UI rather than silently swallowed (CODE-15).
LIGHT_NUCLEUS_LIMIT = 16


@dataclass(frozen=True)
class Coefficients:
    """One published fit of the five SEMF coefficients, in MeV.

    ``pairing_exponent`` is the ``p`` in ``delta = +/- a_P / A^p``; it is part of the
    fit, not a free choice, because ``a_P`` is only meaningful alongside it.
    """

    name: str
    volume: float
    surface: float
    coulomb: float
    asymmetry: float
    pairing: float
    pairing_exponent: float = 0.5
    source: str = ""


# Published coefficient sets. Each keeps its own pairing convention.
COEFFICIENT_SETS: dict[str, Coefficients] = {
    "Rohlf (1994)": Coefficients(
        name="Rohlf (1994)",
        volume=15.75,
        surface=17.80,
        coulomb=0.711,
        asymmetry=23.70,
        pairing=11.18,
        pairing_exponent=0.5,
        source="Rohlf, *Modern Physics from alpha to Z0*",
    ),
    "Wapstra (1971)": Coefficients(
        name="Wapstra (1971)",
        volume=15.85,
        surface=18.34,
        coulomb=0.71,
        asymmetry=23.21,
        pairing=12.0,
        pairing_exponent=0.5,
        source="Wapstra least-squares fit; the commonly tabulated set",
    ),
    "Krane (1988)": Coefficients(
        name="Krane (1988)",
        volume=15.5,
        surface=16.8,
        coulomb=0.72,
        asymmetry=23.0,
        pairing=34.0,
        pairing_exponent=0.75,
        source="Krane, *Introductory Nuclear Physics* (delta ~ A^-3/4)",
    ),
}

DEFAULT_COEFFICIENTS = COEFFICIENT_SETS["Rohlf (1994)"]


@dataclass(frozen=True)
class BindingEnergy:
    """The five term contributions and their sum, all in MeV.

    Terms carry their sign as they enter ``BE``: ``volume`` is positive,
    ``surface``, ``coulomb`` and ``asymmetry`` are negative (or zero), ``pairing``
    may be either.
    """

    mass_number: int
    atomic_number: int
    volume: float
    surface: float
    coulomb: float
    asymmetry: float
    pairing: float

    @property
    def neutron_number(self) -> int:
        return self.mass_number - self.atomic_number

    @property
    def total(self) -> float:
        """Total binding energy BE, in MeV (positive = bound)."""
        return self.volume + self.surface + self.coulomb + self.asymmetry + self.pairing

    @property
    def per_nucleon(self) -> float:
        """BE/A, in MeV per nucleon."""
        return self.total / self.mass_number

    @property
    def terms(self) -> list[tuple[str, float]]:
        """Term contributions in formula order, for display."""
        return [
            ("Volume", self.volume),
            ("Surface", self.surface),
            ("Coulomb", self.coulomb),
            ("Asymmetry", self.asymmetry),
            ("Pairing", self.pairing),
        ]


def validate(mass_number: int, atomic_number: int) -> None:
    """Raise ``ValueError`` if (A, Z) is not a physically meaningful nuclide.

    Errors are raised, never clamped, so the UI can say what went wrong instead of
    showing a confident-but-wrong number (CODE-15).
    """
    if mass_number != int(mass_number) or atomic_number != int(atomic_number):
        raise ValueError("A and Z must be whole numbers of nucleons.")
    if mass_number < 1:
        raise ValueError(f"A must be at least 1 (got {mass_number}).")
    if atomic_number < 0:
        raise ValueError(f"Z cannot be negative (got {atomic_number}).")
    if atomic_number > mass_number:
        raise ValueError(
            f"Z cannot exceed A: a nucleus with A = {mass_number} holds at most "
            f"{mass_number} protons (got Z = {atomic_number})."
        )


def pairing_term(
    mass_number: int,
    atomic_number: int,
    coefficients: Coefficients = DEFAULT_COEFFICIENTS,
) -> float:
    """The pairing term delta, in MeV: + for even-even, 0 for odd-A, - for odd-odd."""
    validate(mass_number, atomic_number)
    neutron_number = mass_number - atomic_number
    magnitude = coefficients.pairing / mass_number**coefficients.pairing_exponent

    if mass_number % 2 == 1:  # odd A: one unpaired nucleon either way
        return 0.0
    if atomic_number % 2 == 0 and neutron_number % 2 == 0:
        return +magnitude
    return -magnitude


def binding_energy(
    mass_number: int,
    atomic_number: int,
    coefficients: Coefficients = DEFAULT_COEFFICIENTS,
) -> BindingEnergy:
    """Evaluate the SEMF for a nuclide, returning every term separately."""
    validate(mass_number, atomic_number)
    a = float(mass_number)
    z = float(atomic_number)

    return BindingEnergy(
        mass_number=int(mass_number),
        atomic_number=int(atomic_number),
        volume=coefficients.volume * a,
        surface=-coefficients.surface * a ** (2 / 3),
        coulomb=-coefficients.coulomb * z * (z - 1) / a ** (1 / 3),
        asymmetry=-coefficients.asymmetry * (a - 2 * z) ** 2 / a,
        pairing=pairing_term(mass_number, atomic_number, coefficients),
    )


def valley_of_stability_z(
    mass_number: int,
    coefficients: Coefficients = DEFAULT_COEFFICIENTS,
) -> float:
    """The continuous Z that maximises BE at fixed A, ignoring pairing.

    Solves d(BE)/dZ = 0 for the Coulomb and asymmetry terms (the only Z-dependent
    ones that are smooth):

        Z* = A(4·a_A + a_C·A^(-1/3)) / (8·a_A + 2·a_C·A^(2/3))

    Real, not rounded — the integer answer is ``most_stable_z``, which also accounts
    for pairing.
    """
    if mass_number < 1:
        raise ValueError(f"A must be at least 1 (got {mass_number}).")
    a = float(mass_number)
    numerator = a * (4 * coefficients.asymmetry + coefficients.coulomb * a ** (-1 / 3))
    denominator = 8 * coefficients.asymmetry + 2 * coefficients.coulomb * a ** (2 / 3)
    return numerator / denominator


def most_stable_z(
    mass_number: int,
    coefficients: Coefficients = DEFAULT_COEFFICIENTS,
) -> int:
    """The integer Z with the largest binding energy at this A.

    Rounding ``valley_of_stability_z`` is not enough: the pairing term is a step
    function of Z's parity and routinely shifts the optimum by one (for A = 56 it is
    what picks even-even Z = 26 over the smooth estimate of 25.3). So the smooth
    estimate only seeds a short exhaustive scan of the full formula.
    """
    if mass_number < 1:
        raise ValueError(f"A must be at least 1 (got {mass_number}).")

    estimate = valley_of_stability_z(mass_number, coefficients)
    low = max(0, math.floor(estimate) - 3)
    high = min(mass_number, math.ceil(estimate) + 3)
    candidates = range(low, high + 1)

    return max(
        candidates,
        key=lambda z: binding_energy(mass_number, z, coefficients).total,
    )


def stability_curve(
    max_mass_number: int = 260,
    coefficients: Coefficients = DEFAULT_COEFFICIENTS,
) -> list[tuple[int, int, float]]:
    """``(A, most stable Z, BE/A)`` along the valley of stability, for plotting.

    Starts at A = 2; A = 1 has no binding energy to speak of and would anchor the
    y-axis at a meaningless zero.
    """
    curve = []
    for mass_number in range(2, max_mass_number + 1):
        z = most_stable_z(mass_number, coefficients)
        curve.append(
            (mass_number, z, binding_energy(mass_number, z, coefficients).per_nucleon)
        )
    return curve
