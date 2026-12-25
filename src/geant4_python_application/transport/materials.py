"""Material definitions."""

from __future__ import annotations

import re
from typing import Mapping, Sequence

import numpy as np

from geant4_python_application.transport import _checks
from geant4_python_application.transport._isotopes import ISOTOPES, MASSES, SYMBOLS

AVOGADRO = 0.602214076  # atoms per mole, in units of 1/(barn cm) per mol/cm3


def split_name(name: str) -> tuple[str, int | None]:
    """'U235' -> ('U', 235); 'Pb' and 'Pb0' -> ('Pb', None)."""
    match = re.fullmatch(r"([A-Z][a-z]?)(\d+)?(_m\d+)?", name)
    if match is None or match[1] not in SYMBOLS:
        msg = f"'{name}' is not an element or nuclide name"
        raise ValueError(msg)
    return match[1], int(match[2] or 0) or None


def atomic_mass(name: str) -> float:
    """Atomic mass in u; natural composition for an element."""
    symbol, number = split_name(name)
    isotopes = ISOTOPES.get(symbol, ())
    if number is None:
        if not isotopes:
            msg = f"{symbol} has no natural isotopes; name a nuclide"
            raise ValueError(msg)
        return sum(f * m for _, f, m in isotopes) / sum(f for _, f, _ in isotopes)
    for a, _, mass in isotopes:
        if a == number:
            return mass
    # nuclear binding changes masses by less than 0.1% of the mass number
    return MASSES.get(name, float(number))


class Material:
    """A mixture of elements and nuclides.

    ``composition`` maps names such as ``"Pb"`` or ``"U235"`` to relative amounts,
    by number of atoms or, with ``basis="weight"``, by mass. ``density`` is in
    g/cm3; ``thermal`` lists thermal scattering tables for neutrons, for example
    ``["c_H_in_H2O"]``. ``temperature`` (K) selects the closest neutron data.
    """

    def __init__(
        self,
        name: str,
        composition: Mapping[str, float],
        density: float,
        *,
        basis: str = "atom",
        thermal: Sequence[str] = (),
        temperature: float = 293.6,
    ):
        if basis not in ("atom", "weight"):
            msg = "basis must be 'atom' or 'weight'"
            raise ValueError(msg)
        if not composition:
            msg = "the composition is empty"
            raise ValueError(msg)
        for amount in composition.values():
            _checks.positive(amount, "amounts in a composition")
        if isinstance(thermal, str):
            msg = "thermal is a list of names, such as ['c_H_in_H2O']"
            raise TypeError(msg)
        self.name, self.density = name, density
        self.thermal = tuple(thermal)
        self.temperature = _checks.positive(temperature, "temperature")
        masses = {n: atomic_mass(n) for n in composition}
        moles = {
            n: x / masses[n] if basis == "weight" else x for n, x in composition.items()
        }
        grams = sum(moles[n] * masses[n] for n in moles)
        self._per_density = {n: x * AVOGADRO / grams for n, x in moles.items()}

    @property
    def density(self) -> float:
        """Mass density in g/cm3."""
        return self._density

    @density.setter
    def density(self, value: float) -> None:
        self._density = _checks.positive(value, "density")

    @property
    def atom_densities(self) -> dict[str, float]:
        """Atoms per barn cm by element or nuclide, as given."""
        return {n: x * self.density for n, x in self._per_density.items()}

    def __repr__(self) -> str:
        return f"Material({self.name!r}, {self.density} g/cm3)"

    def elements(self) -> dict[str, float]:
        """Atom densities by chemical element."""
        out: dict[str, float] = {}
        for name, density in self.atom_densities.items():
            symbol = split_name(name)[0]
            out[symbol] = out.get(symbol, 0.0) + density
        return out

    def nuclides(self) -> dict[str, float]:
        """Atom densities by nuclide, expanding elements to natural isotopes."""
        out: dict[str, float] = {}
        for name, density in self.atom_densities.items():
            symbol, number = split_name(name)
            if number is not None:
                out[name] = out.get(name, 0.0) + density
                continue
            total = sum(f for _, f, _ in ISOTOPES[symbol])
            for a, fraction, _ in ISOTOPES[symbol]:
                key = f"{symbol}{a}"
                out[key] = out.get(key, 0.0) + density * fraction / total
        return out


class MultigroupMaterial:
    """Macroscopic cross sections (1/cm) in energy groups, fastest first.

    ``scatter[g][h]`` is scattering from group ``g`` to ``h``; ``mean_cosine`` its
    mean scattering cosine, for linearly anisotropic scattering (between -1/3 and
    1/3, where the angular density stays positive). Absorption is the difference of
    ``total`` and the scattering sum.
    """

    def __init__(
        self,
        name: str,
        total,
        scatter,
        *,
        fission=0.0,
        nu=0.0,
        chi=None,
        mean_cosine=None,
    ):
        self.name = name
        self.total = np.atleast_1d(np.asarray(total, dtype=float))
        g = len(self.total)
        self.scatter = np.asarray(scatter, dtype=float).reshape(g, g)
        self.fission = np.broadcast_to(np.asarray(fission, dtype=float), (g,)).copy()
        self.nu_fission = self.fission * np.asarray(nu, dtype=float)
        self.chi = np.zeros(g) if chi is None else np.asarray(chi, dtype=float)
        if chi is None:
            self.chi[0] = 1.0
        if self.chi.shape != (g,) or (self.chi < 0).any() or not self.chi.sum() > 0:
            msg = "chi needs one non-negative value per group"
            raise ValueError(msg)
        for x in (self.total, self.scatter, self.nu_fission, self.chi):
            if not np.isfinite(x).all() or x.min() < 0:
                msg = "cross sections, nu and chi must not be negative"
                raise ValueError(msg)
        self.mean_cosine = None
        if mean_cosine is not None:
            self.mean_cosine = np.broadcast_to(
                np.asarray(mean_cosine, dtype=float), (g, g)
            ).copy()
            if not np.abs(self.mean_cosine).max() <= 1 / 3 + 1e-12:
                msg = "|mean_cosine| must not exceed 1/3"
                raise ValueError(msg)
        excess = self.scatter.sum(axis=1) + self.fission - self.total
        if self.fission.min() < 0 or (excess > 1e-9 * self.total).any():
            msg = "cross sections must be non-negative and add up to total"
            raise ValueError(msg)

    @property
    def capture(self) -> np.ndarray:
        return np.maximum(self.total - self.scatter.sum(axis=1) - self.fission, 0.0)

    @property
    def groups(self) -> int:
        return len(self.total)
