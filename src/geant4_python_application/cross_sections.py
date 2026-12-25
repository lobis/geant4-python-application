"""Cross sections, stopping powers and reaction channels of Geant4's physics lists.

>>> import geant4_python_application as g4
>>> g4.cross_sections.table("gamma", "Pb", energies)  # barn, by process
>>> g4.cross_sections.reactions("gamma", "Co59", 15e3)  # barn, by products

These functions start an application of their own. Those of a running application are
``app.cross_sections`` and ``app.reactions``.
"""

from __future__ import annotations

import re
from typing import NamedTuple

import numpy as np

_SYMBOLS = [
    "H",
    "He",
    "Li",
    "Be",
    "B",
    "C",
    "N",
    "O",
    "F",
    "Ne",
    "Na",
    "Mg",
    "Al",
    "Si",
    "P",
    "S",
    "Cl",
    "Ar",
    "K",
    "Ca",
    "Sc",
    "Ti",
    "V",
    "Cr",
    "Mn",
    "Fe",
    "Co",
    "Ni",
    "Cu",
    "Zn",
    "Ga",
    "Ge",
    "As",
    "Se",
    "Br",
    "Kr",
    "Rb",
    "Sr",
    "Y",
    "Zr",
    "Nb",
    "Mo",
    "Tc",
    "Ru",
    "Rh",
    "Pd",
    "Ag",
    "Cd",
    "In",
    "Sn",
    "Sb",
    "Te",
    "I",
    "Xe",
    "Cs",
    "Ba",
    "La",
    "Ce",
    "Pr",
    "Nd",
    "Pm",
    "Sm",
    "Eu",
    "Gd",
    "Tb",
    "Dy",
    "Ho",
    "Er",
    "Tm",
    "Yb",
    "Lu",
    "Hf",
    "Ta",
    "W",
    "Re",
    "Os",
    "Ir",
    "Pt",
    "Au",
    "Hg",
    "Tl",
    "Pb",
    "Bi",
    "Po",
    "At",
    "Rn",
    "Fr",
    "Ra",
    "Ac",
    "Th",
    "Pa",
    "U",
    "Np",
    "Pu",
    "Am",
    "Cm",
    "Bk",
    "Cf",
]


def parse_target(target: str) -> tuple[int, int]:
    """Z and A of ``"Co59"``; A is 0 for a natural element, such as ``"Co"``."""
    match = re.fullmatch(r"([A-Z][a-z]?)(\d{1,3})?", target)
    if match is None or match[1] not in _SYMBOLS:
        message = f"'{target}' is not an element or an isotope, such as 'Co' or 'Co59'"
        raise ValueError(message)
    z, a = _SYMBOLS.index(match[1]) + 1, int(match[2] or 0)
    if a and not z <= a <= 300:
        message = f"there is no isotope '{target}'"
        raise ValueError(message)
    return z, a


def _gdml(target: str, temperature: float | None) -> tuple[str, str]:
    """Geometry with one box of the target, and the name of its material."""
    state = (
        "" if temperature is None else f'<T unit="K" value="{float(temperature)!r}"/>'
    )
    if target.startswith("G4_"):
        if temperature is None:
            materials, name = "", target
        else:
            message = "the temperature of a NIST material is fixed; give an element"
            raise ValueError(message)
    else:
        z, a = parse_target(target)
        name = "Target"
        if a:
            materials = f"""<isotope name="iso" Z="{z}" N="{a}"><atom unit="g/mole" value="{a}"/></isotope>
<element name="target_element"><fraction ref="iso" n="1"/></element>
<material name="{name}" state="solid">{state}<D unit="g/cm3" value="1"/><fraction n="1" ref="target_element"/></material>"""
        else:
            materials = f"""<material name="{name}" state="solid">{state}<D unit="g/cm3" value="1"/><fraction n="1" ref="G4_{target}"/></material>"""
    return (
        f"""<gdml><define/><materials>{materials}</materials>
<solids><box name="b" x="1" y="1" z="1" lunit="m"/></solids>
<structure><volume name="World"><materialref ref="{name}"/><solidref ref="b"/></volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>""",
        name,
    )


def _application(target, physics, temperature, commands):
    from geant4_python_application.application import Application

    gdml, material = _gdml(target, temperature)
    app = Application(gdml=gdml, physics=physics, seed=1)
    app.start()
    app.commands(list(commands))
    return app, material


def table(
    particle: str,
    target: str,
    energies,
    *,
    physics: str = "FTFP_BERT",
    temperature: float | None = None,
    commands=(),
) -> dict[str, np.ndarray]:
    """Cross sections per atom in barn by process, at the given energies in keV.

    ``target`` is an element (``"Pb"``), an isotope (``"Co59"``) or a NIST material
    (``"G4_WATER"``), for which the values are averages per atom. Photons have the
    electromagnetic processes phot, compt, conv and Rayl, and all particles the hadronic
    ones of the physics list.

    Below 20 MeV, only physics lists with ``HP`` in their names have the resonances of
    neutrons. Those broaden them for the ``temperature`` of the material (K, by default
    room temperature) with random numbers, so the values scatter by about 1 %.
    """
    app, material = _application(target, physics, temperature, commands)
    try:
        return app.cross_sections(particle, material, energies, per_atom=True)
    finally:
        app.stop()


class Channel(NamedTuple):
    """One way for a reaction to go; see ``reactions``."""

    products: dict[str, int]
    cross_section: float  # barn
    error: float  # one standard deviation, barn
    process: str

    def __str__(self) -> str:
        products = " + ".join(
            name if n == 1 else f"{n} {name}" for name, n in self.products.items()
        )
        return (
            f"{products or 'photons only'}: {self.cross_section:.4g} +- "
            f"{self.error:.2g} b ({self.process})"
        )


def reactions(
    particle: str,
    target: str,
    energy: float,
    *,
    samples: int = 10_000,
    physics: str = "QGSP_BIC",
    temperature: float | None = None,
    commands=(),
) -> list[Channel]:
    """Cross sections of the single reaction channels at one energy in keV.

    Lets each nuclear reaction happen ``samples`` times and counts the products, so the
    values have statistical errors. Channels are sorted by cross section, and tell their
    products without photons, electrons and neutrinos. The largest nucleus is what is left
    of the target. Elastic scattering is left out.

    This shows what the models of the physics list do. For many reactions at low energy
    that is only a rough estimate; compare with evaluated or measured data. Models can
    leave out the residual nucleus, for example those with ``HP`` for some reactions.
    """
    app, material = _application(target, physics, temperature, commands)
    try:
        return app.reactions(particle, material, energy, samples=samples, per_atom=True)
    finally:
        app.stop()


def cross_section(channels: list[Channel], **products: int) -> tuple[float, float]:
    """Sum and error (barn) of the channels with exactly these numbers of light products.

    ``cross_section(channels, neutron=2)`` is (x,2n): two neutrons, and no other neutron,
    proton, deuteron, triton, He3 or alpha.
    """
    light = {"neutron", "proton", "deuteron", "triton", "He3", "alpha"}
    if not set(products) <= light:
        message = f"products must be out of {', '.join(sorted(light))}"
        raise ValueError(message)
    wanted = {name: n for name, n in products.items() if n}
    chosen = [
        c
        for c in channels
        if {k: v for k, v in c.products.items() if k in light} == wanted
    ]
    total = sum(c.cross_section for c in chosen)
    return total, float(np.sqrt(sum(c.error**2 for c in chosen)))
