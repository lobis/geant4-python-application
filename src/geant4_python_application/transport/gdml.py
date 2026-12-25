"""Reading GDML geometries, so that Geant4 and the native engine can share them."""

from __future__ import annotations

import ast
import math
import operator
import os
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Callable
from xml.parsers import expat

import numpy as np

from geant4_python_application.transport._isotopes import SYMBOLS
from geant4_python_application.transport.geometry import (
    _AND,
    Cell,
    Cone,
    Cylinder,
    Plane,
    Region,
    Sphere,
    Surface,
)
from geant4_python_application.transport.materials import Material, atomic_mass

# GDML's own units, which expressions may also use: mm, rad, g/cm3, g/mole and K
_UNITS = {
    "pc": 3.0856775807e19,
    "parsec": 3.0856775807e19,
    "km": 1e6,
    "kilometer": 1e6,
    "m": 1e3,
    "meter": 1e3,
    "cm": 10.0,
    "centimeter": 10.0,
    "mm": 1.0,
    "millimeter": 1.0,
    "um": 1e-3,
    "micrometer": 1e-3,
    "nm": 1e-6,
    "nanometer": 1e-6,
    "Ang": 1e-7,
    "angstrom": 1e-7,
    "fm": 1e-12,
    "fermi": 1e-12,
    "rad": 1.0,
    "radian": 1.0,
    "mrad": 1e-3,
    "milliradian": 1e-3,
    "deg": math.pi / 180,
    "degree": math.pi / 180,
    "g/cm3": 1.0,
    "mg/cm3": 1e-3,
    "kg/m3": 1e-3,
    "g/mole": 1.0,
    "kg/mole": 1e3,
    "K": 1.0,
    "kelvin": 1.0,
}
_FUNCTIONS = {
    name: getattr(math, name)
    for name in [
        "sin",
        "cos",
        "tan",
        "asin",
        "acos",
        "atan",
        "atan2",
        "sinh",
        "cosh",
        "tanh",
        "sqrt",
        "exp",
        "log",
        "log10",
        "pow",
    ]
}
_FUNCTIONS.update(abs=abs, min=min, max=max)
_OPERATORS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
    ast.USub: operator.neg,
    ast.UAdd: operator.pos,
}

# Below this density (g/cm3) a material is treated as void
_VOID_DENSITY = 1e-15
_MAX_CELLS = 100_000
_MAX_PRIMITIVES = 100_000

# Densities (g/cm3) of the elements as Geant4's NIST materials, G4_H to G4_Cf
_DENSITIES = """
8.3748e-05 0.000166322 0.534 1.848 2.37 2 0.0011652 0.00133151 0.00158029
0.000838505 0.971 1.74 2.699 2.33 2.2 2 0.00299473 0.00166201 0.862 1.55
2.989 4.54 6.11 7.18 7.44 7.874 8.9 8.902 8.96 7.133 5.904 5.323 5.73 4.5
0.0070721 0.00347832 1.532 2.54 4.469 6.506 8.57 10.22 11.5 12.41 12.41
12.02 10.5 8.65 7.31 7.31 6.691 6.24 4.93 0.00548536 1.873 3.5 6.154 6.657
6.71 6.9 7.22 7.46 5.243 7.9004 8.229 8.55 8.795 9.066 9.321 6.73 9.84 13.31
16.654 19.3 21.02 22.57 22.42 21.45 19.32 13.546 11.72 11.35 9.747 9.32 9.32
0.00900662 1 5 10.07 11.72 15.37 18.95 20.25 19.84 13.67 13.51 14 10
"""
# Common NIST compounds: name, density (g/cm3), and atoms or weight fractions (%)
_COMPOUNDS = """
WATER 1.0 atom H 2 O 1
AIR 0.00120479 weight C 0.0124 N 75.5267 O 23.1781 Ar 1.2827
A-150_TISSUE 1.127 weight H 10.1327 C 77.5501 N 3.5057 O 5.2316 F 1.7422 Ca 1.8378
ADIPOSE_TISSUE_ICRP 0.95 weight H 11.4 C 59.8 N 0.7 O 27.8 Na 0.1 S 0.1 Cl 0.1
ALUMINUM_OXIDE 3.97 atom Al 2 O 3
BARIUM_FLUORIDE 4.89 atom Ba 1 F 2
BERYLLIUM_OXIDE 3.01 atom Be 1 O 1
BGO 7.13 atom Bi 4 Ge 3 O 12
BLOOD_ICRP 1.06 weight H 10.2 C 11 N 3.3 O 74.5 Na 0.1 P 0.1 S 0.2 Cl 0.3 K 0.2 Fe 0.1
BONE_COMPACT_ICRU 1.85 weight H 6.4 C 27.8 N 2.7 O 41 Mg 0.2 P 7 S 0.2 Ca 14.7
BONE_CORTICAL_ICRP 1.92 weight H 3.4 C 15.5 N 4.2 O 43.5 Na 0.1 Mg 0.2 P 10.3 S 0.3 Ca 22.5
BORON_CARBIDE 2.52 atom B 4 C 1
BRAIN_ICRP 1.04 weight H 10.7 C 14.5 N 2.2 O 71.2 Na 0.2 P 0.4 S 0.2 Cl 0.3 K 0.3
BRASS 8.52 weight Cu 57.515 Zn 33.415 Pb 9.07
BRONZE 8.82 weight Cu 84.94 Zn 8.84 Pb 6.22
CADMIUM_TELLURIDE 6.2 atom Cd 1 Te 1
CADMIUM_TUNGSTATE 7.9 atom Cd 1 W 1 O 4
CALCIUM_FLUORIDE 3.18 atom Ca 1 F 2
CARBON_DIOXIDE 0.00184212 atom C 1 O 2
CELLULOSE_CELLOPHANE 1.42 atom C 6 H 10 O 5
CESIUM_IODIDE 4.51 atom Cs 1 I 1
CONCRETE 2.3 weight H 1 C 0.1 O 52.9107 Na 1.6 Mg 0.2 Al 3.3872 Si 33.7021 K 1.3 Ca 4.4 Fe 1.4
GADOLINIUM_OXYSULFIDE 7.44 atom Gd 2 O 2 S 1
GALLIUM_ARSENIDE 5.31 atom Ga 1 As 1
GLASS_LEAD 6.22 weight O 15.6453 Si 8.0866 Ti 0.8092 As 0.2651 Pb 75.1938
GLASS_PLATE 2.4 weight O 45.98 Na 9.6441 Si 33.6553 Ca 10.7205
GRAPHITE 2.21 atom C 1
KAPTON 1.42 atom C 22 H 10 N 2 O 5
LEAD_OXIDE 9.53 weight O 7.1682 Pb 92.8318
LITHIUM_FLUORIDE 2.635 atom Li 1 F 1
LUCITE 1.19 weight H 8.0538 C 59.9848 O 31.9614
LUNG_ICRP 1.04 weight H 10.5 C 8.3 N 2.3 O 77.9 Na 0.2 P 0.1 S 0.2 Cl 0.3 K 0.2
METHANE 0.000667151 atom C 1 H 4
MUSCLE_SKELETAL_ICRP 1.05 weight H 10.2 C 14.3 N 3.4 O 71 Na 0.1 P 0.2 S 0.3 Cl 0.1 K 0.4
MUSCLE_STRIATED_ICRU 1.04 weight H 10.2 C 12.3 N 3.5 O 72.9 Na 0.1 P 0.2 S 0.4 K 0.3
MYLAR 1.4 atom C 10 H 8 O 4
NYLON-6-6 1.14 atom C 6 H 11 N 1 O 1
PARAFFIN 0.93 atom C 25 H 52
PLASTIC_SC_VINYLTOLUENE 1.032 atom C 9 H 10
PLEXIGLASS 1.19 atom C 5 H 8 O 2
POLYCARBONATE 1.2 atom C 16 H 14 O 3
POLYETHYLENE 0.94 atom C 1 H 2
POLYPROPYLENE 0.9 atom C 2 H 4
POLYSTYRENE 1.06 atom C 8 H 8
POLYVINYL_CHLORIDE 1.3 atom C 2 H 3 Cl 1
PbWO4 8.28 atom O 4 Pb 1 W 1
Pyrex_Glass 2.23 weight B 4.0064 O 53.9562 Na 2.8191 Al 1.1644 Si 37.722 K 0.3321
SILICON_DIOXIDE 2.32 atom Si 1 O 2
SKIN_ICRP 1.09 weight H 10 C 20.4 N 4.2 O 64.5 Na 0.2 P 0.1 S 0.2 Cl 0.3 K 0.1
SODIUM_IODIDE 3.667 atom Na 1 I 1
STAINLESS-STEEL 8.0 weight Fe 74.62 Cr 16.9 Ni 8.48
TEFLON 2.2 atom C 2 F 4
TISSUE_SOFT_ICRP 1.03 weight H 10.5 C 25.6 N 2.7 O 60.2 Na 0.1 P 0.2 S 0.3 Cl 0.2 K 0.2
TISSUE_SOFT_ICRU-4 1.0 weight H 10.1 C 11.1 N 2.6 O 76.2
URANIUM_OXIDE 10.96 atom U 1 O 2
WATER_VAPOR 0.000756182 atom H 2 O 1
lAr 1.396 atom Ar 1
lH2 0.0708 atom H 1
lKr 2.418 atom Kr 1
lN2 0.807 atom N 1
lO2 1.141 atom O 1
lXe 2.953 atom Xe 1
Galactic 1e-25 atom H 1
"""


def _nist_table() -> dict[str, tuple[float, str, dict[str, float]]]:
    table = {
        f"G4_{symbol}": (float(density), "atom", {symbol: 1.0})
        for symbol, density in zip(SYMBOLS, _DENSITIES.split())
    }
    for line in _COMPOUNDS.strip().splitlines():
        name, density, basis, *parts = line.split()
        amounts = dict(zip(parts[::2], map(float, parts[1::2])))
        table[f"G4_{name}"] = float(density), basis, amounts
    return table


_NIST = _nist_table()


class GdmlGeometry:
    """Native cells and materials of a GDML geometry.

    ``cells`` cover the whole world without overlaps, one per placed volume, named
    like the physical volumes of Geant4 (the ``step_volume`` of its events). A cell
    is its solid without the daughter volumes; its ``volume`` is known for all but
    boolean solids and their mothers. ``materials`` holds the materials in use by
    name; the value ``None`` marks materials too thin to matter, such as
    ``G4_Galactic``. Particles leave the problem at the surface of the world.
    """

    def __init__(self, cells: list[Cell], materials: dict[str, Material | None]):
        self.cells, self.materials = cells, materials

    def cell(self, name: str) -> Cell:
        """The only cell with this name."""
        found = [c for c in self.cells if c.name == name]
        if len(found) != 1:
            names = ", ".join(sorted({c.name for c in self.cells})[:20])
            message = f"{len(found)} cells are named '{name}'; the names are {names}"
            raise KeyError(message)
        return found[0]


def read_gdml(source: str | bytes | os.PathLike) -> GdmlGeometry:
    """Read a GDML geometry from a file name or from the text itself.

    Supports boxes, trapezoids (trd), tubes, cones, spheres and orbs, their unions,
    subtractions and intersections, and any nesting of placed volumes. Other solids, loops, replicas,
    assemblies and reflections raise ``NotImplementedError``. The world must be
    convex, for example a box.

    Volumes placed over one another or sticking out of their mother are errors in
    Geant4 as well, and are not detected here: see ``Simulation.check_geometry``.
    """
    return _Reader(_parse(source)).read()


def _parse(source: str | bytes | os.PathLike) -> ET.Element:
    text = source
    if isinstance(text, str):
        text = text.lstrip("\ufeff \t\r\n")
    if not (isinstance(text, bytes) or (isinstance(text, str) and text[:1] == "<")):
        text = Path(source).read_bytes()

    def refuse(*_):
        message = (
            "GDML with a DOCTYPE is refused, because its entities can read files and "
            "exhaust the memory; replace the entities by their content"
        )
        raise ValueError(message)

    # ElementTree hides the parser, so look for a DOCTYPE in a pass of its own
    guard = expat.ParserCreate()
    guard.StartDoctypeDeclHandler = refuse
    try:
        guard.Parse(text, True)
        root = ET.fromstring(text)
    except (expat.ExpatError, ET.ParseError) as error:
        message = f"this is neither GDML text nor the name of a GDML file: {error}"
        raise ValueError(message) from error
    if _tag(root) != "gdml":
        message = f"expected a <gdml> document, not <{_tag(root)}>"
        raise ValueError(message)
    return root


def _tag(element: ET.Element) -> str:
    return element.tag.rpartition("}")[2]


def _strip(name: str) -> str:
    """Drop the memory address that Geant4 appends to exported names."""
    return name.partition("0x")[0]


# Placed shapes ---------------------------------------------------------------


class _Surfaces:
    """Makes surfaces, returning the existing one for a coincident request.

    Touching volumes then share a surface and leave neither gap nor overlap.
    """

    _TOLERANCE = 1e-9  # cm

    def __init__(self):
        self._found: dict[tuple, list[tuple[np.ndarray, Surface]]] = {}

    def get(self, kind, lengths, direction, make: Callable[[], Surface]):
        return self.get_any({kind: lengths}, direction, make)

    def get_any(self, keys: dict, direction, make: Callable[[], Surface]):
        """``keys``: the numbers that define the surface, in one or more ways."""
        slots = []
        for kind, lengths in keys.items():
            # directions must agree better than positions: they act over a distance
            key = np.concatenate([lengths, 1e3 * np.asarray(direction)])
            size = 1e3 * self._TOLERANCE
            slot = math.floor(float(key @ np.linspace(1, 2, len(key))) / size)
            for near in (slot, slot - 1, slot + 1):
                for other, surface in self._found.get((kind, near), ()):
                    if np.abs(other - key).max() < self._TOLERANCE:
                        return surface
            slots.append(((kind, slot), key))
        surface = make()
        for slot, key in slots:
            self._found.setdefault(slot, []).append((key, surface))
        return surface


def _canonical(axis: np.ndarray) -> tuple[np.ndarray, int]:
    """One of the two opposite unit vectors along ``axis``, and its sign."""
    axis = np.where(np.abs(axis) < 1e-15, 0.0, axis)
    axis = axis / np.linalg.norm(axis)
    sign = 1 if axis[np.flatnonzero(np.abs(axis) > 1e-9)[0]] > 0 else -1
    return axis * sign, sign


class _Frame:
    """Creates half spaces in the coordinates of a placed solid (cm)."""

    def __init__(self, surfaces: _Surfaces, rotation: np.ndarray, shift: np.ndarray):
        self.surfaces, self.rotation, self.shift = surfaces, rotation, shift

    def moved(self, rotation: np.ndarray, shift: np.ndarray) -> _Frame:
        """The frame of a solid placed in this one: r -> rotation r + shift."""
        return _Frame(
            self.surfaces,
            self.rotation @ rotation,
            self.rotation @ shift + self.shift,
        )

    def below(self, normal, offset: float) -> Region:
        """normal . r < offset"""
        n, sign = _canonical(self.rotation @ np.asarray(normal, dtype=float))
        d = sign * offset + float(n @ self.shift)
        surface = self.surfaces.get(Plane, [d], n, lambda: Plane(n.tolist(), d))
        return -surface if sign > 0 else +surface

    def sphere(self, r: float) -> Region:
        c = self.shift
        make = lambda: Sphere(r, c.tolist())  # noqa: E731
        return -self.surfaces.get(Sphere, [r, *c], [], make)

    def cylinder(self, r: float) -> Region:
        axis, _ = _canonical(self.rotation[:, 2])
        point = self.shift - axis * float(axis @ self.shift)
        make = lambda: Cylinder(r, axis.tolist(), point.tolist())  # noqa: E731
        return -self.surfaces.get(Cylinder, [r, *point], axis, make)

    def cone(self, slope: float, r: float) -> Region:
        """Inside of the double cone with radius r + slope z."""
        axis, sign = _canonical(self.rotation[:, 2])
        slope *= sign
        if slope < 0:  # the other sheet of the same cone
            slope, r = -slope, -r
        centre = self.shift
        make = lambda: Cone(slope, axis.tolist(), centre.tolist(), r)  # noqa: E731
        # Compare them by a point that does not depend on the solid: the tip, and unless
        # they are flat the axis and the radius where it passes the origin. For nearly
        # cylindrical ones the tip is too far away.
        keys = {}
        if slope < 2:
            keys["axis"] = -float(axis @ centre)
        if slope > 0.5:
            keys["tip"] = -r / slope
        for kind, along in keys.items():
            point = centre + axis * along
            keys[kind] = [1e3 * math.atan(slope), *point, r + slope * along]
        return -self.surfaces.get_any(keys, axis, make)


def _wedge(frame: _Frame, start: float, delta: float) -> Region | None:
    """Azimuths from start to start + delta; None if that is the full circle."""
    if delta >= 2 * math.pi - 1e-9:
        return None
    end = start + delta
    after = ~frame.below((-math.sin(start), math.cos(start), 0), 0)
    before = frame.below((-math.sin(end), math.cos(end), 0), 0)
    return after & before if delta <= math.pi + 1e-12 else after | before


def _within_theta(frame: _Frame, theta: float) -> Region:
    """Polar angles below theta, for 0 < theta < pi."""
    lower_half = frame.below((0, 0, 1), 0)
    if abs(theta - math.pi / 2) < 1e-9:  # includes pi/2 typed with ten digits
        return ~lower_half
    cone = frame.cone(abs(math.tan(theta)), 0)
    return cone & ~lower_half if theta < math.pi / 2 else ~cone | ~lower_half


def _lateral(frame: _Frame, r_low: float, r_high: float, half: float) -> Region:
    """Inside a cylinder or cone with the given radii at z = -half and +half."""
    slope = (r_high - r_low) / (2 * half)
    if r_high == r_low:
        return frame.cylinder(r_low)
    return frame.cone(slope, (r_low + r_high) / 2)


class _Solid:
    """A solid: how to build it in a frame, its volume (cm3) and its complexity."""

    def __init__(self, build: Callable, volume: float | None = None, size: int = 1):
        if size > _MAX_PRIMITIVES:
            message = f"a boolean solid has more than {_MAX_PRIMITIVES} parts"
            raise ValueError(message)
        self.build, self.volume, self.size = build, volume, size


class _Volume:
    """A logical volume with its daughters: (name, volume, rotation, shift)."""

    def __init__(self, name: str, solid: _Solid, material: str, daughters: list):
        self.name, self.solid, self.material = name, solid, material
        self.daughters = daughters
        self.size = 1 + sum(d[1].size for d in daughters)
        if self.size > _MAX_CELLS:
            message = f"volume '{name}' contains more than {_MAX_CELLS} volumes"
            raise ValueError(message)


# The file --------------------------------------------------------------------


class _Reader:
    def __init__(self, root: ET.Element):
        self.root = root
        self.names: dict[str, float] = {
            **{k: v for k, v in _UNITS.items() if k.isidentifier()},
            "pi": math.pi,
            "e": math.e,
        }
        self.vectors: dict[tuple[str, str], np.ndarray] = {}
        self.isotopes: dict[str, tuple[str, float]] = {}  # nuclide, mass
        # moles per gram by element or nuclide; both kinds may share names
        self.elements: dict[str, dict[str, float]] = {}
        self.mixtures: dict[str, dict[str, float]] = {}  # of materials
        self.densities: dict[str, tuple[float, float]] = {}  # g/cm3, K
        self.solids: dict[str, _Solid] = {}
        self.volumes: dict[str, _Volume] = {}
        self.materials: dict[str, Material | None] = {}
        self.full_names: dict[str, str] = {}  # of the materials made

    def section(self, name: str) -> list[ET.Element]:
        return [e for part in self.root if _tag(part) == name for e in part]

    def read(self) -> GdmlGeometry:
        for element in self.section("define"):
            self.define(element)
        for element in self.section("materials"):
            self.substance(element)
        for element in self.section("solids"):
            if _tag(element) == "loop":
                raise _unsupported(_tag(element), "in <solids>")
            self.solids[element.get("name", "")] = self.solid(element)
        for element in self.section("structure"):
            self.structure(element)
        worlds = {
            setup.get("name"): w.get("ref")
            for setup in self.root
            if _tag(setup) == "setup"
            for w in setup
            if _tag(w) == "world"
        }
        if not worlds:
            message = "the GDML has no <setup> with a <world>"
            raise ValueError(message)
        if len(worlds) > 1 and "Default" not in worlds:
            message = "the GDML has several setups, none of them called 'Default'"
            raise ValueError(message)
        chosen = worlds["Default"] if len(worlds) > 1 else next(iter(worlds.values()))
        world = self.lookup(self.volumes, chosen, "volume")

        frame = _Frame(_Surfaces(), np.eye(3), np.zeros(3))
        region = world.solid.build(frame)
        if any(token != _AND for token in region._tokens if isinstance(token, int)):
            # a particle may cross the extension of a face inside such a world
            message = (
                f"the solid of the world volume '{world.name}' is not an "
                "intersection of half spaces; place the geometry in a box"
            )
            raise NotImplementedError(message)
        for surface in region.surfaces:
            surface.boundary = "vacuum"
        cells: list[Cell] = []
        self.fill(cells, f"{_strip(world.name)}_PV", world, region, frame)
        return GdmlGeometry(cells, self.materials)

    @staticmethod
    def lookup(table: dict, name: str | None, what: str):
        if name not in table:
            message = f"the GDML refers to the {what} '{name}' before defining it"
            raise ValueError(message)
        return table[name]

    # Expressions -------------------------------------------------------------

    def number(self, text: str) -> float:
        """Evaluate an arithmetic expression without executing it."""
        try:
            try:
                value = float(text)
            except ValueError:
                text = text.strip().replace("^", "**")
                tree = ast.parse(text, mode="eval")
                _check_powers(tree, text)
                value = float(self.evaluate(tree.body))
            if not math.isfinite(value):
                raise OverflowError("the result is not finite")  # noqa: EM101
        except (
            SyntaxError,
            ValueError,
            TypeError,
            ArithmeticError,
            RecursionError,
            MemoryError,
        ) as error:
            message = f"cannot evaluate the GDML expression '{text[:200]}': {error}"
            raise ValueError(message) from error
        return value

    def evaluate(self, node: ast.AST) -> float:
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            return float(node.value)
        if isinstance(node, ast.Name):
            if node.id not in self.names:
                message = f"'{node.id}' is not defined"
                raise ValueError(message)
            return self.names[node.id]
        if isinstance(node, ast.BinOp) and type(node.op) in _OPERATORS:
            left, right = self.evaluate(node.left), self.evaluate(node.right)
            return _OPERATORS[type(node.op)](left, right)
        if isinstance(node, ast.UnaryOp) and type(node.op) in _OPERATORS:
            return _OPERATORS[type(node.op)](self.evaluate(node.operand))
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id in _FUNCTIONS
            and not node.keywords
        ):
            return _FUNCTIONS[node.func.id](*map(self.evaluate, node.args))
        message = "only numbers, constants, + - * / ^ and functions are supported"
        raise ValueError(message)

    def get(self, element: ET.Element, name: str, default: float | None = None):
        text = element.get(name)
        if text is None:
            if default is None:
                message = f"{_describe(element)} lacks the attribute '{name}'"
                raise ValueError(message)
            return default
        return self.number(text)

    @staticmethod
    def unit(element: ET.Element, name: str, default: str) -> float:
        unit = element.get(name, default)
        if unit not in _UNITS:
            message = f"{_describe(element)} has the unknown unit '{unit}'"
            raise ValueError(message)
        return _UNITS[unit]

    def vector(self, element: ET.Element) -> np.ndarray:
        """Position in cm, rotation in rad."""
        rotation = "rotation" in _tag(element)
        scale = self.unit(element, "unit", "rad" if rotation else "mm")
        xyz = np.array([self.get(element, x, 0.0) for x in "xyz"])
        return xyz * scale * (1 if rotation else 0.1)

    def placement(self, parent: ET.Element, prefix: str = ""):
        """Rotation matrix built from the angles and position (cm) in ``parent``."""
        found = {"position": np.zeros(3), "rotation": np.zeros(3)}
        for element in parent:
            tag = _tag(element)
            for kind in found:
                if tag == prefix + kind:
                    found[kind] = self.vector(element)
                elif tag == f"{prefix}{kind}ref":
                    key = kind, element.get("ref", "")
                    found[kind] = self.lookup(self.vectors, key, kind)
        matrix = np.eye(3)
        for axis, angle in enumerate(found["rotation"]):
            c, s = math.cos(angle), math.sin(angle)
            turn = np.eye(3)
            i, j = (axis + 1) % 3, (axis + 2) % 3
            turn[i, i], turn[i, j], turn[j, i], turn[j, j] = c, -s, s, c
            matrix = turn @ matrix
        return matrix, found["position"]

    def define(self, element: ET.Element) -> None:
        tag, name = _tag(element), element.get("name", "")
        if tag in ("constant", "variable"):
            self.names[name] = self.get(element, "value")
        elif tag == "expression":
            self.names[name] = self.number(element.text or "")
        elif tag == "quantity":
            unit = element.get("unit", "")
            # other quantities, such as electric fields, do not matter here
            if unit == "" or unit in _UNITS:
                self.names[name] = self.get(element, "value") * _UNITS.get(unit, 1.0)
        elif tag in ("position", "rotation"):
            self.vectors[tag, name] = self.vector(element)
        elif tag == "loop":
            raise _unsupported(tag, "in <define>")

    # Materials ---------------------------------------------------------------

    def substance(self, element: ET.Element) -> None:
        tag, name = _tag(element), element.get("name", "")
        children = {_tag(child): child for child in element}
        parts = [
            (_tag(c), c.get("ref"), self.get(c, "n"))
            for c in element
            if _tag(c) in ("fraction", "composite")
        ]
        if tag == "loop":
            raise _unsupported(tag, "in <materials>")
        if tag == "isotope":
            nuclide = f"{self.symbol(element)}{round(self.get(element, 'N'))}"
            self.isotopes[name] = nuclide, self.mass(children, nuclide)
        elif tag == "element" and parts:
            atoms = {}
            for _, ref, n in parts:
                nuclide, _ = self.lookup(self.isotopes, ref, "isotope")
                atoms[nuclide] = atoms.get(nuclide, 0.0) + n
            grams = sum(
                n * self.lookup(self.isotopes, ref, "isotope")[1] for _, ref, n in parts
            )
            self.elements[name] = {k: n / grams for k, n in atoms.items()}
        elif tag == "element":
            symbol = self.symbol(element)
            self.elements[name] = {symbol: 1 / self.mass(children, symbol)}
        elif tag == "material":
            if parts:
                self.mixtures[name] = self.mix(parts)
            else:
                symbol = self.symbol(element)
                self.mixtures[name] = {symbol: 1 / self.mass(children, symbol)}
            self.densities[name] = (
                self.quantity(children, "D", "g/cm3", None),
                self.quantity(children, "T", "K", 293.6),
            )

    def symbol(self, element: ET.Element) -> str:
        z = self.get(element, "Z")
        if not 1 <= round(z) <= len(SYMBOLS) or z != round(z):
            message = f"{_describe(element)} has no valid atomic number: Z={z:g}"
            raise ValueError(message)
        return SYMBOLS[round(z) - 1]

    def mass(self, children: dict[str, ET.Element], name: str) -> float:
        if "atom" not in children:
            return atomic_mass(name)
        atom = children["atom"]
        mass = self.get(atom, "value") * self.unit(atom, "unit", "g/mole")
        if not mass > 0:
            message = f"the atomic mass of {name} must be positive, not {mass:g}"
            raise ValueError(message)
        return mass

    def quantity(self, children, tag: str, unit: str, default: float | None) -> float:
        if tag in children:
            child = children[tag]
            return self.get(child, "value") * self.unit(child, "unit", unit)
        if f"{tag}ref" in children:
            return self.lookup(self.names, children[f"{tag}ref"].get("ref"), "quantity")
        if default is None:
            message = f"a GDML material lacks <{tag}>"
            raise ValueError(message)
        return default

    def mix(self, parts: list[tuple]) -> dict[str, float]:
        if len({kind for kind, _, _ in parts}) > 1:
            message = "a GDML material mixes <fraction> and <composite>"
            raise ValueError(message)
        out: dict[str, float] = {}
        total = 0.0
        for kind, ref, n in parts:
            if ref not in {**self.elements, **self.mixtures} and ref in _NIST:
                self.nist(ref)
            table = self.elements if ref in self.elements else self.mixtures
            mixture = self.lookup(table, ref, "element or material")
            # composites count atoms: one mole of a mixture weighs 1 / its moles
            grams = n / sum(mixture.values()) if kind == "composite" else n
            total += grams
            for name, moles in mixture.items():
                out[name] = out.get(name, 0.0) + grams * moles
        return {name: moles / total for name, moles in out.items()}

    def nist(self, name: str) -> None:
        density, basis, amounts = _NIST[name]
        try:
            masses = {n: atomic_mass(n) for n in amounts}
        except ValueError as error:
            message = f"{name}: {error}; define the material with its isotopes"
            raise ValueError(message) from error
        moles = {
            n: x / masses[n] if basis == "weight" else x for n, x in amounts.items()
        }
        grams = sum(moles[n] * masses[n] for n in moles)
        self.mixtures[name] = {n: x / grams for n, x in moles.items()}
        self.densities[name] = density, 293.6

    def material(self, name: str) -> Material | None:
        """The native material of this name, made on first use."""
        short = _strip(name)
        if short in self.materials:
            first = self.full_names[short]
            same = all(
                table.get(name) == table.get(first)
                for table in (self.densities, self.mixtures)
            )
            if name != first and not same:
                message = f"two different materials are called '{short}'; rename one"
                raise ValueError(message)
            return self.materials[short]
        if name not in self.densities:
            if name not in _NIST:
                hint = "define it in <materials>"
                if name.startswith("G4_"):
                    hint = f"only common NIST materials are built in; {hint}"
                message = f"unknown material '{name}': {hint}"
                raise ValueError(message)
            self.nist(name)
        density, temperature = self.densities[name]
        material = None
        if density > _VOID_DENSITY:
            moles = self.mixtures[name]
            try:
                material = Material(short, moles, density, temperature=temperature)
            except ValueError as error:
                message = f"material '{short}': {error}"
                raise ValueError(message) from error
            grams = sum(n * atomic_mass(k) for k, n in moles.items())
            if abs(grams - 1) > 0.01:
                warnings.warn(
                    f"the atomic masses given for '{short}' differ from the natural "
                    "ones by more than 1%, but natural isotopes are used; list the "
                    "isotopes of its elements instead",
                    stacklevel=2,
                )
        self.materials[short], self.full_names[short] = material, name
        return material

    # Solids ------------------------------------------------------------------

    def solid(self, element: ET.Element) -> _Solid:
        tag = _tag(element)
        if tag in ("union", "subtraction", "intersection"):
            return self.boolean(element, tag)
        reader = {
            "box": self.box,
            "tube": self.tube,
            "cone": self.cone,
            "sphere": self.sphere,
            "orb": self.orb,
            "trd": self.trd,
        }.get(tag)
        if reader is None:

            def fail(_frame):  # only matters if a volume uses it
                raise _unsupported(tag, f"(solid '{element.get('name')}')")

            return _Solid(fail)
        return reader(element)

    def lengths(self, element: ET.Element, *names: str, optional: str = ""):
        """Attributes in cm; those in ``optional`` default to zero."""
        scale = 0.1 * self.unit(element, "lunit", "mm")
        out = [
            scale * self.get(element, n, 0.0 if n in optional.split() else None)
            for n in names
        ]
        if min(out) < 0:
            message = f"{_describe(element)} has a negative size"
            raise ValueError(message)
        return out

    def angle(self, element: ET.Element, name: str, default: float) -> float:
        if element.get(name) is None:
            return default
        return self.get(element, name) * self.unit(element, "aunit", "rad")

    def box(self, element: ET.Element) -> _Solid:
        size = _positive(element, self.lengths(element, "x", "y", "z"))

        def build(frame: _Frame) -> Region:
            region = None
            for axis, normal in enumerate(np.eye(3)):
                for sign in (-1, 1):
                    face = frame.below(sign * normal, size[axis] / 2)
                    region = face if region is None else region & face
            return region

        return _Solid(build, math.prod(size))

    def trd(self, element: ET.Element) -> _Solid:
        """Trapezoid: x1 by y1 at the low end in z, x2 by y2 at the high end."""
        names = ("x1", "x2", "y1", "y2", "z")
        x1, x2, y1, y2, z = _positive(element, self.lengths(element, *names))

        def build(frame: _Frame) -> Region:
            region = frame.below((0, 0, 1), z / 2) & frame.below((0, 0, -1), z / 2)
            for axis, (low, high) in enumerate(((x1, x2), (y1, y2))):
                length = math.hypot(z, (low - high) / 2)
                for sign in (-1, 1):
                    normal = np.zeros(3)
                    normal[axis] = sign * z / length
                    normal[2] = (low - high) / 2 / length
                    region &= frame.below(normal, z * (low + high) / 4 / length)
            return region

        volume = z / 3 * (x1 * y1 + x2 * y2 + (x1 * y2 + x2 * y1) / 2)
        return _Solid(build, volume)

    def tube(self, element: ET.Element) -> _Solid:
        inner, outer = self.lengths(element, "rmin", "rmax", optional="rmin")
        return self.frustum(element, inner, outer, inner, outer)

    def cone(self, element: ET.Element) -> _Solid:
        names = ("rmin1", "rmax1", "rmin2", "rmax2")
        radii = self.lengths(element, *names, optional="rmin1 rmax1 rmin2 rmax2")
        return self.frustum(element, *radii)

    def frustum(self, element, in_low, out_low, in_high, out_high) -> _Solid:
        height = _positive(element, self.lengths(element, "z"))[0]
        _ordered(element, in_low, out_low, equal=in_high < out_high)
        _ordered(element, in_high, out_high, equal=in_low < out_low)
        start = self.angle(element, "startphi", 0.0)
        delta = self.angle(element, "deltaphi", 2 * math.pi)
        _positive(element, [delta])
        half = height / 2

        def build(frame: _Frame) -> Region:
            region = frame.below((0, 0, 1), half) & frame.below((0, 0, -1), half)
            region &= _lateral(frame, out_low, out_high, half)
            if in_low > 0 or in_high > 0:
                region &= ~_lateral(frame, in_low, in_high, half)
            wedge = _wedge(frame, start, delta)
            return region if wedge is None else region & wedge

        def section(a, b):  # mean of r^2 along z
            return (a * a + a * b + b * b) / 3

        area = section(out_low, out_high) - section(in_low, in_high)
        return _Solid(build, min(delta, 2 * math.pi) / 2 * area * height)

    def orb(self, element: ET.Element) -> _Solid:
        r = _positive(element, self.lengths(element, "r"))[0]
        return _Solid(lambda frame: frame.sphere(r), 4 / 3 * math.pi * r**3)

    def sphere(self, element: ET.Element) -> _Solid:
        inner, outer = self.lengths(element, "rmin", "rmax", optional="rmin")
        _ordered(element, inner, outer)
        start = self.angle(element, "startphi", 0.0)
        delta = self.angle(element, "deltaphi", 2 * math.pi)
        low = self.angle(element, "starttheta", 0.0)
        high = min(low + self.angle(element, "deltatheta", math.pi), math.pi)
        _positive(element, [delta, high - low])

        def build(frame: _Frame) -> Region:
            region = frame.sphere(outer)
            if inner > 0:
                region &= ~frame.sphere(inner)
            if low > 1e-12:
                region &= ~_within_theta(frame, low)
            if high < math.pi - 1e-12:
                region &= _within_theta(frame, high)
            wedge = _wedge(frame, start, delta)
            return region if wedge is None else region & wedge

        cap = (outer**3 - inner**3) / 3 * (math.cos(low) - math.cos(high))
        return _Solid(build, min(delta, 2 * math.pi) * cap)

    def boolean(self, element: ET.Element, tag: str) -> _Solid:
        refs = {_tag(child): child.get("ref") for child in element}
        first, second = (
            self.lookup(self.solids, refs.get(x), "solid") for x in ("first", "second")
        )
        # unlike in physical volumes, the rotation turns the solid itself
        first_place = self.placement(element, "first")
        second_place = self.placement(element)

        def build(frame: _Frame) -> Region:
            a = first.build(frame.moved(*first_place))
            b = second.build(frame.moved(*second_place))
            if tag == "union":
                return a | b
            return a & (~b if tag == "subtraction" else b)

        return _Solid(build, size=first.size + second.size)

    # Volumes -----------------------------------------------------------------

    def structure(self, element: ET.Element) -> None:
        tag, name = _tag(element), element.get("name", "")
        if tag in ("assembly", "loop"):
            raise _unsupported(tag, f"'{name}' in <structure>")
        if tag != "volume":  # optical surfaces
            return
        solid = material = None
        daughters = []
        for child in element:
            kind = _tag(child)
            if kind == "solidref":
                solid = self.lookup(self.solids, child.get("ref"), "solid")
            elif kind == "materialref":
                material = child.get("ref")
            elif kind == "physvol":
                daughters.append(self.physvol(child))
            elif kind in ("replicavol", "divisionvol", "paramvol", "loop"):
                raise _unsupported(kind, f"in volume '{name}'")
        if solid is None or material is None:
            message = f"volume '{name}' needs a <solidref> and a <materialref>"
            raise ValueError(message)
        self.volumes[name] = _Volume(name, solid, material, daughters)

    def physvol(self, element: ET.Element) -> tuple:
        volume = None
        for child in element:
            kind = _tag(child)
            if kind == "volumeref":
                volume = self.lookup(self.volumes, child.get("ref"), "volume")
            elif kind in ("file", "scaleref") or (
                kind == "scale" and any(self.get(child, x, 1.0) != 1 for x in "xyz")
            ):
                raise _unsupported(kind, f"in {_describe(element)}")
        if volume is None:
            message = f"{_describe(element)} has no <volumeref>"
            raise ValueError(message)
        rotation, shift = self.placement(element)
        name = element.get("name") or f"{_strip(volume.name)}_PV"
        # Geant4 applies the inverse of the rotation that the angles describe
        return _strip(name), volume, rotation.T, shift

    def fill(self, cells, name: str, volume: _Volume, region: Region, frame: _Frame):
        tokens = list(region._tokens)
        size = volume.solid.volume
        inside = []
        for child_name, child, rotation, shift in volume.daughters:
            child_frame = frame.moved(rotation, shift)
            part = child.solid.build(child_frame)
            tokens += [*(~part)._tokens, _AND]
            known = size is not None and child.solid.volume is not None
            size = size - child.solid.volume if known else None
            inside.append((child_name, child, part, child_frame))
        material = self.material(volume.material)
        if size is not None and size < 1e-9 * volume.solid.volume:
            if size < -1e-9 * volume.solid.volume:
                warnings.warn(
                    f"the volumes placed in '{volume.name}' are larger than it is; they "
                    "overlap or stick out",
                    stacklevel=2,
                )
            size = None  # its daughters fill it completely
        cells.append(Cell(Region(tokens), material, name=name, volume=size))
        for item in inside:
            self.fill(cells, *item)


def _check_powers(tree: ast.AST, text: str) -> None:
    """Geant4 evaluates a^b^c from the left, Python (and most of us) from the right."""
    for node in ast.walk(tree):
        if not (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow)):
            continue
        right = node.right
        while isinstance(right, ast.UnaryOp):
            right = right.operand
        chained = isinstance(right, ast.BinOp) and isinstance(right.op, ast.Pow)
        # the parser drops parentheses, but not the place where the operand starts
        if chained and not text[: right.col_offset].rstrip().endswith("("):
            message = "chained powers are ambiguous; use parentheses"
            raise ValueError(message)


def _describe(element: ET.Element) -> str:
    return f"<{_tag(element)} name='{element.get('name', '')}'>"


def _unsupported(what: str, where: str) -> NotImplementedError:
    message = f"GDML <{what}> {where} is not supported by the native engine"
    return NotImplementedError(message)


def _positive(element: ET.Element, values: list[float]) -> list[float]:
    if not min(values) > 0:
        message = f"{_describe(element)} needs positive sizes and angles"
        raise ValueError(message)
    return values


def _ordered(
    element: ET.Element, inner: float, outer: float, equal: bool = False
) -> None:
    if not (inner < outer or (equal and inner == outer)):
        message = f"{_describe(element)} needs an inner radius below the outer one"
        raise ValueError(message)
