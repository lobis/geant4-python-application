"""Constructive solid geometry: surfaces, regions, cells and voxel grids (cm)."""

from __future__ import annotations

import math
from typing import Iterable, Sequence

import numpy as np

from geant4_python_application.transport import _checks

_AND = 1 << 30
_OR = _AND + 1
_NOT = _AND + 2

BOUNDARIES = ("transmission", "vacuum", "reflective", "periodic")


class Region:
    """A volume of space. Combine regions with ``&`` (and), ``|`` (or), ``~`` (not)."""

    def __init__(self, tokens: list):
        self._tokens = tokens  # reverse Polish; half spaces are (surface, sign)

    def __and__(self, other: Region) -> Region:
        return Region([*self._tokens, *other._tokens, _AND])

    def __or__(self, other: Region) -> Region:
        return Region([*self._tokens, *other._tokens, _OR])

    def __invert__(self) -> Region:
        if len(self._tokens) == 1:
            surface, sign = self._tokens[0]
            return Region([(surface, -sign)])
        return Region([*self._tokens, _NOT])

    def __bool__(self) -> bool:
        msg = "combine regions with & and |, not with 'and' and 'or'"
        raise TypeError(msg)

    @property
    def surfaces(self) -> list[Surface]:
        unique = {id(t[0]): t[0] for t in self._tokens if isinstance(t, tuple)}
        return list(unique.values())


class Surface:
    """A surface dividing space into a negative (``-s``) and a positive (``+s``) side.

    ``boundary`` is what happens to particles that reach it: ``transmission``,
    ``vacuum`` (they leave the problem) or ``reflective``. Planes can also be made
    periodic, see :func:`periodic`. A surface acts where it bounds a cell, not where
    the cell continues on its other side, as it may inside a union.
    """

    _type = ""

    def __init__(self, boundary: str = "transmission", name: str = ""):
        if boundary not in BOUNDARIES[:3]:
            msg = f"boundary must be one of {BOUNDARIES[:3]}"
            raise ValueError(msg)
        self.boundary = boundary
        self.name = name
        self._partner: tuple[Surface, tuple[float, float, float]] | None = None

    def __neg__(self) -> Region:
        return Region([(self, -1)])

    def __pos__(self) -> Region:
        return Region([(self, 1)])

    def _definition(self) -> tuple:
        raise NotImplementedError


class Plane(Surface):
    """``normal . r = offset``; the positive side is the one the normal points to."""

    def __init__(self, normal: Sequence[float], offset: float, **kwargs):
        super().__init__(**kwargs)
        normal = _checks.direction(normal, "normal of a plane")
        length = math.sqrt(sum(x * x for x in normal))
        self.normal = tuple(x / length for x in normal)
        self.offset = _checks.number(offset, "offset of a plane") / length

    def _definition(self):
        return "plane", (0, 0, 0), self.normal, self.offset, []


class XPlane(Plane):
    def __init__(self, x: float, **kwargs):
        super().__init__((1, 0, 0), x, **kwargs)


class YPlane(Plane):
    def __init__(self, y: float, **kwargs):
        super().__init__((0, 1, 0), y, **kwargs)


class ZPlane(Plane):
    def __init__(self, z: float, **kwargs):
        super().__init__((0, 0, 1), z, **kwargs)


class Sphere(Surface):
    def __init__(self, r: float, center: Sequence[float] = (0, 0, 0), **kwargs):
        super().__init__(**kwargs)
        self.r = _checks.positive(r, "radius")
        self.center = _checks.vector(center, "centre")

    def _definition(self):
        return "sphere", self.center, (0, 0, 1), self.r, []


class Cylinder(Surface):
    """Infinite circular cylinder around the line through ``point`` along ``axis``."""

    def __init__(
        self,
        r: float,
        axis: Sequence[float] = (0, 0, 1),
        point: Sequence[float] = (0, 0, 0),
        **kwargs,
    ):
        super().__init__(**kwargs)
        self.r = _checks.positive(r, "radius")
        self.axis = _checks.direction(axis, "axis")
        self.point = _checks.vector(point, "point on the axis")

    def _definition(self):
        return "cylinder", self.point, self.axis, self.r, []


class Cone(Surface):
    """Double cone with its tip at ``apex``; ``slope`` is radius over axial distance.

    Intersect it with a plane through the apex to keep one of the two sheets.

    With a ``radius``, ``apex`` is instead any point on the axis, at which the cone has
    that radius. This describes slightly conical surfaces, whose tip is far away.
    """

    def __init__(
        self,
        slope: float,
        axis: Sequence[float] = (0, 0, 1),
        apex: Sequence[float] = (0, 0, 0),
        radius: float = 0.0,
        **kwargs,
    ):
        super().__init__(**kwargs)
        self.slope = _checks.positive(slope, "slope")
        self.axis = _checks.direction(axis, "axis")
        self.apex = _checks.vector(apex, "apex")
        self.radius = _checks.number(radius, "radius")

    def _definition(self):
        return "cone", self.apex, self.axis, self.slope, [self.radius]


class Quadric(Surface):
    """``a xx + b yy + c zz + d xy + e yz + f xz + g x + h y + j z + k = 0``."""

    def __init__(self, coefficients: Sequence[float], **kwargs):
        super().__init__(**kwargs)
        self.coefficients = [_checks.number(x, "coefficients") for x in coefficients]
        if len(self.coefficients) != 10 or not any(self.coefficients[:9]):
            msg = "a quadric needs 10 coefficients, not all of them zero"
            raise ValueError(msg)

    def _definition(self):
        return "quadric", (0, 0, 0), (0, 0, 1), 0.0, self.coefficients


def periodic(first: Plane, second: Plane) -> None:
    """Join two parallel planes: particles leaving through one enter at the other."""
    cosine = sum(a * b for a, b in zip(first.normal, second.normal))
    if abs(cosine - 1) > 1e-12:
        msg = "periodic planes must be parallel with equal normals"
        raise ValueError(msg)
    gap = second.offset - first.offset
    if gap == 0:
        msg = "periodic planes must not coincide"
        raise ValueError(msg)
    shift = tuple(gap * x for x in first.normal)
    first.boundary = second.boundary = "periodic"
    first._partner = (second, shift)
    second._partner = (first, tuple(-x for x in shift))


def box(
    lower: Sequence[float],
    upper: Sequence[float],
    boundary: str | Sequence[str] = "transmission",
) -> Region:
    """Region inside an axis-aligned box. ``boundary`` is one value or six values
    in the order -x, +x, -y, +y, -z, +z."""
    kinds = [boundary] * 6 if isinstance(boundary, str) else list(boundary)
    if len(kinds) != 6:
        msg = "give one boundary or six"
        raise ValueError(msg)
    lower, upper = _checks.corners(lower, upper)
    region = None
    for axis, plane in enumerate((XPlane, YPlane, ZPlane)):
        slab = +plane(lower[axis], boundary=kinds[2 * axis]) & -plane(
            upper[axis], boundary=kinds[2 * axis + 1]
        )
        region = slab if region is None else region & slab
    return region


class VoxelGrid:
    """A regular grid of materials, such as a CT phantom.

    ``materials`` is an integer array of shape (nx, ny, nz) indexing into
    ``palette``; an entry ``None`` of the palette is void. ``density`` optionally
    scales the material density of each voxel. With ``tracking="delta"`` particles
    fly through the grid with Woodcock tracking and never stop at voxel faces;
    ``"surface"`` steps from face to face.

    Fill a cell with the grid; ``grid.region()`` is the box it occupies, and the
    cell must not extend beyond it.
    """

    def __init__(
        self,
        lower: Sequence[float],
        upper: Sequence[float],
        materials: np.ndarray,
        palette: Sequence,
        density: np.ndarray | None = None,
        tracking: str = "delta",
    ):
        self.materials = np.asarray(materials)
        if self.materials.ndim != 3 or self.materials.dtype.kind not in "iu":
            msg = "materials must be a 3D integer array"
            raise ValueError(msg)
        if self.materials.size and not (
            self.materials.min() >= 0 and self.materials.max() < len(palette)
        ):
            msg = "materials holds indices outside the palette"
            raise ValueError(msg)
        self.density = None if density is None else np.asarray(density, dtype=float)
        if self.density is not None and (
            self.density.shape != self.materials.shape
            or not (self.density >= 0).all()
            or not np.isfinite(self.density).all()
        ):
            msg = "density must match materials, be finite and not negative"
            raise ValueError(msg)
        if tracking not in ("delta", "surface"):
            msg = "tracking must be 'delta' or 'surface'"
            raise ValueError(msg)
        self.lower, self.upper = _checks.corners(lower, upper)
        self.palette, self.tracking = list(palette), tracking

    @property
    def spacing(self) -> tuple[float, ...]:
        return tuple(
            (b - a) / n for a, b, n in zip(self.lower, self.upper, self.materials.shape)
        )

    def region(self, boundary: str | Sequence[str] = "transmission") -> Region:
        return box(self.lower, self.upper, boundary)


class Cell:
    """A region filled with a material, a :class:`VoxelGrid` or nothing (``None``).

    ``density`` multiplies the density of the material, and ``volume`` (cm3) turns
    cell tallies into volume averages when given. Assigning another ``region`` clears
    the volume.
    """

    def __init__(
        self,
        region: Region,
        fill=None,
        *,
        name: str = "",
        density: float = 1.0,
        volume: float | None = None,
    ):
        self.region, self.fill, self.name = region, fill, name
        self.density = _checks.not_negative(density, "density factor")
        self.volume = None if volume is None else _checks.positive(volume, "volume")

    @property
    def region(self) -> Region:
        return self._region

    @region.setter
    def region(self, region: Region) -> None:
        self._region, self.volume = region, None

    def __repr__(self) -> str:
        return f"Cell({self.name or hex(id(self))})"


def slabs(
    layers: Iterable[tuple[float, object]],
    *,
    start: float = 0.0,
    half_width: float | None = None,
    sides: str = "reflective",
) -> list[Cell]:
    """Stack of layers along z, given as (thickness, material), in vacuum.

    By default the sides are reflecting, which makes the layers infinitely wide.
    """
    half_width = 1000.0 if half_width is None else half_width
    x0, x1 = (XPlane(s * half_width, boundary=sides) for s in (-1, 1))
    y0, y1 = (YPlane(s * half_width, boundary=sides) for s in (-1, 1))
    layers = list(layers)
    if not layers:
        msg = "no layers given"
        raise ValueError(msg)
    cells = []
    z = start
    below = ZPlane(z, boundary="vacuum")
    for i, (thickness, material) in enumerate(layers):
        z += _checks.positive(thickness, "thickness")
        last = i == len(layers) - 1
        above = ZPlane(z, boundary="vacuum" if last else "transmission")
        cells.append(
            Cell(
                +below & -above & +x0 & -x1 & +y0 & -y1,
                fill=material,
                name=f"layer {i}",
                volume=4 * half_width**2 * thickness,
            )
        )
        below = above
    return cells
