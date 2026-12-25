"""Electric and magnetic field maps, from arrays or from files of field solvers."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

_LENGTHS = {"mm": 0.1, "cm": 1.0, "m": 100.0, "um": 1e-4, "in": 2.54}
_MAGNETIC = {"T": 1.0, "mT": 1e-3, "G": 1e-4, "gauss": 1e-4, "kG": 0.1}
_ELECTRIC = {"kV/cm": 1.0, "V/m": 1e-5, "V/cm": 1e-3, "kV/m": 1e-2, "kV/mm": 10.0}
_ELECTRIC.update({"V/mm": 1e-2, "MV/m": 10.0})


class FieldMap:
    """Field values on a regular grid, with linear interpolation, and zero outside.

    ``x``, ``y``, ``z`` are the equally spaced coordinates of the points in cm.
    ``magnetic`` in tesla and ``electric`` in kV/cm have the shape (nx, ny, nz, 3). The map
    can be placed anywhere: ``position`` (cm) is where its origin goes, and ``rotation`` a
    3x3 matrix that turns it, together with the field vectors.

    The field drops to zero abruptly at the edge of the map, so the map should reach out to
    where the field is weak. Charged particles make steps no longer than the smallest
    distance between points, everywhere in the world, so a very fine map costs time.
    """

    def __init__(
        self,
        x,
        y,
        z,
        *,
        magnetic=None,
        electric=None,
        position=(0.0, 0.0, 0.0),
        rotation=None,
    ):
        self.axes = tuple(np.asarray(a, dtype=float) for a in (x, y, z))
        for name, axis in zip("xyz", self.axes):
            if axis.ndim != 1 or len(axis) < 2:
                message = f"{name} needs at least two points"
                raise ValueError(message)
            steps = np.diff(axis)
            if not steps[0] > 0 or not np.allclose(steps, steps[0], rtol=1e-3, atol=0):
                message = f"the points along {name} must ascend in equal steps"
                raise ValueError(message)
        shape = (*(len(axis) for axis in self.axes), 3)
        if magnetic is None and electric is None:
            message = "a field map needs a magnetic or an electric field"
            raise ValueError(message)
        fields = {"magnetic": magnetic, "electric": electric}
        for name, field in fields.items():
            if field is None:
                continue
            field = np.asarray(field, dtype=float)
            if field.shape != shape:
                message = f"the {name} field has shape {field.shape}, not {shape}"
                raise ValueError(message)
            if not np.all(np.isfinite(field)):
                message = f"the {name} field has points without a value"
                raise ValueError(message)
            fields[name] = field
        self.magnetic, self.electric = fields["magnetic"], fields["electric"]
        self.position = tuple(float(p) for p in position)
        self.rotation = rotation_matrix(rotation)

    @classmethod
    def cylindrical(
        cls, r, z, *, magnetic=None, electric=None, points=None, **placement
    ):
        """Map with rotational symmetry around z, from values at (r, z).

        The fields have the shape (nr, nz, 2), with the radial and the axial component.
        ``r`` starts at 0. The map is a cube around the axis with ``points`` points along x
        and y, by default as fine as ``r``.
        """
        r, z = np.asarray(r, dtype=float), np.asarray(z, dtype=float)
        if r.ndim != 1 or len(r) < 2 or r[0] != 0 or not np.all(np.diff(r) > 0):
            message = "r must ascend from 0"
            raise ValueError(message)
        points = 2 * len(r) - 1 if points is None else points
        x = np.linspace(-r[-1], r[-1], points)
        xx, yy = np.meshgrid(x, x, indexing="ij")
        radius = np.hypot(xx, yy)
        inside = radius <= r[-1] * (1 + 1e-12)
        with np.errstate(invalid="ignore", divide="ignore"):
            unit = np.nan_to_num(np.stack([xx, yy], axis=-1) / radius[..., None])
        fields = {}
        for name, field in (("magnetic", magnetic), ("electric", electric)):
            if field is None:
                continue
            field = np.asarray(field, dtype=float)
            if field.shape != (len(r), len(z), 2):
                message = (
                    f"the {name} field has shape {field.shape}, "
                    f"not {(len(r), len(z), 2)}"
                )
                raise ValueError(message)
            result = np.zeros((points, points, len(z), 3))
            for k in range(len(z)):
                radial = np.interp(radius, r, field[:, k, 0]) * inside
                result[:, :, k, :2] = radial[..., None] * unit
                result[:, :, k, 2] = np.interp(radius, r, field[:, k, 1]) * inside
            fields[name] = result
        return cls(x, x, z, **fields, **placement)

    @classmethod
    def from_points(
        cls, points, *, magnetic=None, electric=None, spacing=None, **placement
    ):
        """Map from values at any points (n, 3) in cm, with field values (n, 3).

        Points of a regular grid can come in any order. Other points, such as the nodes of
        a finite-element mesh, need ``spacing`` (cm), the step of the grid that they are
        interpolated to with scipy. Places outside of all points get no field.
        """
        points = np.asarray(points, dtype=float)
        if points.ndim != 2 or points.shape[1] != 3:
            message = "points must have the shape (n, 3)"
            raise ValueError(message)
        fields = {
            name: np.asarray(field, dtype=float)
            for name, field in (("magnetic", magnetic), ("electric", electric))
            if field is not None
        }
        for name, field in fields.items():
            if field.shape != points.shape:
                message = f"the {name} field needs one vector for each point"
                raise ValueError(message)
        if spacing is None:
            axes, indices = zip(*(_grid_axis(points[:, i], "xyz"[i]) for i in range(3)))
            shape = tuple(len(axis) for axis in axes)
            flat = np.ravel_multi_index(indices, shape)
            if len(flat) != np.prod(shape) or len(np.unique(flat)) != len(flat):
                message = (
                    f"{len(points)} points do not fill a grid of {shape} points; "
                    "give a spacing to interpolate them to one"
                )
                raise ValueError(message)
            for name, field in fields.items():
                grid = np.empty_like(field)
                grid[flat] = field
                fields[name] = grid.reshape(*shape, 3)
            return cls(*axes, **fields, **placement)

        try:
            from scipy.interpolate import LinearNDInterpolator
        except ImportError as error:
            message = "scattered points need scipy: pip install scipy"
            raise ImportError(message) from error
        low, high = points.min(axis=0), points.max(axis=0)
        axes = [
            np.linspace(a, b, max(int(np.ceil((b - a) / s - 1e-9)) + 1, 2))
            for a, b, s in zip(low, high, np.broadcast_to(spacing, 3))
        ]
        grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
        for name, field in fields.items():
            fields[name] = LinearNDInterpolator(points, field, fill_value=0.0)(grid)
        return cls(*axes, **fields, **placement)

    def _native(self):
        return (
            [10 * float(axis[0]) for axis in self.axes],  # cm to mm
            [10 * float(axis[-1] - axis[0]) / (len(axis) - 1) for axis in self.axes],
            [len(axis) for axis in self.axes],
            [] if self.magnetic is None else self.magnetic.ravel().tolist(),
            [] if self.electric is None else self.electric.ravel().tolist(),
            [10 * p for p in self.position],
            self.rotation.tolist(),
        )


def _grid_axis(values, name):
    """Coordinates of a grid along one axis, and the index of each point on it."""
    extent = np.ptp(values)
    order = np.sort(values)
    # files round their coordinates, so close ones are the same
    new = np.diff(order) > 1e-4 * extent / max(len(values) ** (1 / 3), 1)
    groups = np.split(order, np.flatnonzero(new) + 1)
    axis = np.array([group.mean() for group in groups])
    if len(axis) < 2:
        message = f"all points have the same {name}; a map needs a volume"
        raise ValueError(message)
    axis = np.linspace(axis[0], axis[-1], len(axis)) if _equal(axis) else axis
    middle = 0.5 * (axis[1:] + axis[:-1])
    return axis, np.searchsorted(middle, values)


def _equal(axis) -> bool:
    return np.allclose(np.diff(axis), np.ptp(axis) / (len(axis) - 1), rtol=1e-2)


def rotation_matrix(rotation) -> np.ndarray:
    """A proper rotation as a 3x3 array; ``None`` is no rotation."""
    if rotation is None:
        return np.eye(3)
    matrix = np.asarray(rotation, dtype=float)
    if (
        matrix.shape != (3, 3)
        or not np.allclose(matrix @ matrix.T, np.eye(3), atol=1e-6)
        or np.linalg.det(matrix) < 0
    ):
        message = "rotation must be a 3x3 rotation matrix"
        raise ValueError(message)
    # as exact as Geant4 wants it
    u, _, v = np.linalg.svd(matrix)
    return u @ v


def read_map(
    path: str | Path,
    *,
    kind: str | None = None,
    length_unit: str | None = None,
    field_unit: str | None = None,
    columns=None,
    spacing=None,
    position=(0.0, 0.0, 0.0),
    rotation=None,
) -> FieldMap:
    """Read a table with one point per line: x, y, z and the three field components.

    This is what COMSOL, OPERA, CST and similar programs export. Lines that are not numbers
    are skipped; units in them are understood where they are written like ``mf.Bx (T)``,
    ``Length unit: mm`` or ``x [mm]``. ``kind`` is ``"magnetic"`` or ``"electric"``. All
    that is not found in the file has to be given. ``columns`` are the positions of the six
    columns, from 0, if they are not the first six.

    Points that the solver left empty (NaN) get no field. See ``FieldMap.from_points`` for
    ``spacing``, which points that are not on a regular grid need.
    """
    rows, header = [], []
    with Path(path).open(errors="replace") as file:
        for line in file:
            fields = re.split(r"[\s,;]+", line.strip())
            try:
                rows.append([float(field) for field in fields if field])
            except ValueError:
                header.append(line)
    rows = [row for row in rows if row]
    width = max(map(len, rows), default=0)
    # headers of some programs have lines with a few numbers, such as the size of the grid
    table = np.array([row for row in rows if len(row) == width])
    columns = list(range(6)) if columns is None else list(columns)
    if len(columns) != 6 or width <= max(columns):
        message = (
            f"{path} has {width} columns of numbers; needed are x, y, z and three "
            "components of the field"
        )
        raise ValueError(message)
    if len(rows) - len(table) > 10:
        message = f"the lines of {path} have different numbers of columns"
        raise ValueError(message)
    text = "".join(header)

    units = re.findall(r"[(\[]\s*([A-Za-z]+(?:/[a-z]+)?)\s*[)\]]", text)
    if length_unit is None:
        match = re.search(r"length unit:?[\s,]*([a-z]+)", text, re.IGNORECASE)
        found = {match[1]} if match else {u for u in units if u in _LENGTHS}
        length_unit = _only(found, "length_unit", _LENGTHS, path)
    if field_unit is None:
        known = {**_MAGNETIC, **_ELECTRIC}
        found = {u for u in units if u in known}
        field_unit = _only(found, "field_unit", known, path)
    if length_unit not in _LENGTHS:
        message = f"length_unit must be one of {', '.join(_LENGTHS)}"
        raise ValueError(message)
    detected = (
        "magnetic"
        if field_unit in _MAGNETIC
        else "electric"
        if field_unit in _ELECTRIC
        else None
    )
    if detected is None:
        message = f"field_unit must be one of {', '.join([*_MAGNETIC, *_ELECTRIC])}"
        raise ValueError(message)
    if kind not in {None, detected}:
        message = f"{field_unit} is the unit of a field that is not {kind}"
        raise ValueError(message)

    points = table[:, columns[:3]] * _LENGTHS[length_unit]
    scale = _MAGNETIC[field_unit] if detected == "magnetic" else _ELECTRIC[field_unit]
    values = table[:, columns[3:]] * scale
    values = np.where(np.isfinite(values).all(axis=1, keepdims=True), values, 0.0)
    return FieldMap.from_points(
        points,
        **{detected: values},
        spacing=spacing,
        position=position,
        rotation=rotation,
    )


def _only(found, argument, known, path):
    if len(found) != 1:
        message = (
            f"cannot tell the unit from {path}; set {argument} ({', '.join(known)})"
        )
        raise ValueError(message)
    return found.pop()
