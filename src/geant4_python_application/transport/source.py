"""Particle sources."""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np

from geant4_python_application import _transport
from geant4_python_application.transport import _checks


class Source:
    """Where particles start, in which direction and with what energy.

    Choose the position with one of the class methods, the direction with
    ``direction`` (``None``: isotropic) and optionally ``angle`` (half-opening of a
    cone in degrees), and the energy with ``energy``: a number in eV, or one of
    :func:`discrete`, :func:`histogram`, :func:`tabular`, :func:`watt`,
    :func:`maxwell`. In multigroup problems the energy is a group index, or
    ``discrete(groups, probabilities)``.
    """

    def __init__(self, energy=None, direction=None, angle: float = 0.0):
        if not 0 <= angle <= 180:
            msg = "the angle must be between 0 and 180 degrees"
            raise ValueError(msg)
        if direction is None:
            if angle:
                msg = "an angle needs the direction of the cone"
                raise ValueError(msg)
        else:
            direction = _checks.direction(direction, "direction")
        self._energy = energy
        self._direction = direction
        self._angle = float(angle)
        self._space = ("point", (0.0, 0.0, 0.0))
        self._arrays: tuple = ()

    @property
    def is_isotropic(self) -> bool:
        return self._direction is None and not (
            self._arrays and self._arrays[1] is not None
        )

    @property
    def misses_detectors(self) -> bool:
        """Whether its direct flux at a point is neither zero nor easy to calculate."""
        if self._arrays:
            return self._direction is not None or self._arrays[1] is not None
        return self._direction is not None and (
            self._angle > 0 or self._space[0] != "point"
        )

    @classmethod
    def point(cls, position: Sequence[float] = (0, 0, 0), **kwargs) -> Source:
        source = cls(**kwargs)
        source._space = ("point", _checks.vector(position, "position"))
        return source

    @classmethod
    def box(cls, lower: Sequence[float], upper: Sequence[float], **kwargs) -> Source:
        source = cls(**kwargs)
        lower, upper = _checks.corners(lower, upper)
        center = tuple((a + b) / 2 for a, b in zip(lower, upper))
        half = tuple((b - a) / 2 for a, b in zip(lower, upper))
        source._space = ("box", center, half)
        return source

    @classmethod
    def sphere(
        cls,
        r: float,
        center: Sequence[float] = (0, 0, 0),
        inner: float = 0.0,
        **kwargs,
    ) -> Source:
        source = cls(**kwargs)
        center = _checks.vector(center, "centre")
        source._space = ("shell", center, *_radii(inner, r))
        return source

    @classmethod
    def cylinder(
        cls,
        r: float,
        height: float,
        center: Sequence[float] = (0, 0, 0),
        axis: Sequence[float] = (0, 0, 1),
        inner: float = 0.0,
        **kwargs,
    ) -> Source:
        """Uniform in a cylinder; ``height=0`` makes it a disc."""
        source = cls(**kwargs)
        center, axis = _checks.vector(center, "centre"), _checks.direction(axis, "axis")
        height = _checks.not_negative(height, "height")
        source._space = ("cylinder", center, axis, *_radii(inner, r), height)
        return source

    @classmethod
    def particles(
        cls,
        positions,
        directions=None,
        energies=None,
        weights=None,
        **kwargs,
    ) -> Source:
        """Explicit particles, for example a recorded phase space.

        History ``i`` starts from particle ``i`` modulo the number of particles.
        """
        source = cls(**kwargs)
        positions = np.asarray(positions, dtype=float).reshape(-1, 3)
        if directions is not None:
            directions = np.asarray(directions, dtype=float).reshape(-1, 3)
            if not (np.isfinite(directions).all() and directions.any(axis=1).all()):
                msg = "directions must be finite and not zero"
                raise ValueError(msg)
        if not np.isfinite(positions).all():
            msg = "positions must be finite"
            raise ValueError(msg)
        energies, weights = (
            None if x is None else np.asarray(x, dtype=float)
            for x in (energies, weights)
        )
        source._arrays = (positions, directions, energies, weights)
        return source

    def _build(self, groups: int | None = None) -> _transport.Source:
        """``groups``: number of energy groups in multigroup problems."""
        multigroup = groups is not None
        native = _transport.Source()
        if self._arrays:
            r, u, e, w = self._arrays
            e = [] if e is None else np.broadcast_to(e, len(r)).astype(float)
            w = [] if w is None else np.broadcast_to(w, len(r)).astype(float)
            if len(w) and not (np.isfinite(w).all() and (w > 0).all()):
                msg = "source weights must be positive"
                raise ValueError(msg)
            e = _group_centres(e, groups) if multigroup else _energies(e)
            native.particles(r.ravel(), [] if u is None else u.ravel(), e, w)
        else:
            getattr(native, self._space[0])(*self._space[1:])
        if self._direction is None:
            native.isotropic()
        elif self._angle > 0:
            native.cone(self._direction, math.cos(math.radians(self._angle)))
        else:
            native.beam(self._direction)
        energy = self._energy
        if energy is None:
            if not self._arrays or self._arrays[2] is None:
                if not multigroup:
                    msg = "the source needs an energy"
                    raise ValueError(msg)
                energy = 0
        if energy is not None:
            if not isinstance(energy, tuple):
                energy = discrete([energy])
            kind, *args = energy
            if multigroup:
                if kind != "discrete":
                    msg = "multigroup sources take group indices"
                    raise ValueError(msg)
                args[0] = _group_centres(args[0], groups)
            elif kind not in ("watt", "maxwell"):
                _energies(args[0])
            if kind in ("watt", "maxwell"):
                getattr(native, kind)(*args)
            else:
                native.energy(kind, *args)
        native.finalize()
        return native


def _radii(inner: float, outer: float) -> tuple[float, float]:
    if not 0 <= inner <= outer < math.inf:
        msg = "the radii must fulfil 0 <= inner <= outer"
        raise ValueError(msg)
    return float(inner), float(outer)


def _energies(values):
    if len(values) and not (np.isfinite(values).all() and np.min(values) >= 0):
        msg = "source energies must be finite and not negative"
        raise ValueError(msg)
    return values


def _group_centres(values, groups: int) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    if not np.isin(np.floor(values), np.arange(groups)).all():
        msg = f"source groups must be between 0 and {groups - 1}"
        raise ValueError(msg)
    return np.floor(values) + 0.5


def _weights(values) -> list[float]:
    return [_checks.not_negative(x, "source probability") for x in values]


def discrete(energies, probabilities=None) -> tuple:
    """Lines at the given energies."""
    energies = [_checks.number(e, "source energy") for e in energies]
    if probabilities is None:
        probabilities = [1.0] * len(energies)
    return "discrete", energies, _weights(probabilities)


def histogram(edges, density) -> tuple:
    """Piecewise constant probability density between ``edges``."""
    return "histogram", _checks.ascending(edges, "edges"), _weights(density)


def tabular(energies, density) -> tuple:
    """Piecewise linear probability density."""
    return "tabular", _checks.ascending(energies, "energies"), _weights(density)


def watt(a: float = 0.988e6, b: float = 2.249e-6) -> tuple:
    """Watt fission spectrum exp(-E/a) sinh(sqrt(b E)); defaults: thermal U-235."""
    return "watt", _checks.positive(a, "Watt a"), _checks.not_negative(b, "Watt b")


def maxwell(temperature: float) -> tuple:
    """Maxwell fission spectrum sqrt(E) exp(-E/T) with T in eV."""
    return "maxwell", _checks.positive(temperature, "temperature")
