"""Tallies and the statistical assessment of their results."""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np

from geant4_python_application.transport import _checks
from geant4_python_application.transport.geometry import Cell, Surface

SCORES = (
    "flux",
    "total",
    "scatter",
    "absorption",
    "fission",
    "nu-fission",
    "heating",
)


class Mesh:
    """Regular Cartesian mesh from ``lower`` to ``upper`` (cm) with ``shape`` bins."""

    def __init__(
        self, lower: Sequence[float], upper: Sequence[float], shape: Sequence[int]
    ):
        self.lower, self.upper = _checks.corners(lower, upper)
        self.shape = tuple(_checks.count(n, "a number of bins") for n in shape)
        if len(self.shape) != 3 or math.prod(self.shape) >= 1 << 31:
            msg = "shape needs three numbers of bins, with a product below 2^31"
            raise ValueError(msg)

    @property
    def spacing(self) -> tuple[float, ...]:
        return tuple((b - a) / n for a, b, n in zip(self.lower, self.upper, self.shape))

    @property
    def voxel_volume(self) -> float:
        return float(np.prod(self.spacing))

    @property
    def edges(self) -> tuple[np.ndarray, ...]:
        return tuple(
            np.linspace(a, b, n + 1)
            for a, b, n in zip(self.lower, self.upper, self.shape)
        )


class Tally:
    """A quantity to estimate, per source particle.

    Create one with :meth:`cell`, :meth:`mesh`, :meth:`surface`, :meth:`detector`
    or :meth:`everywhere`. All of them accept

    - ``energy``: ascending bin edges in eV (multigroup: group boundaries, for
      example ``range(n_groups + 1)`` for one bin per group);
    - ``response``: ``(energies, values)``, a function of energy multiplied with
      the score, such as flux-to-dose coefficients (linear interpolation, zero
      outside);
    - ``derivatives``: also estimate the derivative with respect to every
      parameter of the simulation, in the same run.

    ``flux`` is the track length (particle cm), divided by the volume where that
    is known (meshes, and cells with a ``volume``); reaction scores are reactions
    per source particle, treated in the same way; ``heating`` is in eV. Energy bins and
    responses refer to the energy of the particle before a collision.
    """

    def __init__(
        self,
        kind: str,
        score: str,
        *,
        name: str = "",
        energy=None,
        response=None,
        derivatives: bool = False,
        estimator: str = "track-length",
    ):
        if estimator not in ("track-length", "collision"):
            msg = "estimator must be 'track-length' or 'collision'"
            raise ValueError(msg)
        self.kind, self.score, self.name = kind, score, name or f"{kind} {score}"
        self.energy = []
        if energy is not None:
            self.energy = _checks.ascending(energy, "energy bin edges")
        self.response: tuple[list[float], list[float]] = ([], [])
        if response is not None:
            x, y = response
            x = _checks.ascending(x, "energies of the response")
            y = [_checks.number(v, "response") for v in y]
            if len(x) != len(y):
                msg = "the response needs as many values as energies"
                raise ValueError(msg)
            self.response = (x, y)
        self.derivatives, self.estimator = derivatives, estimator
        self.cells: list[Cell] = []
        self.surfaces: list[Surface] = []
        self.points: list[tuple[float, ...]] = []
        self.exclusion = 0.0
        self.collided_only = False
        self.mesh_grid: Mesh | None = None

    @classmethod
    def cell(cls, cells, score: str = "flux", **kwargs) -> Tally:
        tally = cls("cell", _checked(score), **kwargs)
        tally.cells = _distinct([cells] if isinstance(cells, Cell) else cells, "cells")
        return tally

    @classmethod
    def mesh(cls, mesh: Mesh, score: str = "flux", **kwargs) -> Tally:
        tally = cls("mesh", _checked(score), **kwargs)
        tally.mesh_grid = mesh
        return tally

    @classmethod
    def everywhere(cls, score: str = "absorption", **kwargs) -> Tally:
        return cls("global", _checked(score), **kwargs)

    @classmethod
    def surface(cls, surfaces, **kwargs) -> Tally:
        """Particles crossing surfaces; the last axis is (positive, negative) direction.

        Crossings count where the surface bounds a cell. A particle that is reflected
        counts once, in the direction in which it arrives, and one that passes a
        periodic boundary only at the plane where it leaves.
        """
        tally = cls("surface", "current", **kwargs)
        surfaces = [surfaces] if isinstance(surfaces, Surface) else surfaces
        tally.surfaces = _distinct(surfaces, "surfaces")
        return tally

    @classmethod
    def detector(
        cls, points, exclusion: float = 0.0, *, collided_only: bool = False, **kwargs
    ) -> Tally:
        """Flux at points (1/cm2), estimated from every emission and collision.

        Every collision contributes the probability of flying to the detector
        without interacting, so a detector scores even if no particle ever reaches
        it. The estimate has infinite variance if particles collide arbitrarily
        close to the point: give such detectors an ``exclusion`` radius (cm), in
        which the flux is averaged assuming a uniform medium.

        Particles that fly straight from the source to a detector can only be counted
        for isotropic sources and for beams from a point (which miss it). For other
        sources, ask for the flux of particles that have collided with
        ``collided_only=True``, and add the direct flux yourself.
        """
        tally = cls("point", "flux", **kwargs)
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        if not len(points) or not np.isfinite(points).all():
            msg = "a detector needs points with finite coordinates"
            raise ValueError(msg)
        tally.points = [tuple(p) for p in points.tolist()]
        tally.exclusion = _checks.not_negative(exclusion, "exclusion radius")
        tally.collided_only = bool(collided_only)
        return tally

    @property
    def shape(self) -> tuple[int, ...]:
        energy = (len(self.energy) - 1,) if self.energy else ()
        if self.kind == "mesh":
            return (*self.mesh_grid.shape, *energy)
        if self.kind == "surface":
            return (len(self.surfaces), 2, *energy)
        if self.kind == "global":
            return energy
        return (len(self.cells or self.points), *energy)

    @property
    def _volumes(self):
        if self.kind == "mesh":
            return self.mesh_grid.voxel_volume
        if self.kind == "cell" and any(c.volume for c in self.cells):
            volumes = np.array([c.volume or 1.0 for c in self.cells])
            return volumes[:, None] if self.energy else volumes
        return 1.0


def _distinct(items, what: str) -> list:
    items = list(items)
    if not items or len({id(x) for x in items}) < len(items):
        msg = f"a tally needs {what}, each of them once"
        raise ValueError(msg)
    return items


def _checked(score: str) -> str:
    if score not in SCORES:
        msg = f"score must be one of {SCORES}"
        raise ValueError(msg)
    return score


class Estimate:
    """An array of estimates with their standard deviations."""

    def __init__(self, mean: np.ndarray, std_dev: np.ndarray):
        self.mean, self.std_dev = mean, std_dev

    @property
    def relative_error(self) -> np.ndarray:
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(self.mean != 0, self.std_dev / np.abs(self.mean), np.inf)

    def __repr__(self) -> str:
        if np.size(self.mean) == 1:
            return f"{np.ravel(self.mean)[0]:.6g} +- {np.ravel(self.std_dev)[0]:.2g}"
        return f"Estimate(shape={np.shape(self.mean)})"


def _estimate(moments: np.ndarray, n: int) -> Estimate:
    mean = moments[..., 0] / n
    variance = np.maximum(moments[..., 1] / n - mean**2, 0) / max(n - 1, 1)
    return Estimate(mean, np.sqrt(variance))


def variance_of_variance(moments: np.ndarray, n: int) -> np.ndarray:
    """Relative variance of the estimated variance, from sums of powers of the scores."""
    s1, s2, s3, s4 = np.moveaxis(moments, -1, 0)
    numerator = s4 - 4 * s1 * s3 / n + 6 * s2 * s1**2 / n**2 - 3 * s1**4 / n**3
    denominator = (s2 - s1**2 / n) ** 2
    # equal scores have no spread to judge
    spread = s2 - s1**2 / n > 1e-12 * np.maximum(s2, 1e-300)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(spread, numerator / denominator - 1 / n, 0.0)


def tail_slope(largest: Sequence[float]) -> float:
    """Exponent n of a power law tail x^-n fitted to the largest scores.

    The variance is finite only for n > 3. Bounded distributions give large values,
    reported as 10; NaN means there were too few scores to tell.
    """
    x = np.sort(np.asarray(largest, dtype=float))[::-1]
    if len(x) < 25:
        return float("nan")
    # Hill estimator of the tail index
    xi = float(np.mean(np.log(x[:-1] / x[-1])))
    return 10.0 if xi < 1 / 9 else 1 + 1 / xi


class TallyResult(Estimate):
    """Estimates of a tally, and evidence on whether to trust them.

    ``derivatives[i]`` is the derivative with respect to the logarithm of parameter
    ``i``: the change of the result per relative change of the parameter.
    """

    def __init__(
        self,
        tally: Tally,
        moments,
        total,
        largest,
        n: int,
        trend: list,
        correlation: tuple | None = None,
    ):
        """``correlation``: factors on the errors of the bins and of the total, for
        results of criticality calculations, whose samples are cycles."""
        self._samples = "histories" if correlation is None else "active cycles"
        self.tally, self.histories = tally, n
        self._correlation = (
            (np.ones(tally.shape), 1.0) if correlation is None else correlation
        )
        self._moments, self._total, self._largest = moments, np.array(total), largest
        block = int(np.prod(tally.shape, dtype=int))
        blocks = moments.reshape(-1, block, 4)
        estimates = []
        for b in blocks:
            e = _estimate(b.reshape(*tally.shape, 4), n)
            estimates.append(
                Estimate(e.mean / tally._volumes, e.std_dev / tally._volumes)
            )
        factor = np.reshape(self._correlation[0], tally.shape)
        super().__init__(estimates[0].mean, estimates[0].std_dev * factor)
        self.derivatives: list[Estimate] = estimates[1:]
        self.trend = trend

    @property
    def variance_of_variance(self) -> np.ndarray:
        block = int(np.prod(self.tally.shape, dtype=int))
        moments = self._moments[:block].reshape(*self.tally.shape, 4)
        return variance_of_variance(moments, self.histories)

    @property
    def total(self) -> Estimate:
        """Sum over all bins, not divided by any volume."""
        total = _estimate(self._total, self.histories)
        return Estimate(total.mean, total.std_dev * self._correlation[1])

    @property
    def tail_slope(self) -> float:
        return tail_slope(self._largest)

    @property
    def sensitivities(self) -> list[Estimate]:
        """Relative change of the result per relative change of each parameter.

        The error neglects the correlation between the result and its derivative.
        """
        out = []
        with np.errstate(divide="ignore", invalid="ignore"):
            for d in self.derivatives:
                s = d.mean / self.mean
                error = np.hypot(d.std_dev / self.mean, s * self.std_dev / self.mean)
                out.append(Estimate(s, error))
        return out

    def checks(self) -> dict[str, bool]:
        """Ten statistical checks on the sum over all bins, after those of MCNP.

        They catch most undersampled results; passing them is not a proof. The
        trends are judged over the second half of the run; all checks fail if it had
        too few steps (runs of fewer than 4000 histories). They do not apply to
        criticality calculations, whose cycles are all alike.

        The two checks of the figure of merit depend on the elapsed time: other work
        on the computer can make them fail, above all in runs of less than a second.
        """
        limit = 0.05 if self.tally.kind == "point" else 0.1
        n = np.array([t[0] for t in self.trend], dtype=float)
        mean, error, vov, fom = (
            np.array([t[i] for t in self.trend]) for i in range(1, 5)
        )
        half = n >= n[-1] / 2 if len(n) else np.array([], dtype=bool)
        enough = half.sum() >= 4 and mean[-1] != 0
        out = dict.fromkeys(
            (
                "mean has no trend",
                "error is small",
                "error decreases",
                "error falls as 1/sqrt(N)",
                "variance of variance is small",
                "variance of variance decreases",
                "variance of variance falls as 1/N",
                "figure of merit is constant",
                "figure of merit has no trend",
                "tail slope exceeds 3",
            ),
            False,
        )
        if not enough:
            return out
        n, mean, error, vov, fom = (x[half] for x in (n, mean, error, vov, fom))
        steps = np.sign(np.diff(mean))
        out["mean has no trend"] = bool(
            not (np.all(steps > 0) or np.all(steps < 0))
            or abs(mean[-1] - mean[0]) < error[0] * abs(mean[-1])
        )
        out["error is small"] = bool(error[-1] < limit)
        out["error decreases"] = bool(error[-1] <= error[0])
        out["error falls as 1/sqrt(N)"] = bool(
            np.all(np.abs(error * np.sqrt(n) / (error[-1] * np.sqrt(n[-1])) - 1) < 0.2)
        )
        out["variance of variance is small"] = bool(vov[-1] < 0.1)
        out["variance of variance decreases"] = bool(vov[-1] <= vov[0] * 1.001)
        product = vov * n
        flat = product[-1] < 1e-9 or np.all(np.abs(product / product[-1] - 1) < 0.5)
        out["variance of variance falls as 1/N"] = bool(flat)
        out["figure of merit is constant"] = bool(
            np.all(np.abs(fom / fom.mean() - 1) < 0.3)
        )
        steps = np.sign(np.diff(fom))
        out["figure of merit has no trend"] = bool(
            not np.all(steps < 0) or fom[-1] > 0.9 * fom[0]
        )
        slope = self.tail_slope
        # scores that never vary have no tail
        out["tail slope exceeds 3"] = bool(
            slope > 3 or (np.isnan(slope) and vov[-1] == 0)
        )
        return out

    def summary(self) -> str:
        total = self.total
        lines = [
            f"{self.tally.name}: {total} per source particle, "
            f"{self.histories} {self._samples}"
        ]
        if self.trend:
            lines.append(
                f"  relative error {float(total.relative_error):.2%}, "
                f"variance of variance {self.trend[-1][3]:.2g}, "
                f"tail slope {self.tail_slope:.3g}, "
                f"figure of merit {self.trend[-1][4]:.3g}/s"
            )
            checks = self.checks().items()
            lines += [f"  [{'x' if ok else ' '}] {c}" for c, ok in checks]
        return "\n".join(lines)
