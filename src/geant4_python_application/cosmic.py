"""Cosmic-ray muons at sea level: a source for ``Application.run`` and its live time.

The muons follow a published fit of the measured intensity, differential in energy and
zenith angle, so their number corresponds to a time::

    primaries, seconds = cosmic.muons(10_000, sphere=50, seed=1)
    events = app.run(primaries)
    counts_per_second = number_of_counts / seconds

Two fits are available. All values below are integrals of the formulas as coded here:

- ``"guan"`` (default): M. Guan et al., arXiv:1509.06176, eq. 3, a Gaisser formula
  modified for low energies and large zenith angles. The paper calls the energy "the
  muon energy"; it is taken as the total energy.
- ``"reyna"``: D. Reyna, arXiv:hep-ph/0604145, eqs. 2 and 3 with the "best fit"
  coefficients, stated to be valid for momenta from 1 GeV/c to 2000 GeV/c / cos(zenith).

=====================================================  ======  ======  ==============
integral                                               guan    reyna   measured
=====================================================  ======  ======  ==============
vertical, above 1 GeV/c, per m2 s sr                   60.4    70.2    70, or 10-15 %
                                                                       less [1]_
vertical, 0.576 to 404 GeV/c, per m2 s sr              71.4    81.0    68.1 [2]_
through a horizontal plane, above 100 MeV,             0.78    0.83    about 1 [1]_
per cm2 min
=====================================================  ======  ======  ==============

In the vertical direction ``"guan"`` stays within 17 % of the spectrum of [2]_ from 0.6
to 400 GeV/c, and ``"reyna"`` is up to 25 % above it. The two agree with each other
within 40 % for zenith angles up to 75 degrees and 3 GeV to 1 TeV, but differ by large
factors below 1 GeV at large angles, where neither was fitted to data and few muons
arrive. Take the difference between the two as the least uncertainty of a rate.

What is not included: altitude (the fits hold at sea level; at mountain altitude there
are more muons), the solar cycle, the geomagnetic latitude and the east-west effect, the
atmospheric pressure, the polarisation of the muons, several muons from one shower, and
the electrons, photons and neutrons that also reach the ground.

.. [1] Particle Data Group, Review of Particle Physics 2022, section 30.3.1.
.. [2] BESS-TeV at 30 m above sea level in Tsukuba, S. Haino et al.,
   arXiv:astro-ph/0403704, table 3 (sum of both charges).
"""

from __future__ import annotations

import math
import operator
from typing import Sequence

import awkward as ak
import numpy as np

from geant4_python_application import _random

__all__ = ["intensity", "muons", "rate"]

_MUON_MASS = 0.1056583755  # GeV, CODATA 2018 and PDG
_KEV_PER_GEV = 1e6
_ENERGY = (1e5, 1e10)  # keV: 100 MeV to 10 TeV
_ENERGY_LIMITS = (1e3, 1e11)  # keV: 1 MeV to 100 TeV; the fits mean nothing beyond
_CELLS = 400  # of the sampling table, in each direction


def _guan(total: np.ndarray, cosine: np.ndarray) -> np.ndarray:
    # cos(theta*), eq. 2: the zenith angle where the muon was produced, with the
    # curvature of the Earth. Coefficients of D. Chirkin, hep-ph/0407078, table 1.
    p1, p2, p3, p4, p5 = 0.102573, -0.068287, 0.958633, 0.0407253, 0.817285
    star = np.sqrt(
        (cosine**2 + p1**2 + p2 * cosine**p3 + p4 * cosine**p5) / (1 + p1**2 + p2 + p4)
    )
    # E * (1 + 3.64 / (E * star**1.29)) of eq. 3
    shifted = total + 3.64 / star**1.29
    x = 1.1 * total * star
    return 0.14 * shifted**-2.7 * (1 / (1 + x / 115) + 0.054 / (1 + x / 850))


def _reyna(total: np.ndarray, cosine: np.ndarray) -> np.ndarray:
    c1, c2, c3, c4, c5 = 0.00253, 0.2455, 1.288, -0.2555, 0.0209
    momentum = np.sqrt((total - _MUON_MASS) * (total + _MUON_MASS))
    # the intensity vanishes for zeta -> 0, where the logarithm does not exist
    zeta = np.maximum(momentum * cosine, 1e-12)
    y = np.log10(zeta)
    per_momentum = cosine**3 * c1 * zeta ** -(c2 + c3 * y + c4 * y**2 + c5 * y**3)
    return per_momentum * total / momentum  # dp/dE


_MODELS = {"guan": _guan, "reyna": _reyna}


def intensity(energy, cos_zenith=1.0, *, model: str = "guan") -> np.ndarray:
    """Muons of both charges per (cm2 s sr keV) at sea level.

    ``energy`` is the kinetic energy in keV, ``cos_zenith`` the cosine of the zenith
    angle (1: from straight above). Arrays are broadcast against each other.
    ``model`` is ``"guan"`` or ``"reyna"``, see the module's description.
    """
    if model not in _MODELS:
        msg = f"unknown muon model {model!r}: choose one of {sorted(_MODELS)}"
        raise ValueError(msg)
    energy = np.asarray(energy, dtype=float)
    cosine = np.asarray(cos_zenith, dtype=float)
    if not (np.isfinite(energy).all() and (energy > 0).all()):
        msg = "muon energies must be positive and finite, in keV"
        raise ValueError(msg)
    if not ((cosine >= 0) & (cosine <= 1)).all():
        msg = "cos_zenith must be between 0 (horizontal) and 1 (vertical)"
        raise ValueError(msg)
    total = energy / _KEV_PER_GEV + _MUON_MASS
    return _MODELS[model](total, cosine) / _KEV_PER_GEV


def rate(
    *,
    plane: Sequence[float] | None = None,
    sphere: float | None = None,
    energy: tuple[float, float] = _ENERGY,
    model: str = "guan",
) -> float:
    """Muons per second through a horizontal rectangle or a sphere.

    The arguments are those of :func:`muons`. To simulate a given time, use
    ``muons(round(rate(sphere=50) * seconds), sphere=50)``; the number of muons in a
    real measurement of that length fluctuates like a Poisson variable around it.
    """
    area, crossing = _surface(plane, sphere)
    return area * float(_table(crossing, energy, model)[2].sum())


def muons(
    n: int,
    *,
    plane: Sequence[float] | None = None,
    sphere: float | None = None,
    center: Sequence[float] = (0.0, 0.0, 0.0),
    energy: tuple[float, float] = _ENERGY,
    model: str = "guan",
    charge_ratio: float = 1.2766,
    down: str = "-z",
    seed: int | None = None,
) -> tuple[ak.Array, float]:
    """Return ``n`` muons, one per event, and the seconds they correspond to.

    Give one of the two surfaces where the muons start; the world must contain it:

    - ``sphere``: radius in cm of a sphere around ``center``. The muons start where they
      enter it, so everything inside sees the right flux from all sides. Prefer this,
      with the smallest sphere that holds the detector and all material around it that
      matters.
    - ``plane``: the two side lengths in cm of a horizontal rectangle around ``center``,
      along the two axes other than ``down``, in the order x, y, z. The muons cross it
      with the right rate, but a detector below it misses the slanted muons that pass
      beside the rectangle. Use it for a flat detector close below, or make it large.

    ``energy`` is the range of kinetic energy in keV, within 1 MeV to 100 TeV. Muons
    outside it are missing from the rate; by the ``"guan"`` fit 3.5 % of those crossing
    a plane are below the default minimum of 100 MeV. ``model`` is ``"guan"`` or
    ``"reyna"``, see the module's description. ``charge_ratio`` is mu+ over mu-, the
    same at all energies and angles; the default was measured by CMS from 5 to
    100 GeV/c (arXiv:1005.5332). It is lower at a few GeV where the geomagnetic cutoff
    is high: 1.21 over the BESS-TeV data named above. ``down`` is the direction of
    gravity: ``"-z"``, ``"+y"`` and so on. ``seed=None`` gives different muons in every
    call.

    The live time is ``n`` divided by :func:`rate`. The energies and angles follow the
    fit without binning.
    """
    n = operator.index(n)
    if n < 0:
        msg = "the number of muons must not be negative"
        raise ValueError(msg)
    if not 0 <= charge_ratio < math.inf:
        msg = "charge_ratio (mu+ over mu-) must be finite and not negative"
        raise ValueError(msg)
    if len(down) != 2 or down[0] not in "+-" or down[1] not in "xyz":
        msg = f"down must be '-z', '+z', '-y', '+y', '-x' or '+x', not {down!r}"
        raise ValueError(msg)
    center = np.asarray(center, dtype=float)
    if center.shape != (3,) or not np.isfinite(center).all():
        msg = "center must be three finite coordinates in cm"
        raise ValueError(msg)
    area, crossing = _surface(plane, sphere)
    log_energies, cosines, integral, bound = _table(crossing, energy, model)

    rng = _random.generator(seed, _random.MUONS)
    energies, cosine = _sample(rng, n, crossing, model, log_energies, cosines, bound)
    # In a frame where the third axis points up.
    sine = np.sqrt((1 - cosine) * (1 + cosine))
    phi = rng.uniform(0, 2 * math.pi, n)
    x, y = np.cos(phi), np.sin(phi)
    direction = np.stack([sine * x, sine * y, -cosine], axis=1)
    if sphere is None:
        position = np.zeros((n, 3))
        position[:, :2] = rng.uniform(-0.5, 0.5, (n, 2)) * plane
    else:
        # Uniform on the disc across the direction, then back along it to the sphere.
        across = np.stack([cosine * x, cosine * y, sine], axis=1)
        side = np.stack([-y, x, np.zeros(n)], axis=1)
        psi = rng.uniform(0, 2 * math.pi, (n, 1))
        r2 = rng.uniform(0, 1, (n, 1))
        position = sphere * (
            np.sqrt(r2) * (np.cos(psi) * across + np.sin(psi) * side)
            - np.sqrt(1 - r2) * direction
        )

    axis = "xyz".index(down[1])
    order = [0, 1]
    order.insert(axis, 2)
    if down[0] == "+":
        direction[:, 2] *= -1
        position[:, 2] *= -1
    direction = direction[:, order]
    position = position[:, order] + center
    positive = rng.uniform(0, 1 + charge_ratio, n) < charge_ratio
    primaries = ak.zip(
        {
            "particle": ak.Array(["mu-", "mu+"])[positive.astype(np.int64)],
            "energy": energies,
            "position": _vectors(position),
            "direction": _vectors(direction),
        },
        depth_limit=1,
    )
    return primaries, n / (area * float(integral.sum()))


def _vectors(values: np.ndarray) -> ak.Array:
    return ak.zip({name: values[:, i] for i, name in enumerate("xyz")})


def _surface(plane, sphere) -> tuple[float, bool]:
    """Area in cm2 that the muons see, and whether they cross it with a cosine."""
    if (plane is None) == (sphere is None):
        msg = (
            "give either plane=(length, length) or sphere=radius, in cm: "
            "the surface where the muons start"
        )
        raise ValueError(msg)
    if sphere is not None:
        if not 0 < sphere < math.inf:
            msg = "the radius of the sphere must be positive and finite, in cm"
            raise ValueError(msg)
        return math.pi * sphere**2, False
    if len(plane) != 2 or not all(0 < side < math.inf for side in plane):
        msg = "plane must be two positive and finite lengths in cm"
        raise ValueError(msg)
    return float(plane[0] * plane[1]), True


def _density(log_energy, cosine, crossing: bool, model: str) -> np.ndarray:
    """Muons per (cm2 s) and unit of ln(energy) and of the cosine."""
    energy = np.exp(log_energy)
    density = 2 * math.pi * energy * intensity(energy, cosine, model=model)
    return density * cosine if crossing else density


def _table(
    crossing: bool, energy: Sequence[float], model: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Edges in ln(energy) and cosine, integral and upper bound in every cell."""
    low, high = _ENERGY_LIMITS
    if len(energy) != 2 or not low <= energy[0] < energy[1] <= high:
        msg = (
            "energy must be (minimum, maximum) in keV with "
            f"{low:g} <= minimum < maximum <= {high:g}"
        )
        raise ValueError(msg)
    u = np.linspace(math.log(energy[0]), math.log(energy[1]), _CELLS + 1)
    c = np.linspace(0, 1, _CELLS + 1)
    f = _density(u[:, None], c[None, :], crossing, model)
    corners = np.stack([f[:-1, :-1], f[1:, :-1], f[:-1, 1:], f[1:, 1:]])
    integral = corners.mean(axis=0) * (u[1] - u[0]) * (c[1] - c[0])
    # The density is smooth; 2 % is far more than it can rise between the corners.
    return u, c, integral, 1.02 * corners.max(axis=0)


def _sample(
    rng: np.random.Generator,
    n: int,
    crossing: bool,
    model: str,
    u: np.ndarray,
    c: np.ndarray,
    bound: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Kinetic energies in keV and cosines, by rejection below the bound."""
    cumulative = np.cumsum(bound)
    energies, cosines = np.empty(n), np.empty(n)
    filled = 0
    while filled < n:
        size = int(1.1 * (n - filled)) + 100
        cell = np.searchsorted(
            cumulative, rng.uniform(0, cumulative[-1], size), side="right"
        )
        i, j = np.unravel_index(np.minimum(cell, bound.size - 1), bound.shape)
        log_energy = u[i] + rng.uniform(0, 1, size) * (u[1] - u[0])
        cosine = c[j] + rng.uniform(0, 1, size) * (c[1] - c[0])
        cosine = np.minimum(cosine, 1.0)
        keep = rng.uniform(0, 1, size) * bound[i, j] < _density(
            log_energy, cosine, crossing, model
        )
        log_energy, cosine = log_energy[keep][: n - filled], cosine[keep][: n - filled]
        stop = filled + len(cosine)
        energies[filled:stop] = np.exp(log_energy)
        cosines[filled:stop] = cosine
        filled = stop
    return np.clip(energies, math.exp(u[0]), math.exp(u[-1])), cosines
