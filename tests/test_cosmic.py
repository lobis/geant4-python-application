from __future__ import annotations

import awkward as ak
import numpy as np
import pytest

from geant4_python_application import Application, cosmic

MUON_MASS = 0.10566  # GeV

# Vertical intensity at sea level measured by BESS-TeV in Tsukuba, S. Haino et al.,
# arXiv:astro-ph/0403704, table 3: momentum in GeV/c, mu+ and mu- per (m2 sr s GeV/c).
BESS = np.array(
    [
        (0.599, 13.4, 12.5),
        (1.01, 11.6, 10.0),
        (3.08, 4.62, 3.69),
        (10.1, 0.567, 0.454),
        (29.7, 0.0452, 0.0348),
        (98.0, 1.55e-3, 1.17e-3),
        (286.0, 5.58e-5, 4.13e-5),
    ]
)


def trapezoid(y, x, axis=-1):
    y = np.moveaxis(y, axis, -1)
    return ((y[..., 1:] + y[..., :-1]) / 2 * np.diff(x)).sum(axis=-1)


def flux(weight, energy=(1e5, 1e10), model="guan"):
    """Integral of the intensity times weight(cosine) over the hemisphere, per cm2 s."""
    e, c = np.geomspace(*energy, 1501), np.linspace(0, 1, 701)
    spectrum = trapezoid(
        cosmic.intensity(e[:, None], c, model=model) * e[:, None], np.log(e), axis=0
    )
    return 2 * np.pi * trapezoid(spectrum * weight(c), c)


def arrays(primaries):
    position, direction = (
        np.stack([ak.to_numpy(primaries[name][x]) for x in "xyz"], axis=1)
        for name in ("position", "direction")
    )
    return position, direction, ak.to_numpy(primaries.energy)


def crossings(position, direction, axis, center, half):
    """Which straight lines cross the rectangle normal to an axis."""
    path = (center[axis] - position[:, axis]) / direction[:, axis]
    inside = path >= 0
    for i in range(3):
        if i != axis:
            at = position[:, i] + path * direction[:, i]
            inside &= np.abs(at - center[i]) < half
    return np.count_nonzero(inside)


def hits_sphere(position, direction, radius):
    along = (position * direction).sum(axis=1)
    distance2 = (position**2).sum(axis=1) - along**2
    return np.count_nonzero((distance2 < radius**2) & (along < 0))


@pytest.mark.parametrize(("model", "tolerance"), [("guan", 0.15), ("reyna", 0.25)])
def test_vertical_spectrum_against_bess(model, tolerance):
    momentum, plus, minus = BESS.T
    total = np.hypot(momentum, MUON_MASS)
    # per (cm2 s sr keV) of energy to per (m2 s sr GeV/c) of momentum
    fit = cosmic.intensity((total - MUON_MASS) * 1e6, model=model) * 1e4 * 1e6
    np.testing.assert_allclose(fit * momentum / total, plus + minus, rtol=tolerance)


def test_published_integrals():
    energy = np.geomspace(0.9e6, 1e10, 2001)  # above 1 GeV/c
    vertical = {
        model: 1e4
        * trapezoid(cosmic.intensity(energy, model=model) * energy, np.log(energy))
        for model in ("guan", "reyna")
    }
    # PDG 2022, section 30.3.1: about 70 /(m2 s sr), newer measurements 10-15 % less.
    assert vertical["reyna"] == pytest.approx(70, rel=0.02)
    assert vertical["guan"] == pytest.approx(0.875 * 70, rel=0.03)
    for model in ("guan", "reyna"):
        per_minute = 60 * cosmic.rate(plane=(1, 1), model=model)
        assert 0.75 < per_minute < 1.0  # PDG: about 1 /(cm2 min)
        # The ratio for a cos^2 law is 3/4.
        ratio = per_minute / 60 / cosmic.rate(sphere=np.pi**-0.5, model=model)
        assert ratio == pytest.approx(0.75, rel=0.02)


@pytest.mark.parametrize("model", ["guan", "reyna"])
def test_rate_is_the_integral_of_the_intensity(model):
    energy = (1e6, 1e9)
    assert cosmic.rate(plane=(20, 30), energy=energy, model=model) == pytest.approx(
        600 * flux(lambda c: c, energy, model), rel=1e-3
    )
    assert cosmic.rate(sphere=10, energy=energy, model=model) == pytest.approx(
        100 * np.pi * flux(np.ones_like, energy, model), rel=1e-3
    )


@pytest.mark.parametrize("model", ["guan", "reyna"])
@pytest.mark.parametrize("surface", [{"plane": (10, 10)}, {"sphere": 10}])
def test_energies_and_angles(model, surface):
    n = 400_000
    primaries, seconds = cosmic.muons(n, model=model, seed=11, **surface)
    _, direction, energy = arrays(primaries)
    np.testing.assert_allclose((direction**2).sum(axis=1), 1)
    total = cosmic.rate(model=model, **surface)
    assert seconds == pytest.approx(n / total)

    edges = np.geomspace(1e5, 1e10, 21)
    expected = np.array(
        [
            cosmic.rate(model=model, energy=(a, b), **surface) / total * n
            for a, b in zip(edges[:-1], edges[1:])
        ]
    )
    counts = np.histogram(energy, edges)[0]
    used = expected > 20
    chi2 = ((counts - expected) ** 2 / expected)[used].sum()
    assert chi2 < used.sum() + 4 * np.sqrt(2 * used.sum())

    # azimuth: uniform, so the mean horizontal direction vanishes
    assert np.abs(direction[:, :2].mean(axis=0)).max() < 4 * 0.5 / np.sqrt(n)

    cosine = -direction[:, 2]
    power = 1 if "plane" in surface else 0
    mean = flux(lambda c: c ** (power + 1), model=model) / flux(
        lambda c: c**power, model=model
    )
    assert cosine.mean() == pytest.approx(mean, abs=4 * cosine.std() / np.sqrt(n))


def test_live_time_of_both_surfaces():
    # A small sphere and small plates see the same rates from both sources.
    n = 1_000_000
    targets = {
        "sphere": lambda p, d: hits_sphere(p, d, 5),
        "horizontal": lambda p, d: crossings(p, d, 2, (1, 2, -1), 5),
        "vertical": lambda p, d: crossings(p, d, 0, (1, 2, -1), 5),
    }
    expected = {
        "sphere": cosmic.rate(sphere=5),
        "horizontal": cosmic.rate(plane=(10, 10)),
        # The mean of |cos(phi)| is 2 / pi.
        "vertical": 100 * 2 / np.pi * flux(lambda c: np.sqrt(1 - c**2)),
    }
    for surface in (
        {"sphere": 20},
        # Muons missing the rectangle have a cosine below 0.05: 1 in 10^4.
        {"plane": (200, 200), "center": (0, 0, 5)},
    ):
        primaries, seconds = cosmic.muons(n, seed=5, **surface)
        position, direction, _ = arrays(primaries)
        for name, count in targets.items():
            counts = count(position, direction)
            assert counts > 500
            assert counts / seconds == pytest.approx(
                expected[name], rel=4 / np.sqrt(counts)
            )


@pytest.mark.parametrize("down", ["-x", "+x", "-y", "+y", "-z", "+z"])
def test_start_positions(down):
    axis, sign = "xyz".index(down[1]), 1 if down[0] == "+" else -1
    center = np.array([10.0, 20.0, -30.0])
    position, direction, _ = arrays(
        cosmic.muons(20_000, sphere=7, center=center, down=down, seed=1)[0]
    )
    assert (direction[:, axis] * sign >= 0).all()
    offset = position - center
    np.testing.assert_allclose(np.linalg.norm(offset, axis=1), 7)
    chord = -2 * (offset * direction).sum(axis=1)
    assert (chord >= 0).all()
    assert chord.mean() == pytest.approx(4 / 3 * 7, rel=0.02)  # Cauchy: 4 V / S

    position, direction, _ = arrays(
        cosmic.muons(20_000, plane=(4, 8), center=center, down=down, seed=1)[0]
    )
    assert (direction[:, axis] * sign >= 0).all()
    offset = position - center
    np.testing.assert_allclose(offset[:, axis], 0, atol=1e-12)
    sides = np.delete(offset, axis, axis=1)
    np.testing.assert_allclose(sides.max(axis=0), (2, 4), rtol=0.01)
    np.testing.assert_allclose(sides.min(axis=0), (-2, -4), rtol=0.01)


def test_charge_ratio_seed_and_empty():
    n = 100_000
    first, _ = cosmic.muons(n, sphere=1, seed=3)
    positive = ak.sum(first.particle == "mu+") / n
    assert positive == pytest.approx(1.2766 / 2.2766, abs=4 * 0.5 / np.sqrt(n))
    assert set(cosmic.muons(100, sphere=1, charge_ratio=0)[0].particle) == {"mu-"}
    again, _ = cosmic.muons(n, sphere=1, seed=3)
    assert ak.array_equal(first, again)
    other, _ = cosmic.muons(n, sphere=1, seed=4)
    assert not ak.array_equal(first, other)

    empty, seconds = cosmic.muons(0, sphere=1)
    assert len(empty) == 0
    assert seconds == 0


@pytest.mark.parametrize(
    ("arguments", "message"),
    [
        ({}, "either plane"),
        ({"plane": (1, 1), "sphere": 1}, "either plane"),
        ({"sphere": 0}, "radius"),
        ({"plane": (1, -1)}, "positive"),
        ({"sphere": 1, "energy": (4, 1000)}, "keV"),
        ({"sphere": 1, "energy": (1e7, 1e6)}, "keV"),
        ({"sphere": 1, "model": "cry"}, "model"),
        ({"sphere": 1, "down": "z"}, "down"),
        ({"sphere": 1, "center": (0, 0)}, "center"),
        ({"sphere": 1, "charge_ratio": -1}, "charge_ratio"),
        ({"sphere": 1, "n": -1}, "negative"),
    ],
)
def test_bad_arguments(arguments, message):
    with pytest.raises(ValueError, match=message):
        cosmic.muons(**{"n": 1, **arguments})


def test_bad_intensity_arguments():
    with pytest.raises(ValueError, match="energies"):
        cosmic.intensity(0)
    with pytest.raises(ValueError, match="cos_zenith"):
        cosmic.intensity(1e6, 1.1)


plate_gdml = """<?xml version="1.0" encoding="UTF-8"?>
<gdml>
    <solids>
        <box name="WorldSolid" x="80" y="80" z="80" lunit="cm"/>
        <box name="PlateSolid" x="40" y="40" z="10" lunit="cm"/>
    </solids>
    <structure>
        <volume name="Plate">
            <materialref ref="G4_PLASTIC_SC_VINYLTOLUENE"/>
            <solidref ref="PlateSolid"/>
        </volume>
        <volume name="World">
            <materialref ref="G4_Galactic"/>
            <solidref ref="WorldSolid"/>
            <physvol name="plate">
                <volumeref ref="Plate"/>
            </physvol>
        </volume>
    </structure>
    <setup name="Default" version="1.0">
        <world ref="World"/>
    </setup>
</gdml>
"""


# Mean energy loss of muons in polyvinyltoluene, MeV cm2/g, against kinetic energy in
# MeV: PDG, Atomic and Nuclear Properties, muE_polyvinyltoluene; 1.032 g/cm3.
LOSS_ENERGY = (200, 400, 1000, 4000)
LOSS = (1.992, 1.962, 2.067, 2.297)


def test_plastic_plate_in_geant4():
    n, energy = 5000, (3e5, 3e6)  # few large losses, so the mean is precise
    primaries, seconds = cosmic.muons(n, sphere=30, energy=energy, seed=8)
    with Application(gdml=plate_gdml, seed=1) as app:
        app.set_event_fields(
            app.get_event_fields() | {"step_track_kinetic_energy", "step_volume_post"}
        )
        events = app.run(primaries)
    muons = ak.firsts(events.track[events.track.parent_id == 0])
    assert ak.all(muons.particle == primaries.particle)
    np.testing.assert_allclose(muons.initial_energy, primaries.energy, rtol=1e-6)

    # Rate of muons entering the plate: through the top and, inwards, the four sides.
    in_plate = muons.step.volume == "plate"
    hit = ak.any(in_plate, axis=1)
    counts = ak.sum(hit)
    expected = 1600 * flux(lambda c: c, energy) + 1600 / np.pi * flux(
        lambda c: np.sqrt(1 - c**2), energy
    )
    error = np.sqrt(counts * (1 - counts / n))
    assert counts / seconds == pytest.approx(expected, rel=4 * error / counts)

    # Positions and kinetic energies are those at the end of a step.
    step, in_plate = muons.step[hit], in_plate[hit]
    initial = ak.to_numpy(muons.initial_energy[hit]) / 1e3  # MeV
    left = ak.to_numpy(step.track_kinetic_energy[in_plate][:, -1]) / 1e3
    path2 = 0
    for x in "xyz":
        enters = ak.to_numpy(step.position[x][step.volume_post == "plate"][:, 0])
        leaves = ak.to_numpy(step.position[x][in_plate][:, -1])
        path2 = path2 + (leaves - enters) ** 2
    path = np.sqrt(path2) / 10  # cm
    through = left > 0
    assert through.mean() > 0.98
    table = 1.032 * np.interp(np.log(initial), np.log(LOSS_ENERGY), LOSS)
    ratio = (initial - left)[through].sum() / (path * table)[through].sum()
    assert ratio == pytest.approx(1, abs=0.04)
