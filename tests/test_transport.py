"""Tests of the native transport engine; they need neither Geant4 nor nuclear data.

Results are compared with exact answers or with each other, in units of their
statistical error. The seeds are fixed, but the limit of five standard errors leaves
room for platforms whose math functions round differently.
"""

from __future__ import annotations

import itertools
import math
import pickle
import signal
from types import SimpleNamespace

import numpy as np
import pytest

from geant4_python_application import transport as mc

Tally = mc.Tally


def check(estimate, reference, error=0.0, precision=None, sigmas=5.0):
    """The estimate agrees with the reference and is precise enough to tell."""
    mean, spread = np.asarray(estimate.mean), np.hypot(estimate.std_dev, error)
    assert np.all(spread > 0)
    if precision is not None:
        assert np.all(spread <= precision * np.abs(reference))
    z = (mean - reference) / spread
    assert np.abs(z).max() < sigmas, f"{mean} +- {spread}, not {reference}: z = {z}"


def simulate(cells, source=None, tallies=(), histories=None, **kwargs):
    kwargs.setdefault("particle", "multigroup")
    simulation = mc.Simulation(
        cells, source or mc.Source.point(), tallies=tallies, **kwargs
    )
    return simulation.run(histories) if histories else simulation


def ball(material, r, **kwargs):
    return mc.Cell(-mc.Sphere(r, boundary="vacuum"), material, **kwargs)


def exit_plane(cells):
    planes = [s for s in cells[-1].region.surfaces if isinstance(s, mc.ZPlane)]
    return max(planes, key=lambda s: s.offset)


def one_group(scatter, total=1.0, **kwargs):
    return mc.MultigroupMaterial("medium", total, [[scatter]], **kwargs)


NAN, INF = math.nan, math.inf
ONWARD = {"direction": (0, 0, 1)}  # beam that enters a slab
ENTRANCE = (0, 0, 1e-9)

# Criticality ---------------------------------------------------------------

# LA-13511, analytical benchmark test set for criticality code verification
PU = mc.MultigroupMaterial("Pu-239 (b)", 0.3264, [[0.225216]], fission=0.0816, nu=2.84)
U = mc.MultigroupMaterial("U-235 (a)", 0.3264, [[0.248064]], fission=0.06528, nu=2.70)
U_B = mc.MultigroupMaterial(
    "U-235 (b)", 0.3264, [[0.248064]], fission=0.06528, nu=2.797101
)
WATER = mc.MultigroupMaterial("H2O", 0.3264, [[0.29376]])
PU_2G = mc.MultigroupMaterial(
    "Pu-239, two groups",
    [0.2208, 0.3360],
    [[0.0792, 0.0432], [0.0, 0.23616]],
    fission=[0.0936, 0.08544],
    nu=[3.10, 2.93],
    chi=[0.575, 0.425],
)


def critical_sphere(material, r):
    return [ball(material, r)], mc.Source.sphere(r)


def critical_slab(material, half):
    cells = mc.slabs([(2 * half, material)], half_width=50)
    return cells, mc.Source.box((-50, -50, 0), (50, 50, 2 * half))


def critical_cylinder(material, r):
    side = mc.Cylinder(r, boundary="vacuum")
    ends = [mc.ZPlane(z, boundary="reflective") for z in (-10, 10)]
    return [mc.Cell(-side & +ends[0] & -ends[1], material)], mc.Source.cylinder(r, 20)


def reflected_sphere():
    core = mc.Sphere(6.12745)
    outside = mc.Sphere(9.191176, boundary="vacuum")
    cells = [mc.Cell(-core, U_B), mc.Cell(+core & -outside, WATER)]
    return cells, mc.Source.sphere(6.12745)


def infinite(material):
    region = mc.box((-5, -5, -5), (5, 5, 5), "reflective")
    return [mc.Cell(region, material)], mc.Source.box((-5, -5, -5), (5, 5, 5))


@pytest.mark.filterwarnings("ignore:the fission source was still changing")
@pytest.mark.parametrize(
    ("problem", "k"),
    [
        (critical_sphere(PU, 6.082547), 1),
        (critical_slab(PU, 2.256751), 1),
        (critical_cylinder(PU, 4.279960), 1),
        (critical_sphere(U, 7.428998), 1),
        (reflected_sphere(), 1),
        (critical_sphere(PU_2G, 5.231567), 1),
        (infinite(PU_2G), 2.683767),
        (infinite(PU), 2.84 * 0.0816 / (0.0816 + 0.019584)),
    ],
    ids=[
        "Pu sphere",
        "Pu slab",
        "Pu cylinder",
        "U sphere",
        "U in water",
        "two groups",
        "two groups, infinite",
        "infinite",
    ],
)
@pytest.mark.parametrize("biasing", [False, True], ids=["analog", "survival"])
def test_analytic_criticality(problem, k, biasing):
    cells, source = problem
    simulation = simulate(cells, source, survival_biasing=biasing)
    result = simulation.criticality(3000, inactive=10, active=50)
    check(result.k, k, precision=0.005)


def test_flux_shape_of_the_critical_sphere():
    r = 6.082547
    radii = [r * x for x in (0.1, 0.22, 0.28, 0.47, 0.53, 0.72, 0.78, 1)]
    spheres = [mc.Sphere(x) for x in radii[:-1]] + [mc.Sphere(r, boundary="vacuum")]
    cells = [mc.Cell(-spheres[0], PU, volume=4 / 3 * math.pi * radii[0] ** 3)]
    cells += [
        mc.Cell(+a & -b, PU, volume=4 / 3 * math.pi * (b.r**3 - a.r**3))
        for a, b in zip(spheres, spheres[1:])
    ]
    flux = Tally.cell([cells[2], cells[4], cells[6]])
    simulation = simulate(
        cells, mc.Source.sphere(r), [flux], particle="multigroup", survival_biasing=True
    )
    result = simulation.criticality(4000, inactive=15, active=150)[flux]
    # shape relative to the middle one, which is known better than the centre
    shape = np.array([0.93538006, 0.75575352, 0.49884364])
    relative = mc.Estimate(result.mean / result.mean[1], result.relative_error)
    check(relative, shape / shape[1], result.relative_error[1], precision=0.03)


def test_criticality_result():
    cells, source = critical_sphere(PU, 6.082547)
    production, leakage = (
        Tally.cell(cells, "nu-fission"),
        Tally.surface(cells[0].region.surfaces),
    )
    simulation = simulate(cells, source, [production, leakage])
    result = simulation.criticality(1000, inactive=10, active=40)
    assert result.k_cycles.shape == (50, 2)
    assert len(result.entropy) == 50
    assert result.source_converged
    check(result[production], 1)
    check(mc.Estimate(*_first(result[leakage])), 1 - 0.101184 / (2.84 * 0.0816))
    again = simulation.criticality(1000, inactive=10, active=40)
    assert np.array_equal(again.k_cycles, result.k_cycles)


def _first(result):
    return result.mean.flat[0], result.std_dev.flat[0]


def test_fixed_source_run_after_criticality():
    flux = Tally.everywhere("flux")
    simulation = simulate([ball(PU, 3)], tallies=[flux])
    simulation.criticality(1000, inactive=2, active=10)
    try:
        result = simulation.run(1000)
    except RuntimeError:
        return
    assert result.histories == 1000


@pytest.mark.parametrize("limit", [None, 30], ids=["cycles", "groups of cycles"])
def test_errors_of_correlated_cycles(monkeypatch, limit):
    from geant4_python_application.transport import simulation

    if limit:
        monkeypatch.setattr(simulation, "_MAX_SERIES", 400 * limit)
    rng, rho, cycles, bins = np.random.default_rng(4), 0.6, 300, 400
    series, x, rows = simulation._Series(bins, cycles), rng.normal(size=bins), []
    for _ in range(cycles):
        x = rho * x + rng.normal(size=bins) * math.sqrt(1 - rho**2)
        series.add(x)
        rows.append(x)
    assert series.rows == (limit or cycles)
    naive = np.std(rows, axis=0, ddof=1) / math.sqrt(cycles)
    reported = math.sqrt(np.mean((naive * series.correlation()[0]) ** 2))
    assert reported == pytest.approx(np.std(np.mean(rows, axis=0)), rel=0.15)


def test_errors_of_local_tallies_in_criticality():
    means, errors = [], []
    for seed in range(30):
        cells = mc.slabs([(20, PU), (20, PU)], half_width=50)
        flux = Tally.cell(cells[0])
        source = mc.Source.box((-50, -50, 0), (50, 50, 40))
        simulation = simulate(cells, source, [flux], seed=seed)
        result = simulation.criticality(200, inactive=20, active=50)[flux]
        means.append(result.mean[0])
        errors.append(result.std_dev[0])
    assert np.std(means, ddof=1) < 1.7 * np.sqrt(np.mean(np.square(errors)))


# Fixed sources with exact answers ------------------------------------------


@pytest.mark.parametrize("biasing", [False, True], ids=["analog", "survival"])
@pytest.mark.parametrize(
    ("c", "fluxes"),
    [(0.5, [5.8695e-2, 7.9276e-3]), (0.9, [1.43284e-1, 3.71264e-2, 2.91513e-3])],
)
def test_point_source_in_infinite_medium(c, fluxes, biasing):
    medium = one_group(c)
    shells, cells, inner = [], [], None
    for r in (1, 2, 5)[: len(fluxes)]:
        a, b = mc.Sphere(r - 0.02), mc.Sphere(r + 0.02)
        cells.append(mc.Cell(-a if inner is None else +inner & -a, medium))
        volume = 4 / 3 * math.pi * (b.r**3 - a.r**3)
        shells.append(mc.Cell(+a & -b, medium, volume=volume))
        inner = b
    cells += [*shells, mc.Cell(+inner & -mc.Sphere(25, boundary="vacuum"), medium)]
    track = Tally.cell(shells)
    collision = Tally.cell(shells, estimator="collision")
    detector = Tally.detector([(1, 0, 0), (0, -1.2, 1.6)], exclusion=0.2)
    result = simulate(
        cells, None, [track, collision, detector], 60_000, survival_biasing=biasing
    )
    check(result[track], np.array(fluxes), precision=0.03)
    check(result[collision], np.array(fluxes), precision=0.12)
    check(result[detector], np.array(fluxes[:2]), precision=0.07)


# transmission of a beam through T mean free paths with scattering ratio c, and its
# derivatives by the logarithms of the density, scattering and capture; from a
# discrete ordinates solution with 128 angles and 8000 cells
SLABS = {
    (2, 0.8): (0.285950, -0.372091, -0.210156, -0.161935),
    (12, 0.5): (1.96914e-5, -2.21354e-4, -8.77492e-5, -1.33601e-4),
}


@pytest.mark.parametrize("biasing", [False, True], ids=["analog", "survival"])
def test_slab_transmission_and_derivatives(biasing):
    thickness, c = 2, 0.8
    medium = one_group(c)
    cells = mc.slabs([(thickness, medium)])
    current = Tally.surface(exit_plane(cells), derivatives=True)
    result = simulate(
        cells,
        mc.Source.point(ENTRANCE, **ONWARD),
        [current],
        100_000,
        survival_biasing=biasing,
        parameters=[mc.Parameter(medium, r) for r in ("total", "scatter", "capture")],
    )[current]
    exact = SLABS[thickness, c]
    check(mc.Estimate(*_first(result)), exact[0], precision=0.01)
    for derivative, value in zip(result.derivatives, exact[1:]):
        check(mc.Estimate(*_first(derivative)), value, precision=0.03)
    for sensitivity, value in zip(result.sensitivities, exact[1:]):
        assert _first(sensitivity)[0] == pytest.approx(value / exact[0], rel=0.05)


def test_automatic_weight_windows():
    thickness, c = 12, 0.5
    medium = one_group(c)
    cells = mc.slabs([(thickness, medium)])
    current = Tally.surface(exit_plane(cells), derivatives=True)
    simulation = simulate(
        cells,
        mc.Source.point(ENTRANCE, **ONWARD),
        [current],
        survival_biasing=True,
        parameters=[mc.Parameter(medium)],
    )
    mesh = mc.Mesh((-1000, -1000, 0), (1000, 1000, thickness), (1, 1, 24))
    windows = simulation.optimize(current, mesh, histories=2000)
    assert windows is simulation.weight_windows
    assert simulation.engine.samples == 0
    result = simulation.run(40_000)[current]
    exact = SLABS[thickness, c]
    # an analog run of this length would see one particle or none
    check(mc.Estimate(*_first(result)), exact[0], precision=0.04)
    check(mc.Estimate(*_first(result.derivatives[0])), exact[1], precision=0.05)


@pytest.mark.parametrize("boundary", ["reflective", "periodic"])
@pytest.mark.parametrize("biasing", [False, True], ids=["analog", "survival"])
def test_subcritical_infinite_medium_and_derivatives(boundary, biasing):
    if boundary == "reflective":
        region = mc.box((-1, -1, -1), (1, 1, 1), "reflective")
    else:
        slabs = []
        for plane in (mc.XPlane, mc.YPlane, mc.ZPlane):
            a, b = plane(-1), plane(1)
            mc.periodic(a, b)
            slabs.append(+a & -b)
        region = slabs[0] & slabs[1] & slabs[2]
    capture, fission, nu = 0.3, 0.2, 1.5
    medium = one_group(0.5, fission=fission, nu=nu)
    cell = mc.Cell(region, medium)
    flux = Tally.cell(cell, derivatives=True)
    captured = Tally.cell(cell, "absorption", estimator="collision", derivatives=True)
    reactions = ("total", "scatter", "capture", "fission")
    result = simulate(
        [cell],
        mc.Source.point((0.1, 0.2, 0.3)),
        [flux, captured],
        20_000,
        survival_biasing=biasing,
        parameters=[mc.Parameter(medium, r) for r in reactions],
    )
    assert result.counters["leakage"] == 0
    phi = 1 / (capture + (1 - nu) * fission)
    slopes = [
        -phi,
        0,
        -capture * phi**2,
        (nu - 1) * fission * phi**2,
    ]
    check(result[flux], phi, precision=0.02)
    absorption = capture + fission
    changes = [
        absorption * slopes[0] + absorption * phi,
        0,
        absorption * slopes[2] + capture * phi,
        absorption * slopes[3] + fission * phi,
    ]
    check(result[captured], absorption * phi, precision=0.02)
    for i in (0, 2, 3):
        check(result[flux].derivatives[i], slopes[i])
        if changes[i]:
            check(result[captured].derivatives[i], changes[i])
    check(result[flux].derivatives[1], 0)


def test_detector_in_pure_absorber_has_no_variance():
    medium = one_group(0.0, total=0.7)
    detector = Tally.detector([(0, 0, 1.5), (3, 4, 0)], derivatives=True)
    result = simulate(
        [ball(medium, 9)], None, [detector], 200, parameters=[mc.Parameter(medium)]
    )[detector]
    r = np.array([1.5, 5])
    exact = np.exp(-0.7 * r) / (4 * math.pi * r**2)
    np.testing.assert_allclose(result.mean, exact, rtol=1e-12)
    np.testing.assert_allclose(result.derivatives[0].mean, -0.7 * r * exact, rtol=1e-12)


def test_detector_on_a_vacuum_boundary():
    fluxes = []
    for r in (2, 1.999):
        ring = [(r * math.cos(a), r * math.sin(a), 0) for a in range(12)]
        detector = Tally.detector(ring)
        result = simulate([ball(one_group(0.5), 2)], None, [detector], 20_000)
        fluxes.append(result[detector].mean.mean())
    assert fluxes[0] == pytest.approx(fluxes[1], rel=0.1)


def test_detectors_and_a_source_between_two_materials():
    middle, outside = mc.ZPlane(0), -mc.Sphere(9, boundary="vacuum")
    cells = [
        mc.Cell(+middle & outside, one_group(0.0)),
        mc.Cell(-middle & outside, one_group(0.0, total=0.1)),
    ]
    detector = Tally.detector([(0, 0, 3), (0, 0, -3)])
    result = simulate(cells, None, [detector], 200)[detector]
    exact = np.exp([-3, -0.3]) / (36 * math.pi)
    np.testing.assert_allclose(result.mean, exact, rtol=1e-9)


def test_direct_flux_of_a_beam_at_detectors():
    cells = mc.slabs([(5, one_group(0.5))], half_width=20, sides="vacuum")
    broad = mc.Source.cylinder(5, 0, (0, 0, 0), direction=(0, 0, 1))
    particles = mc.Source.particles([(0, 0, 0)], [(0, 0, 1)])
    for source in (broad, particles):
        with pytest.raises(ValueError, match="collided_only"):
            simulate(cells, source, [Tally.detector([(0, 0, 4)])], 200)
    detector = Tally.detector([(0, 0, 4)], exclusion=0.1, collided_only=True)
    near = mc.Mesh((-1, -1, 3.9), (1, 1, 4.1), (1, 1, 1))
    flux = Tally.mesh(near)
    result = simulate(cells, broad, [detector, flux], 100_000)
    direct = math.exp(-4) / (25 * math.pi)
    total = mc.Estimate(result[detector].mean + direct, result[detector].std_dev)
    check(total, result[flux].mean.item(), result[flux].std_dev.item(), 0.15)
    # and without a beam, it leaves out exactly the direct flux
    both = [Tally.detector([(0, 0, 4)], 0.1, collided_only=c) for c in (False, True)]
    result = simulate(cells, mc.Source.point((0, 0, 1)), both, 2000)
    direct = math.exp(-3) / (36 * math.pi)
    assert result[both[0]].mean - result[both[1]].mean == pytest.approx(direct)


def compare_directions(material, r, attenuation, energy=None, bins=None, **kwargs):
    """Flux ahead of, beside and behind a ball in which a beam starts, by track
    lengths and by detectors. They only agree if directions are sampled from the
    angular distribution that the detectors evaluate."""
    a, b, c = mc.Sphere(r), mc.Sphere(1.95 * r), mc.Sphere(2.05 * r)
    outside = mc.Sphere(3 * r, boundary="vacuum")
    cone, middle = mc.Cone(4 / 3), mc.ZPlane(0)  # a polar cosine of 0.6
    volume = 4 / 3 * math.pi * (c.r**3 - b.r**3)
    zones = [
        mc.Cell(+b & -c & zone, None, volume=share * volume)
        for zone, share in (
            (-cone & +middle, 0.2),
            (+cone, 0.6),
            (-cone & -middle, 0.2),
        )
    ]
    rest = [mc.Cell(+a & -b, None), mc.Cell(+c & -outside, None)]
    x, weight = np.polynomial.legendre.leggauss(16)
    z = np.concatenate([0.8 + 0.2 * x, 0.6 * x, -0.8 + 0.2 * x])
    points = 2 * r * np.c_[np.sqrt(1 - z**2), 0 * z, z]
    track, detector = (
        Tally.cell(zones, energy=bins),
        Tally.detector(points, energy=bins),
    )
    result = simulate(
        [mc.Cell(-a, material), *zones, *rest],
        mc.Source.point(energy=energy, **ONWARD),
        [track, detector],
        **kwargs,
    )
    means = result[detector].mean.reshape(3, 16) @ weight / 2
    # the directions are correlated, at most fully
    errors = result[detector].std_dev.reshape(3, 16) @ weight / 2
    # the detectors do not see the beam itself
    beam = [math.exp(-attenuation * r) * (c.r - b.r) / (0.2 * volume), 0, 0]
    flux = result[track]
    estimate = mc.Estimate(flux.mean.ravel() - beam, flux.std_dev.ravel())
    check(estimate, means, errors, precision=0.05)


@pytest.mark.parametrize("cosine", [-1 / 3, 1 / 3])
def test_anisotropic_scattering(cosine):
    medium = one_group(0.9, mean_cosine=cosine)
    compare_directions(medium, 0.5, 1.0, histories=100_000)


# Consistency of methods ----------------------------------------------------

THIN = mc.MultigroupMaterial("thin", [0.1, 0.2], [[0.05, 0.03], [0.0, 0.15]])


def phantom_materials(scale=None, factor=1.0):
    """Two-group materials; ``factor`` scales the parameter named ``scale``."""

    def f(name):
        return factor if name == scale else 1.0

    dense = f("dense")
    total, scatter = np.array([1.0, 1.6]), np.array([[0.5, 0.3], [0.0, 1.1]])
    a = mc.MultigroupMaterial(
        "dense", dense * total, dense * scatter, mean_cosine=[[0.3, 0.1], [0, -0.2]]
    )
    fission = np.array([0.05, 0.2]) * f("fission")
    scatter = np.array([[0.5, 0.1], [0.02, 0.7]])
    b = mc.MultigroupMaterial(
        "fissile",
        np.array([0.15, 0.28]) + scatter.sum(axis=1) + fission,
        scatter,
        fission=fission,
        nu=[2.5, 2.4],
        chi=[0.8, 0.2],
    )
    scatter = np.array([[0.05, 0.03], [0.0, 0.15]]) * f("thin")
    c = mc.MultigroupMaterial(
        "thin", np.array([0.02, 0.05]) + scatter.sum(axis=1), scatter
    )
    return a, b, c


def phantom(
    tracking="surface", histories=50_000, materials=None, slopes=False, **kwargs
):
    """Random voxels with a fissile ball next to them; returns all tallies."""
    a, b, c = materials or phantom_materials()
    rng = np.random.default_rng(4)
    ids = rng.integers(0, 3, (5, 4, 6))
    # half of the voxels are as dense as the majorant of delta tracking assumes
    density = np.minimum(rng.uniform(0.3, 1.7, ids.shape), 1.0)
    grid = mc.VoxelGrid(
        (-2, -1.5, 0), (2, 1.5, 4), ids, [a, b, c], density=density, tracking=tracking
    )
    sphere, outside = mc.Sphere(0.7, (3.2, 0, 2)), mc.Sphere(8, boundary="vacuum")
    inner = grid.region()
    cells = [
        mc.Cell(inner, grid),
        mc.Cell(-sphere, b, density=1.3),
        mc.Cell(~inner & +sphere & -outside, c, density=0.5),
    ]
    options = {"energy": [0, 1, 2], "derivatives": slopes}
    mesh = mc.Mesh((-1.5, -1.5, -0.5), (2.5, 1.5, 3.5), (2, 2, 2))
    tallies = {
        "current": Tally.surface([sphere, outside], **options),
        "detector": Tally.detector([(3.2, 0, 2), (-3, 2, 1)], exclusion=0.6, **options),
    }
    for estimator in ("track-length", "collision"):
        options["estimator"] = estimator
        for score in (
            "flux",
            "total",
            "scatter",
            "absorption",
            "fission",
            "nu-fission",
        ):
            tallies[score, estimator] = Tally.cell(cells, score, **options)
        tallies["mesh", estimator] = Tally.mesh(mesh, **options)
        response = ([0, 2], [1, 3])
        tallies["response", estimator] = Tally.everywhere(
            "flux", response=response, estimator=estimator
        )
    if slopes:
        kwargs["parameters"] = [
            mc.Parameter(a),
            mc.Parameter(b, "fission"),
            mc.Parameter(c, "scatter"),
        ]
    result = simulate(
        cells,
        mc.Source.box((-1.9, -1.4, 0.1), (1.9, 1.4, 1)),
        list(tallies.values()),
        histories,
        **kwargs,
    )
    return {name: result[tally] for name, tally in tallies.items()}


@pytest.fixture(scope="module")
def reference_phantom():
    return phantom(histories=250_000, seed=99, survival_biasing=True)


@pytest.mark.parametrize("tracking", ["surface", "delta"])
@pytest.mark.parametrize("biasing", ["analog", "survival", "windows"])
def test_methods_agree(reference_phantom, tracking, biasing):
    options = {"survival_biasing": biasing != "analog"}
    if biasing == "windows":
        bounds = np.random.default_rng(1).uniform(0.05, 1.0, (2, 4, 4, 4))
        bounds[bounds < 0.2] = 0  # bins without a window
        mesh = mc.Mesh((-4, -4, -4), (4, 4, 6), (4, 4, 4))
        options["weight_windows"] = mc.WeightWindows(mesh, bounds, [0, 1, 2])
    result = phantom(tracking, **options)
    z = []
    for name, estimate in result.items():
        # both estimators against the track length estimate
        key = (name[0], "track-length") if isinstance(name, tuple) else name
        reference = reference_phantom[key]
        spread = np.hypot(estimate.std_dev, reference.std_dev)
        same = estimate.mean == reference.mean  # fission without fissile material
        z.append(((estimate.mean - reference.mean) / np.where(same, 1, spread)).ravel())
    z = np.concatenate(z)
    assert np.abs(z).max() < 5
    assert np.mean(z**2) < 2.5  # the tallies are strongly correlated


@pytest.mark.parametrize("weight", [1e-3, 1e3])
def test_windows_scale_with_the_weight_of_the_source(weight):
    results = []
    for w in (1, weight):
        cells = mc.slabs([(12, one_group(0.5))])
        current = Tally.surface(exit_plane(cells))
        source = mc.Source.particles([(0, 0, 0)], weights=[w], direction=(0, 0, 1))
        simulation = simulate(cells, source, [current])
        mesh = mc.Mesh((-1000, -1000, 0), (1000, 1000, 12), (1, 1, 12))
        simulation.optimize(current, mesh, histories=1000)
        result = simulation.run(2000)
        results.append([result[current].mean[0, 0] / w, result.counters["splits"]])
    assert results[0] == pytest.approx(results[1])


def test_misplaced_window_mesh():
    cells = mc.slabs([(3, one_group(0.5))], half_width=50)
    simulation = simulate(cells, mc.Source.point(**ONWARD), [Tally.everywhere("flux")])
    mesh = mc.Mesh((500, 500, 0), (550, 550, 3), (1, 1, 3))
    with pytest.raises(ValueError, match="no particle entered the mesh"):
        simulation.optimize(simulation.tallies[0], mesh)


def test_weight_is_conserved():
    # without absorption, everything leaks: roulette and splitting must not change that
    cell = ball(one_group(1.0), 3.1)
    leakage = Tally.surface(cell.region.surfaces)
    bounds = np.random.default_rng(2).uniform(0.4, 1.6, (1, 5, 5, 5))
    windows = mc.WeightWindows(mc.Mesh((-3, -3, -3), (3, 3, 3), (5, 5, 5)), bounds)
    result = simulate([cell], None, [leakage], 100_000, weight_windows=windows)
    assert result.counters["splits"] > 10_000
    assert result.counters["roulettes"] > 10_000
    check(mc.Estimate(*_first(result[leakage])), 1, precision=0.006)


def test_windows_where_a_group_does_not_reach_the_tally():
    """Slow particles only contribute from close by. Not knowing their importance
    elsewhere must not make them multiply there."""
    medium = mc.MultigroupMaterial("two", [0.6, 2.0], [[0.1, 0.35], [0.0, 1.0]])
    cells = mc.slabs([(30, medium)])
    current = Tally.surface(exit_plane(cells))
    simulation = simulate(cells, mc.Source.point(**ONWARD), [current])
    mesh = mc.Mesh((-1000, -1000, 0), (1000, 1000, 30), (1, 1, 30))
    simulation.optimize(current, mesh, energy=[0, 1, 2], histories=2000)
    result = simulation.run(20_000)
    assert result.counters["splits"] < 50 * 20_000
    assert result[current].total.relative_error < 0.1


def test_weight_windows_with_a_whole_number_of_mean_free_paths():
    cells = mc.slabs([(10, one_group(0.0, total=0.7)), (1, one_group(0.0, total=0.7))])
    current = Tally.surface(exit_plane(cells))
    mesh = mc.Mesh((-1000, -1000, 0), (1000, 1000, 11), (1, 1, 1))
    windows = mc.WeightWindows(mesh, [1e-3])
    source = mc.Source.point(**ONWARD)
    result = simulate(cells, source, [current], 20_000, weight_windows=windows)
    check(mc.Estimate(*_first(result[current])), math.exp(-7.7))


def test_collision_estimator_in_void():
    cell = ball(None, 2)
    tallies = [Tally.cell(cell, estimator=e) for e in ("track-length", "collision")]
    result = simulate([cell], None, tallies, 200)
    assert result[tallies[0]].mean == pytest.approx(2)
    assert result[tallies[1]].mean == pytest.approx(2)


@pytest.mark.parametrize(
    "tracking",
    [
        "surface",
        pytest.param("delta"),
    ],
)
def test_void_voxels(tracking):
    empty = np.zeros((2, 2, 2), int)
    grid = mc.VoxelGrid((-1, -1, -1), (1, 1, 1), empty, [None], tracking=tracking)
    cell = mc.Cell(grid.region("vacuum"), grid)
    flux = Tally.cell(cell)
    result = simulate([cell], mc.Source.point(**ONWARD), [flux], 200)
    assert result[flux].mean == pytest.approx(1)


# Derivatives ---------------------------------------------------------------


@pytest.fixture(scope="module")
def finite_differences():
    step, slopes = 0.1, []
    for i, name in enumerate(("dense", "fission", "thin")):
        plus, minus = (
            phantom(
                histories=150_000,
                materials=phantom_materials(name, 1 + sign * step),
                seed=2 * i + (sign > 0) + 10,
                survival_biasing=True,
            )
            for sign in (1, -1)
        )
        slopes.append(
            {
                k: mc.Estimate(
                    (plus[k].mean - minus[k].mean) / (2 * step),
                    np.hypot(plus[k].std_dev, minus[k].std_dev) / (2 * step),
                )
                for k in plus
            }
        )
    return slopes


@pytest.mark.parametrize("biasing", [False, True], ids=["analog", "survival"])
@pytest.mark.parametrize(
    ("tracking", "parameters"),
    [
        ("surface", (0, 1, 2)),
        ("delta", (0, 1, 2)),
    ],
)
def test_derivatives(finite_differences, tracking, parameters, biasing):
    result = phantom(tracking, 100_000, slopes=True, survival_biasing=biasing)
    z = []
    for name, estimate in result.items():
        if isinstance(name, tuple) and name[0] == "response":
            continue  # without derivatives
        for i in parameters:
            slope, reference = estimate.derivatives[i], finite_differences[i][name]
            spread = np.hypot(slope.std_dev, reference.std_dev)
            same = slope.mean == reference.mean
            z.append(
                ((slope.mean - reference.mean) / np.where(same, 1, spread)).ravel()
            )
    z = np.concatenate(z)
    assert np.abs(z).max() < 5
    assert np.mean(z**2) < 2.5  # the tallies are strongly correlated


def test_derivative_of_attenuation_with_delta_tracking():
    medium = one_group(0.0)
    voxels = np.zeros((2, 2, 2), int)
    grid = mc.VoxelGrid((-1, -1, 0), (1, 1, 2), voxels, [medium], tracking="delta")
    cells = [mc.Cell(grid.region("vacuum"), grid)]
    current = Tally.surface(exit_plane(cells), derivatives=True)
    source = mc.Source.point((0.1, 0.1, 1e-9), **ONWARD)
    parameters = [mc.Parameter(medium)]
    result = simulate(cells, source, [current], 20_000, parameters=parameters)
    check(mc.Estimate(*_first(result[current].derivatives[0])), -2 * math.exp(-2))


# Statistics ----------------------------------------------------------------


@pytest.mark.parametrize("mode", ["analog", "windows", "until precise"])
def test_confidence_intervals_cover_the_truth(mode):
    exact, runs, medium = 0.0129192, 160, one_group(0.5)  # 5 mean free paths

    def problem(seed, windows=None):
        cells = mc.slabs([(5, medium)])
        current = Tally.surface(exit_plane(cells))
        source = mc.Source.point(ENTRANCE, **ONWARD)
        biasing = mode != "analog"
        return current, simulate(
            cells,
            source,
            [current],
            seed=seed,
            threads=1,
            survival_biasing=biasing,
            weight_windows=windows,
        )

    windows = None
    if mode != "analog":
        current, simulation = problem(1000)
        mesh = mc.Mesh((-1000, -1000, 0), (1000, 1000, 5), (1, 1, 10))
        windows = simulation.optimize(current, mesh, histories=4000)
    z = []
    for seed in range(runs):
        current, simulation = problem(seed, windows)
        if mode == "until precise":
            result = simulation.run(relative_error=0.06)[current]
            assert result.total.relative_error <= 0.06
        else:
            result = simulation.run(4000 if mode == "analog" else 1000)[current]
        z.append((result.total.mean - exact) / result.total.std_dev)
    for limit, probability in ((1, 0.6827), (1.96, 0.95)):
        spread = math.sqrt(probability * (1 - probability) / runs)
        covered = np.mean(np.abs(z) < limit)
        assert abs(covered - probability) < 4 * spread


def set_clock(monkeypatch, slowdown):
    """Let every step take a second, and each one ``slowdown`` longer than the last."""
    ticks = itertools.accumulate(1 + slowdown * i for i in itertools.count())
    clock = SimpleNamespace(monotonic=ticks.__next__)
    monkeypatch.setattr(mc.simulation, "time", clock)


def test_statistical_checks(monkeypatch):
    # the figure of merit is per second, and a busy computer has no steady speed
    set_clock(monkeypatch, slowdown=0)
    medium = one_group(0.5)
    flux = Tally.cell(ball(medium, 3), name="flux in the ball")
    result = simulate(flux.cells, None, [flux], 50_000)[flux]
    checks = result.checks()
    assert len(checks) == 10
    assert all(checks.values())
    assert result.tail_slope > 3
    assert result.variance_of_variance[0] < 0.01
    assert result.total.mean == pytest.approx(result.mean[0])
    assert "flux in the ball" in result.summary()
    # a detector in a scattering medium has infinite variance
    detector = Tally.detector([(0, 0, 2)])
    result = simulate([ball(medium, 9)], None, [detector], 50_000)[detector]
    assert not all(result.checks().values())


def test_figure_of_merit_checks(monkeypatch):
    flux = Tally.cell(ball(one_group(0.5), 3))
    checks = {}
    for slowdown in (0, 0.02, 1):
        set_clock(monkeypatch, slowdown)
        checks[slowdown] = simulate(flux.cells, None, [flux], 50_000)[flux].checks()
    failed = {s: {c for c, ok in checks[s].items() if not ok} for s in checks}
    trend, constant = "figure of merit has no trend", "figure of merit is constant"
    assert failed == {0: set(), 0.02: {trend}, 1: {trend, constant}}


# Reproducibility -----------------------------------------------------------


def mixed_problem(threads=1, windows=False, record=False, seed=3):
    medium = one_group(0.7, fission=0.1, nu=2.0)
    cell = ball(medium, 3)
    surface = cell.region.surfaces[0]
    mesh = mc.Mesh((-3, -3, -3), (3, 3, 3), (3, 3, 3))
    tallies = [
        Tally.surface(surface, derivatives=True),
        Tally.mesh(mesh),
        Tally.detector([(0, 0, 1.5)], exclusion=0.1),
    ]
    simulation = simulate(
        [cell],
        mc.Source.sphere(1),
        tallies,
        parameters=[mc.Parameter(medium)],
        survival_biasing=True,
        threads=threads,
        seed=seed,
        record=[surface] if record else [],
    )
    if windows:
        simulation.optimize(tallies[0], mesh, histories=1000, iterations=4)
    return simulation


def state(simulation):
    engine = simulation.engine
    parts = [[engine.samples]]
    for i in range(len(simulation.tallies)):
        parts += [engine.moments(i).ravel(), engine.total_moments(i)]
        parts.append(engine.largest_scores(i))
    return np.concatenate(parts)


@pytest.mark.parametrize("windows", [False, True])
def test_results_do_not_depend_on_threads(windows):
    states = []
    for threads in (1, 2, 7):
        simulation = mixed_problem(threads, windows)
        simulation.run(5123)
        states.append(state(simulation))
    assert np.array_equal(states[0], states[1])
    assert np.array_equal(states[0], states[2])
    other = mixed_problem(windows=windows, seed=4)
    other.run(5123)
    assert not np.array_equal(states[0], state(other))


def test_criticality_does_not_depend_on_threads():
    cells, source = critical_sphere(PU, 6.082547)
    results = [
        simulate(cells, source, threads=n).criticality(1000, inactive=5, active=10)
        for n in (1, 5)
    ]
    assert np.array_equal(results[0].k_cycles, results[1].k_cycles)


@pytest.mark.parametrize(
    "parts",
    [
        [2000, 1000, 3000],
        pytest.param(
            [150, 1001, 4849],
        ),
    ],
)
def test_split_runs(parts):
    whole, split = mixed_problem(), mixed_problem(threads=3)
    whole.run(sum(parts))
    for n in parts:
        split.run(n)
    np.testing.assert_allclose(state(whole), state(split), rtol=1e-9)
    if all(n % 200 == 0 for n in parts):
        assert np.array_equal(state(whole), state(split))


def test_checkpoint(tmp_path):
    whole, first, second = mixed_problem(), mixed_problem(), mixed_problem(threads=2)
    whole.run(4000)
    first.run(2000)
    first.save(tmp_path / "checkpoint")
    second.load(tmp_path / "checkpoint")
    assert np.array_equal(state(first), state(second))
    assert first.engine.counters() == second.engine.counters()
    result = second.run(2000)
    assert result.histories == 4000
    assert np.array_equal(state(whole), state(second))
    with pytest.raises(ValueError, match="different seed"):
        mixed_problem(seed=5).load(tmp_path / "checkpoint")
    with pytest.raises(ValueError, match="different problem"):
        simulate([ball(PU, 1)]).load(tmp_path / "checkpoint")


def test_checkpoint_keeps_windows_and_crossings(tmp_path):
    whole, first = (mixed_problem(windows=True, record=True) for _ in range(2))
    whole.run(4000)
    first.run(2000)
    first.save(tmp_path / "checkpoint")
    second = mixed_problem(record=True)
    second.load(tmp_path / "checkpoint")
    second.run(2000)
    assert np.array_equal(state(whole), state(second))
    assert np.array_equal(whole.crossings(), second.crossings())
    other = mixed_problem(record=True)
    other.cells[0].density = 0.9
    with pytest.raises(ValueError, match="different problem"):
        other.load(tmp_path / "checkpoint")


def test_changes_after_a_run():
    flux = Tally.everywhere("flux")
    simulation = simulate([ball(one_group(0.5), 3)], None, [flux])
    simulation.cells[0].density = 2  # nothing was run yet
    dense = simulation.run(2000)[flux].mean
    simulation.threads = 2
    simulation.run(200)
    changes = (
        lambda: setattr(simulation.cells[0], "density", 1),
        lambda: setattr(simulation, "source", mc.Source.point((1, 0, 0))),
        lambda: setattr(simulation, "seed", 5),
        lambda: simulation.tallies.append(Tally.everywhere("total")),
    )
    for change in changes:
        change()
        with pytest.raises(RuntimeError, match="reset"):
            simulation.run(200)
        simulation.reset()
        simulation.run(200)
    assert simulation.run(2000)[flux].mean < dense + 1
    # results of a criticality calculation are not continued, so changes are welcome
    simulation = simulate([ball(PU, 3)], tallies=[flux])
    simulation.criticality(200, inactive=1, active=10)
    assert simulation.histories == 2000
    simulation.cells[0].density = 0.5
    assert simulation.run(400).histories == 400


def test_changes_of_limits_and_data():
    simulation = simulate([ball(None, 1)], max_records=10)
    simulation.record = simulation.cells[0].region.surfaces
    simulation.run(200)
    simulation.reset()
    simulation.max_records = 1000
    simulation.run(200)
    assert len(simulation.crossings()) == 200
    simulation.data = "elsewhere"
    with pytest.raises(RuntimeError, match="reset"):
        simulation.run(200)


def test_geometry_is_checked_as_it_is():
    a, b = mc.Sphere(1), mc.Sphere(2, boundary="vacuum")
    cells = [mc.Cell(-a, None), mc.Cell(-b, None)]
    simulation = simulate(cells)
    corners = (-2, -2, -2), (2, 2, 2)
    with pytest.raises(ValueError, match="overlap"):
        simulation.check_geometry(*corners)
    cells[1].region = +a & -b
    simulation.check_geometry(*corners)
    simulation.run(200)
    cells[1].region = -b
    with pytest.raises(ValueError, match="overlap"):
        simulation.check_geometry(*corners)
    cells[1].region = +a & -b
    assert simulation.run(200).histories in (200, 400)


def test_source_arrays_of_other_kinds():
    class Column:
        def __array__(self, dtype=None, copy=None):
            return np.array([1.0, 2.0], dtype=dtype)

    source = mc.Source.particles(np.zeros((2, 3)), weights=Column(), energies=range(1))
    source = mc.Source.particles(np.zeros((2, 3)), weights=Column())
    flux = Tally.everywhere("flux")
    result = simulate([ball(None, 1)], source, [flux], 200)
    assert result[flux].mean == pytest.approx(1.5)


def test_summary_of_criticality():
    flux = Tally.everywhere("flux")
    simulation = simulate([ball(PU, 6)], tallies=[flux])
    text = simulation.criticality(200, inactive=5, active=20).summary()
    assert "20 active cycles" in text
    assert "[ ]" not in text
    simulation = simulate(
        [ball(PU, 6)], tallies=[Tally.detector([(0, 0, 5)], collided_only=True)]
    )
    with pytest.raises(ValueError, match="collided_only"):
        simulation.criticality(200)


def test_results_by_name_and_after_pickling():
    tallies = [Tally.everywhere("flux", name="a"), Tally.everywhere("total", name="b")]
    result = simulate([ball(one_group(0.5), 3)], None, tallies, 400)
    copy, same = pickle.loads(pickle.dumps((result, tallies[1])))
    values = {r.mean.item() for r in (result["b"], result[1], copy["b"], copy[same])}
    assert len(values) == 1
    with pytest.raises(KeyError, match="not a tally"):
        copy[tallies[1]]


def test_crossings_of_criticality():
    cells, source = critical_sphere(PU, 6.082547)
    surface = cells[0].region.surfaces[0]
    current = Tally.surface(surface)
    simulation = simulate(cells, source, [current], record=[surface])
    result = simulation.criticality(500, inactive=5, active=20)
    crossings = simulation.crossings()
    assert simulation.histories == 10_000
    leakage = crossings["weight"].sum() / simulation.histories
    assert leakage == pytest.approx(result[current].mean[0, 0])
    assert crossings["history"].max() > 9000
    assert np.all(np.diff(crossings["history"]) >= 0)


def test_recorded_crossings():
    simulation = mixed_problem(threads=2, record=True)
    result = simulation.run(2000)
    crossings = simulation.crossings()
    r, u = crossings["position"], crossings["direction"]
    np.testing.assert_allclose(np.linalg.norm(r, axis=1), 3)
    np.testing.assert_allclose(np.linalg.norm(u, axis=1), 1)
    assert np.all((r * u).sum(axis=1) > 0)
    assert np.all(np.diff(crossings["history"]) >= 0)
    leakage = result[simulation.tallies[0]].mean[0, 0]
    assert crossings["weight"].sum() / 2000 == pytest.approx(leakage)
    # the recorded particles are a source for the next problem
    outside = mc.Cell(+simulation.record[0] & -mc.Sphere(5, boundary="vacuum"), None)
    source = mc.Source.particles(r, u, [0] * len(r), crossings["weight"])
    flux = Tally.cell(outside)
    track = simulate([outside], source, [flux], len(r))[flux].mean
    assert 2 < track / crossings["weight"].mean() < 4


def test_full_list_of_crossings():
    simulation = simulate([ball(None, 1)], record=[], max_records=150)
    simulation.record = simulation.cells[0].region.surfaces
    simulation.run(200)
    with pytest.warns(UserWarning, match="50 crossings were not recorded"):
        assert len(simulation.crossings()) == 150


class _Interrupted(Exception):
    pass


@pytest.mark.skipif(not hasattr(signal, "setitimer"), reason="needs POSIX timers")
def test_interrupted_run_leaves_a_valid_state():
    def interrupt(*_):
        raise _Interrupted

    simulation = mixed_problem(threads=2)
    previous = signal.signal(signal.SIGVTALRM, interrupt)
    signal.setitimer(signal.ITIMER_VIRTUAL, 0.2)
    try:
        with pytest.raises(_Interrupted):
            simulation.run(10**9)
    finally:
        signal.setitimer(signal.ITIMER_VIRTUAL, 0)
        signal.signal(signal.SIGVTALRM, previous)
    done = simulation.engine.samples
    assert done % 200 == 0
    seconds, trend = simulation._seconds, simulation._trends[0]
    assert seconds >= 0.05
    assert trend[-1][0] == done
    simulation.run(200)
    whole = mixed_problem()
    whole.run(done + 200)
    assert np.array_equal(state(simulation), state(whole))


# Geometry ------------------------------------------------------------------


def isotropic_field(r, n=60_000):
    """Particles entering a sphere, whose flux is 1/(pi r^2) all over its inside."""
    rng = np.random.default_rng(8)
    x = rng.normal(size=(n, 3))
    x /= np.linalg.norm(x, axis=1)[:, None]
    helper = np.where(np.abs(x[:, :1]) < 0.9, [[1.0, 0, 0]], [[0, 1.0, 0]])
    a = np.cross(x, helper)
    a /= np.linalg.norm(a, axis=1)[:, None]
    mu, phi = np.sqrt(rng.random((n, 1))), 2 * np.pi * rng.random((n, 1))
    b = np.cross(x, a)
    u = np.sqrt(1 - mu**2) * (np.cos(phi) * a + np.sin(phi) * b) - mu * x
    return mc.Source.particles(x * r * (1 - 1e-9), u, [0] * n)


def _solids():
    axis = (1, 2, -0.5)
    length = math.sqrt(5.25)

    def cut(distance):
        return mc.Plane(axis, distance * length)

    rng = np.random.default_rng(5)
    turn, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    m, c = turn @ np.diag([1 / 4, 1 / 9, 1.0]) @ turn.T, np.array([0.5, -0.3, 0.7])
    ellipsoid = mc.Quadric(
        [
            *np.diag(m),
            *(2 * m[0, 1], 2 * m[1, 2], 2 * m[0, 2]),
            *(-2 * m @ c),
            c @ m @ c - 1,
        ]
    )
    a, b = mc.Sphere(2, (-1, 0, 0)), mc.Sphere(2, (1, 0, 0))
    whole, lens = 32 / 3 * math.pi, 10 / 3 * math.pi
    cube, hole = mc.box((-2, -2, -2), (2, 2, 2)), mc.Cylinder(1)
    cylinder = -mc.Cylinder(1.3, axis, (0.2, 0.3, 0.1))
    cone = mc.Cone(0.7, axis)
    saddle = mc.Quadric([1, -1, 0, 0, 0, 0, 0, 0, -1, 0])
    waist = mc.Quadric([1, 1, -1, 0, 0, 0, 0, 0, 0, -1])
    return {
        "tilted cylinder": (cylinder & +cut(-2) & -cut(1.5), 3.5 * math.pi * 1.69),
        "cone": (-cone & +cut(0) & -cut(3), 9 * math.pi * 0.49),
        "double cone": (-cone & +cut(-2) & -cut(3), 35 / 3 * math.pi * 0.49),
        "ellipsoid": (-ellipsoid, 8 * math.pi),
        "hyperboloid": (-waist & +mc.ZPlane(-1) & -mc.ZPlane(2), 6 * math.pi),
        "saddle": (mc.box((-1, -1, -1), (1, 1, 1)) & -saddle, 4),
        "union": (-a | -b, 2 * whole - lens),
        "difference": (-a & ~-b, whole - lens),
        "exclusive or": ((-a | -b) & ~(-a & -b), 2 * whole - 2 * lens),
        "nested complements": (~(~cube | ~(~(-hole))), 64 - 4 * math.pi),
    }


@pytest.mark.parametrize("name", _solids())
def test_volumes(name):
    region, volume = _solids()[name]
    r = 5.0
    outside = -mc.Sphere(r, boundary="vacuum")
    cells = [mc.Cell(region & outside, None), mc.Cell(~region & outside, None)]
    track = Tally.cell(cells)
    source = isotropic_field(r)
    result = simulate(cells, source, [track], 60_000)
    assert result.counters["lost"] == 0
    area = math.pi * r**2
    estimate = mc.Estimate(result[track].mean * area, result[track].std_dev * area)
    volumes = np.array([volume, 4 / 3 * math.pi * r**3 - volume])
    check(estimate, volumes, precision=0.04)


def tracks(cells, position, direction):
    """Track length of a ray in each of the cells, which must be void."""
    flux = Tally.cell(cells)
    source = mc.Source.point(position, direction=direction)
    result = simulate(cells, source, [flux], 200)
    assert result.counters["lost"] == 0
    return result[flux].mean


@pytest.mark.parametrize("offset", [1e-15, -1e-15, -1e-12, -1e-8, -1e-4])
def test_grazing_a_sphere(offset):
    a, b = mc.Sphere(1), mc.Sphere(5, boundary="vacuum")
    cells = [mc.Cell(-a, None), mc.Cell(+a & -b, None)]
    chord = 2 * math.sqrt(max(0, -2 * offset - offset**2))
    y = 1 + offset
    inside, outside = tracks(cells, (-3, y, 0), (1, 0, 0))
    assert inside == pytest.approx(chord, abs=2e-7)
    assert inside + outside == pytest.approx(3 + math.sqrt(25 - y**2))


def test_rays_that_touch_a_solid():
    """Rounding may put the tangent point inside of it."""
    rng = np.random.default_rng(0)
    for _ in range(60):
        r, y = round(rng.uniform(0.5, 3), 1), round(rng.uniform(-3, 3), 1)
        ball, outside = mc.Sphere(r, (0, y, 0)), mc.Sphere(9, boundary="vacuum")
        cells = [mc.Cell(-ball, None), mc.Cell(+ball & -outside, None)]
        z = (r, -r)[rng.integers(2)]
        inside, rest = tracks(cells, (0, -7, z), (0, 1, 0))
        assert inside == pytest.approx(0, abs=1e-6)
        assert inside + rest == pytest.approx(7 + math.sqrt(81 - z**2))


def test_slanted_rays_through_tangents_and_tips():
    """The point of contact is only known up to rounding errors."""
    outside = mc.Sphere(30, boundary="vacuum")
    pipe = mc.Cylinder(0.6, point=(2.4, 1.5, 1.1))
    cells = [mc.Cell(-pipe & -outside, None), mc.Cell(+pipe & -outside, None)]
    inside = tracks(cells, (-1.08, -2.14, 1.1), (0.6, 0.8, 0))[0]
    assert inside == pytest.approx(0, abs=1e-6)

    tip = np.array([1, -2, 3.3])
    cone, plane = mc.Cone(1, apex=tip), mc.ZPlane(3.3)
    funnel = -cone & +plane
    cells = [mc.Cell(-outside & funnel, None), mc.Cell(-outside & ~funnel, None)]
    rng = np.random.default_rng(2)
    u = rng.normal(size=(300, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    flux = Tally.cell(cells[0])
    source = mc.Source.particles(tip - 5 * u, u)
    result = simulate(cells, source, [flux], 300)
    assert result.counters["lost"] == 0
    b = u @ tip
    ahead = -b + np.sqrt(b**2 - tip @ tip + 900)
    length = np.where(u[:, 2] > math.sqrt(0.5), ahead, 0)
    length += np.where(u[:, 2] < -math.sqrt(0.5), 5, 0)
    assert result[flux].mean.item() == pytest.approx(length.mean(), rel=1e-6)

    ball = mc.Sphere(3.7, (0.2, 1.8, -0.1))
    cells = [mc.Cell(-ball, one_group(0.0, total=9.0)), mc.Cell(+ball & -outside, None)]
    start, end = np.array([-12.36, -8.78, -0.1]), np.array([3.84, 12.82, -0.1])
    detector = Tally.detector([end])
    seen = simulate(cells, mc.Source.point(start), [detector], 200)[detector].mean
    distance = np.linalg.norm(end - start)
    assert seen.item() == pytest.approx(1 / (4 * math.pi * distance**2))


@pytest.mark.parametrize("swap", [False, True])
def test_union_with_two_boundaries_in_one_plane(swap):
    faces = ["vacuum"] * 6, ["vacuum", "reflective"] + ["vacuum"] * 4
    parts = [mc.box((0, y, 0), (10, y + 10, 10), b) for y, b in zip((0, 10), faces)]
    region = parts[1] | parts[0] if swap else parts[0] | parts[1]
    cells = [mc.Cell(region, None)]
    for y, length in ((5, 5), (15, 15)):
        assert tracks(cells, (5, y, 5), (1, 0, 0)) == pytest.approx([length])


@pytest.mark.parametrize("order", [(0, 1), (1, 0)])
def test_boxes_side_by_side(order):
    """The top planes of both go on over the other, but only one is entered."""
    regions = [mc.box((x, 0, 0), (x + 1, 1, 1)) for x in (0, 1)]
    world = -mc.Sphere(9, boundary="vacuum")
    for i in order:
        world = world & ~regions[i]
    cells = [mc.Cell(r, None) for r in (*regions, world)]
    tops = [max(r.surfaces, key=lambda s: s.normal[2] * s.offset) for r in regions]
    tallies = [Tally.surface(t) for t in tops]
    source = mc.Source.point((1.5, 0.5, 5), direction=(0, 0, -1))
    record = [s for r in regions for s in r.surfaces]
    simulation = simulate(cells, source, tallies, record=record)
    result = simulation.run(200)
    assert [result[t].total.mean for t in tallies] == [0, 1]
    for wanted, count in ((cells[0], 0), (cells[1], 200), (cells[:2], 200)):
        assert len(mc.entering(simulation, wanted)) == count


def test_one_record_for_a_crossing_of_two_surfaces():
    boxes = [mc.box((0, 0, z), (1, 1, z + 1)) for z in (0, 1)]
    world = -mc.Sphere(9, boundary="vacuum") & ~boxes[0] & ~boxes[1]
    cells = [mc.Cell(r, None) for r in (*boxes, world)]
    record = [s for r in boxes for s in r.surfaces]
    source = mc.Source.point((0.5, 0.5, -3), **ONWARD)
    simulation = simulate(cells, source, record=record)
    simulation.run(200)
    assert simulation.crossings()["repeat"].sum() == 200
    assert len(mc.entering(simulation, cells[1])) == 200


@pytest.mark.parametrize("r", [1e6, 1e8])
def test_ground_and_air_with_spheres_of_their_own(r):
    soil, air = (mc.Sphere(r, (0, 0, -r)) for _ in range(2))
    region = mc.box((-20, -20, -20), (20, 20, 20), "vacuum")
    cells = [mc.Cell(region & -soil, one_group(0.5)), mc.Cell(region & +air, None)]
    currents = [Tally.surface(s) for s in (soil, air)]
    source = mc.Source.point((0, 0, 9), angle=30, direction=(0, 0, -1))
    result = simulate(cells, source, currents, 20_000)
    assert result.counters["lost"] == 0
    down, up = result[currents[0]].mean[0, 1], result[currents[0]].mean[0, 0]
    assert down == 1
    assert 0.1 < up < 0.3
    assert np.array_equal(result[currents[0]].mean, result[currents[1]].mean)


@pytest.mark.parametrize("angle", [20, 30, 45, 60, 72, 90, 120])
@pytest.mark.parametrize("complement", [False, True])
def test_rays_in_and_into_a_wedge_of_mirrors(angle, complement):
    """Mirrors do not change the distance from the axis, whatever is hit."""
    first = 17.3
    azimuths = np.radians([first, first + angle])
    low, high = (
        mc.Plane((-math.sin(a), math.cos(a), 0), 0, boundary="reflective")
        for a in azimuths
    )
    wedge = ~(-low | +high) if complement else +low & -high
    wedge = wedge & +mc.ZPlane(-3, boundary="reflective")
    wedge = wedge & -mc.ZPlane(3, boundary="reflective")
    radii = (1, 2, 4)
    shells = [mc.Cylinder(r) for r in radii]
    shells[-1].boundary = "vacuum"
    cells = [
        mc.Cell(wedge & -s if i == 0 else wedge & -s & +shells[i - 1], None)
        for i, s in enumerate(shells)
    ]
    starts, directions = [], []
    for azimuth in (*azimuths, azimuths.mean()):
        out = np.array([math.cos(azimuth), math.sin(azimuth), 0])
        across = np.array([-out[1], out[0], 0])
        for r in (0, 0.5, 1, 2, 3):
            for z in (-3, 0):
                inwards = 1 if azimuth == azimuths[0] else -1
                for u in (out, -out, inwards * across, inwards * across - out):
                    if r > 0 or u is out:
                        starts.append(r * out + [0, 0, z])
                        directions.append(u / np.linalg.norm(u))
    flux = Tally.cell(cells)
    source = mc.Source.particles(starts, directions)
    result = simulate(cells, source, [flux], len(starts))
    assert result.counters["lost"] == 0
    starts, directions = np.array(starts), np.array(directions)
    b = (starts * directions)[:, :2].sum(axis=1)
    square = (starts[:, :2] ** 2).sum(axis=1)
    chords = []
    for r in radii:
        half = np.sqrt(np.maximum(b**2 - square + r**2, 0))
        chords.append(np.maximum(half - b, 0) - np.maximum(-half - b, 0))
    exact = np.diff(np.mean(chords, axis=1), prepend=0)
    assert result[flux].mean == pytest.approx(exact, abs=1e-6)


def test_beam_in_the_mirror_plane_of_a_union():
    mirrors = [p(0, boundary="reflective") for p in (mc.XPlane, mc.YPlane)]
    parts = [mc.box((-5, -5, z), (5, 5, z + 10), "vacuum") for z in (0, 10)]
    region = (parts[0] | parts[1]) & +mirrors[0] & +mirrors[1]
    assert tracks([mc.Cell(region, None)], (0, 0, 1), (0, 0, 1)) == pytest.approx([19])


def far_surface(kind, distance):
    point = (0, 0, distance)
    if kind == "sphere":
        return mc.Sphere(1, point)
    if kind == "cylinder along":
        return mc.Cylinder(1)
    if kind == "cylinder across":
        return mc.Cylinder(1, (1, 0, 0), point)
    if kind == "cone":
        return mc.Cone(1e-9, radius=1)
    square = (1, 1, 1, 0, 0, 0, 0, 0, -2 * distance, distance**2 - 1)
    return mc.Quadric(square)


@pytest.mark.parametrize("distance", [0, 3e3, 1e5])
@pytest.mark.parametrize(
    "kind", ["sphere", "cylinder along", "cylinder across", "cone", "quadric"]
)
def test_far_surfaces_are_crossed_once(kind, distance):
    """Coordinates are too coarse there to tell on which side a particle is."""
    solid = far_surface(kind, distance)
    outside = mc.Sphere(5, (0, 0, distance), boundary="vacuum")
    cells = [mc.Cell(-solid & -outside, None), mc.Cell(+solid & -outside, None)]
    current = Tally.surface(solid)
    rng = np.random.default_rng(3)
    start = np.c_[rng.uniform(-0.5, 0.5, (400, 2)), np.full(400, distance)]
    start[:, 0] = -3
    source = mc.Source.particles(start, np.tile([1, 0.01, 0.02], (400, 1)))
    if kind == "cylinder across":
        source = mc.Source.particles(start[:, [1, 0, 2]], [[0.01, 1, 0.02]] * 400)
    simulation = simulate(cells, source, [current], record=[solid])
    result = simulation.run(400)
    assert result.counters["lost"] == 0
    assert result[current].mean.tolist() == [[1, 1]]
    assert len(simulation.crossings()) == 800


def test_mirror_far_from_the_origin():
    mirror = mc.Sphere(1, (1e4, 2e4, 0), boundary="reflective")
    flux = Tally.everywhere("flux")
    cells = [mc.Cell(-mirror, one_group(0.0, total=0.5))]
    result = simulate(cells, mc.Source.point((1e4, 2e4, 0.5)), [flux], 20_000)
    assert result.counters["lost"] == 0
    check(result[flux], 2, precision=0.01)


def test_touching_solids_with_surfaces_of_their_own():
    shield, detector = (mc.box((-5, -5, z), (5, 5, z + 3)) for z in (0, 3))
    outside = -mc.Sphere(20, boundary="vacuum") & ~shield & ~detector
    faces = [
        next(s for s in box.surfaces if isinstance(s, mc.ZPlane) and s.offset == 3)
        for box in (shield, detector)
    ]
    cells = [mc.Cell(r, None) for r in (shield, detector, outside)]
    currents = [Tally.surface(f) for f in faces]
    source = mc.Source.point((0, 0, 1))
    simulation = simulate(cells, source, currents, record=[faces[1]])
    result = simulation.run(5000)
    seen = result[currents[0]].mean
    assert seen[0, 0] > 0.2
    assert np.array_equal(seen, result[currents[1]].mean)
    assert len(simulation.crossings()) == round(5000 * seen[0, 0])
    entering = mc.entering(simulate(cells, source, record=detector.surfaces), cells[1])
    assert len(entering) == 0  # nothing was run


def test_beam_between_two_materials():
    """Collisions happen on the very surface, and scatter to both sides of it."""
    middle = mc.XPlane(0)
    region = mc.box((-9, -9, 0), (9, 9, 9), "vacuum")
    cells = [
        mc.Cell(region & -middle, one_group(1.0)),
        mc.Cell(region & +middle, one_group(0.0, total=5.0)),
    ]
    absorbed, current = Tally.everywhere("absorption"), Tally.surface(middle)
    results = []
    for x in (0, -1e-6):
        source = mc.Source.point((x, 0, 0), **ONWARD)
        result = simulate(cells, source, [absorbed, current], 5000)
        results.append([result[absorbed].mean, result[current].mean[0, 0]])
    assert results[0] == pytest.approx(results[1], rel=1e-3)


@pytest.mark.parametrize("tracking", ["surface", "delta"])
@pytest.mark.parametrize("corner", [-10, 0])
def test_beam_along_the_faces_of_a_voxel_grid(tracking, corner):
    """The axis of a quarter phantom, between two mirrors."""
    lower, upper = (corner, corner, 0), (corner + 10, corner + 10, 5)
    grid = mc.VoxelGrid(
        lower, upper, np.zeros((2, 2, 5), int), [one_group(0.0)], tracking=tracking
    )
    sides = ["reflective"] * 4 + ["vacuum"] * 2
    absorbed = Tally.everywhere("absorption")
    source = mc.Source.point(**ONWARD)
    result = simulate([mc.Cell(grid.region(sides), grid)], source, [absorbed], 4000)
    check(result[absorbed], 1 - math.exp(-5), precision=0.02)
    assert result.counters["lost"] == 0


def test_periodic_plane_meets_mirror():
    x = [mc.XPlane(v) for v in (-1, 1)]
    y = [mc.YPlane(v, boundary="reflective") for v in (-1, 1)]
    mc.periodic(*x)
    ends = [mc.ZPlane(z, boundary="reflective") for z in (-1, 1)]
    region = +x[0] & -x[1] & +y[0] & -y[1] & +ends[0] & -ends[1]
    flux = Tally.everywhere("flux")
    cells = [mc.Cell(region, one_group(0.0, total=0.5))]
    source = mc.Source.point(direction=(1, 1, 0))
    result = simulate(cells, source, [flux], 10_000)
    assert result.counters["lost"] == 0
    check(result[flux], 2, precision=0.02)


def test_through_shared_edges_and_apex():
    x, y = ([p(v) for v in (-1, 0, 1)] for p in (mc.XPlane, mc.YPlane))
    height = +mc.ZPlane(-1) & -mc.ZPlane(1)
    cells = [
        mc.Cell(+x[i] & -x[i + 1] & +y[j] & -y[j + 1] & height, None)
        for i in (0, 1)
        for j in (0, 1)
    ]
    block = +x[0] & -x[2] & +y[0] & -y[2] & height
    cells.append(mc.Cell(~block & -mc.Sphere(5, boundary="vacuum"), None))
    root = math.sqrt(2)
    exact = [root, 0, 0, root, 5]
    assert tracks(cells, (-2, -2, 0), (1, 1, 0)) == pytest.approx(exact)
    cone, sphere = mc.Cone(1), mc.Sphere(5, boundary="vacuum")
    cells = [mc.Cell(-cone & -sphere, None), mc.Cell(+cone & -sphere, None)]
    assert tracks(cells, (0, 0, -2), (0, 0, 1)) == pytest.approx([7, 0])
    # it only touches the tip
    assert tracks(cells, (-2, 0, 0), (1, 0, 0)) == pytest.approx([0, 7])


def _beam_into_corner(kind, direction):
    faces = "reflective" if kind == "reflective" else "transmission"
    planes = [p(v, boundary=faces) for p in (mc.XPlane, mc.YPlane) for v in (-1, 1)]
    if kind == "periodic":
        mc.periodic(*planes[:2])
        mc.periodic(*planes[2:])
    ends = [mc.ZPlane(z, boundary="reflective") for z in (-1, 1)]
    region = +planes[0] & -planes[1] & +planes[2] & -planes[3] & +ends[0] & -ends[1]
    mesh = Tally.mesh(mc.Mesh((-1, -1, -1), (1, 1, 1), (1, 1, 1)))
    cells = [mc.Cell(region, one_group(0.0, total=0.5))]
    result = simulate(cells, mc.Source.point(direction=direction), [mesh], 10_000)
    track = result[mesh].total
    check(mc.Estimate(track.mean, track.std_dev), 1 / 0.5, precision=0.02)


@pytest.mark.parametrize(
    ("kind", "direction"),
    [
        ("reflective", (1, 0.3, 0)),
        ("periodic", (1, 0.3, 0)),
        pytest.param(
            "reflective",
            (1, 1, 0),
        ),
        pytest.param(
            "periodic",
            (1, 1, 0),
        ),
    ],
)
def test_beam_in_lattice_cell(kind, direction):
    _beam_into_corner(kind, direction)


def test_beam_into_edge_of_mirror_and_vacuum():
    sides = [mc.XPlane(-1), mc.XPlane(1, boundary="reflective")]
    top = mc.YPlane(1, boundary="vacuum")
    region = +sides[0] & -sides[1] & +mc.YPlane(-1) & -top
    region &= +mc.ZPlane(-1) & -mc.ZPlane(1)
    leakage, mirrored = Tally.surface(top), Tally.surface(sides[1])
    source = mc.Source.point(direction=(1, 1, 0))
    result = simulate([mc.Cell(region, None)], source, [leakage, mirrored], 200)
    assert result.counters["lost"] == 0
    assert result.counters["leakage"] == 200
    assert result[leakage].mean[0, 0] == 1
    assert result[mirrored].mean[0, 0] == 1


def test_surfaces_do_nothing_inside_a_cell():
    """The face of a box that was cut out of a cell goes on inside that cell."""
    hole = mc.box((-1, -1, 4), (1, 1, 6), "vacuum")
    bottom = min(
        (s for s in hole.surfaces if isinstance(s, mc.ZPlane)), key=lambda s: s.offset
    )
    outside = mc.Cell(-mc.Sphere(10, boundary="vacuum") & ~hole, None)
    current = Tally.surface(bottom)
    for x, crossings, track in ((0, 1, 4), (2, 0, math.sqrt(96))):
        source = mc.Source.point((x, 0, 0), **ONWARD)
        length = Tally.cell(outside)
        tallies = [current, length]
        simulation = simulate([outside], source, tallies, record=[bottom])
        result = simulation.run(200)
        assert result[current].total.mean == crossings
        assert result[length].mean[0] == pytest.approx(track)
        assert len(simulation.crossings()) == 200 * crossings
    detector = Tally.detector([(2, 0, 9)])
    result = simulate([outside], mc.Source.point((2, 0, 0)), [detector], 200)
    assert result[detector].mean[0] == pytest.approx(1 / (4 * math.pi * 81))


@pytest.mark.parametrize("boundary", ["vacuum", "reflective"])
def test_boundary_on_the_face_of_a_solid(boundary):
    # two distinct surfaces at the same place, of which only the other is a boundary
    a, b = mc.ZPlane(1), mc.ZPlane(1, boundary=boundary)
    outside = mc.Sphere(3, boundary="vacuum")
    cells = [mc.Cell(-a & -outside & -b, None), mc.Cell(+a & -outside & -b, None)]
    expected = [1, 0] if boundary == "vacuum" else [1 + 4, 0]
    assert tracks(cells, (0, 0, 0), (0, 0, 1)) == pytest.approx(expected)


def test_vacuum_boundary_around_a_union():
    parts = [mc.box((x, -1, -1), (x + 3, 1, 1), "vacuum") for x in (-2, -1)]
    cell = mc.Cell(parts[0] | parts[1], None)
    assert tracks([cell], (0, 0, 0), (1, 0, 0)) == pytest.approx([2])


@pytest.mark.parametrize("size", [1e-5, 1e5, 1e7])
def test_scale_of_the_geometry(size):
    a, b = mc.Sphere(size), mc.Sphere(3 * size, boundary="vacuum")
    cells = [mc.Cell(-a, None), mc.Cell(+a & -b, None)]
    lengths = tracks(cells, (0, 0, 0), (1, 2, 3)) / size
    assert lengths == pytest.approx([1, 2])


def test_geometry_errors():
    medium = one_group(0.5)
    a, b = mc.ZPlane(0), mc.ZPlane(1)
    outside = mc.Sphere(5, boundary="vacuum")
    gap = [mc.Cell(-a & -outside, medium), mc.Cell(+b & -outside, medium)]
    with pytest.raises(RuntimeError, match="geometry has a gap"):
        simulate(gap, mc.Source.point((0, 0, -1)), (), 1000)
    with pytest.raises(RuntimeError, match="started outside every cell"):
        simulate([ball(medium, 1)], mc.Source.point((3, 0, 0)), (), 1000)
    with pytest.raises(RuntimeError, match="enclose the geometry"):
        simulate([mc.Cell(+mc.ZPlane(-1), None)], mc.Source.point(**ONWARD), (), 200)
    overlap = [ball(medium, 2), ball(medium, 1)]
    with pytest.raises(ValueError, match="overlap"):
        simulate(overlap).check_geometry((-2, -2, -2), (2, 2, 2))
    simulate(overlap[:1]).check_geometry((-2, -2, -2), (2, 2, 2))


def test_surface_tally_without_a_cell():
    cells = [ball(None, 2)]
    current = Tally.surface(mc.ZPlane(1))
    try:
        result = simulate(cells, mc.Source.point(**ONWARD), [current], 200)
    except ValueError:
        return
    assert result[current].mean[0, 0] == 1


# Photons -------------------------------------------------------------------

EDGE, LINE, YIELD = 88e3, 75e3, 0.8
ELECTRON = 510998.95
THOMSON = 0.6652458705  # barn


def klein_nishina(energy):
    """Cross section per electron (barn) and mean energy given to the electron."""
    k = np.atleast_1d(energy)[:, None] / ELECTRON
    mu, weight = np.polynomial.legendre.leggauss(200)
    ratio = 1 / (1 + k * (1 - mu))
    density = 3 / 8 * THOMSON * ratio**2 * (ratio + 1 / ratio - 1 + mu**2) * weight
    total = density.sum(axis=1)
    return total, np.atleast_1d(energy) * (density * (1 - ratio)).sum(axis=1) / total


@pytest.fixture(scope="module")
def library(tmp_path_factory):
    """Made-up elements that each isolate a process, in the format of OpenMC.

    H scatters like free electrons. Fe only absorbs, with a K shell that fluoresces.
    O only makes pairs, and absorbs below 1 MeV. C does everything.
    """
    h5py = pytest.importorskip("h5py")
    path = tmp_path_factory.mktemp("photon data")
    energy = np.geomspace(1e3, 2e7, 400)
    # as in real libraries, the edge is a single grid point after a gap
    energy = np.r_[energy[energy < 80e3], 80e3, EDGE, energy[energy > EDGE]]
    k_shell = int(np.searchsorted(energy, EDGE))
    zero = np.zeros_like(energy)
    compton = klein_nishina(energy)[0]
    absorption = 1e3 * (energy / 1e4) ** -2.5
    pair = np.where(energy > 1.1e6, np.log(np.maximum(energy, 1.1e6) / 1.0e6), 0)
    elements = {
        "H": (zero, compton, zero, zero),
        "Fe": (zero, zero, absorption, zero),
        "O": (zero, zero, np.where(energy < 1e6, 2.0, 1e-9), 10 * pair),
        "C": (40 * (energy / 1e4) ** -1.5, 6 * compton, absorption / 20, pair / 5),
    }
    x = np.r_[0, np.geomspace(1e-3, 1e9, 200)]
    entries = []
    for name, (coherent, incoherent, photoelectric, pairs) in elements.items():
        entries.append(f'<library materials="{name}" path="{name}.h5" type="photon"/>')
        with h5py.File(path / f"{name}.h5", "w") as file:
            group = file.create_group(name)
            group["energy"] = energy
            group["coherent/xs"] = coherent
            group["incoherent/xs"] = incoherent
            group["pair_production_nuclear/xs"] = pairs
            bound = 6 * x**2 / (0.05 + x**2) if name == "C" else np.ones_like(x)
            group["incoherent/scattering_factor"] = np.array([x, bound])
            group["coherent/scattering_factor"] = np.array([x, 6 / (1 + 4 * x**2) ** 2])
            shells = group.create_group("subshells")
            shells.attrs["designators"] = np.array([b"K", b"L1"])
            # above the edge, three quarters of the absorption happen in the K shell
            outer = shells.create_group("L1")
            outer.attrs["binding_energy"] = 10.0
            outer["xs"] = photoelectric
            outer["xs"].attrs["threshold_idx"] = 0
            inner = shells.create_group("K")
            inner.attrs["binding_energy"] = EDGE
            inner["xs"] = 3 * photoelectric[k_shell:]
            inner["xs"].attrs["threshold_idx"] = k_shell
            inner["transitions"] = np.array(
                [[2, 0, LINE, YIELD], [2, 2, LINE, 1 - YIELD]]
            )
            total = photoelectric.copy()
            total[k_shell:] *= 4
            group["photoelectric/xs"] = total
    text = "\n".join(["<cross_sections>", *entries, "</cross_sections>"])
    (path / "cross_sections.xml").write_text(text)
    return mc.DataLibrary(path)


def photons(cells, energy, tallies, histories, library, **kwargs):
    source = mc.Source.point(energy=energy)
    options = {"particle": "photon", "data": library, **kwargs}
    return simulate(cells, source, tallies, histories, **options)


def closed_box(material):
    return [mc.Cell(mc.box((-9, -9, -9), (9, 9, 9), "reflective"), material)]


def cross_section(library, material, energy):
    simulation = photons([ball(material, 1)], 1e6, (), None, library)
    return simulation.engine.cross_sections(0, np.atleast_1d(energy))


@pytest.mark.parametrize("biasing", [False, True], ids=["analog", "survival"])
def test_fluorescence(library, biasing):
    iron = mc.Material("iron", {"Fe": 1}, 5.0)
    below, above = cross_section(library, iron, [LINE, 1e5])[:, 0]
    flux = Tally.everywhere("flux", energy=[1e3, 74e3, 76e3, 99e3, 101e3])
    heat = Tally.everywhere("heating")
    result = photons(
        closed_box(iron), 1e5, [flux, heat], 20_000, library, survival_biasing=biasing
    )
    mean = result[flux].mean
    assert mean[0] == mean[2] == 0
    exact = np.array([0.75 * YIELD / below, 1 / above])
    check(
        mc.Estimate(mean[[1, 3]], result[flux].std_dev[[1, 3]]), exact, precision=0.02
    )
    assert float(result[heat].mean) == pytest.approx(1e5)


def test_annihilation(library):
    oxygen = mc.Material("oxygen", {"O": 1}, 5.0)
    slow, fast = cross_section(library, oxygen, [ELECTRON, 5e6])[:, 0]
    flux = Tally.everywhere("flux", energy=[1e3, 5.1e5, 5.12e5, 4.9e6, 5.1e6])
    result = photons(closed_box(oxygen), 5e6, [flux], 20_000, library)[flux]
    estimate = mc.Estimate(result.mean[[1, 3]], result.std_dev[[1, 3]])
    check(estimate, np.array([2 / slow, 1 / fast]), precision=0.02)


@pytest.mark.parametrize("energy", [1e5, 1e6, 1e7])
def test_compton_energy_transfer(library, energy):
    # The heating must equal the flux times the exact energy transfer per cm.
    hydrogen = mc.Material("hydrogen", {"H": 1}, 5.0)
    grid = np.geomspace(1e3, energy * 1.001, 400)
    sigma = cross_section(library, hydrogen, grid)[:, 0]
    total, transfer = klein_nishina(grid)
    atoms = hydrogen.elements()["H"]
    np.testing.assert_allclose(sigma, atoms * total, rtol=1e-3)
    heating = Tally.everywhere("heating")
    kerma = Tally.everywhere("flux", response=(grid, sigma * transfer))
    result = photons([ball(hydrogen, 3)], energy, [heating, kerma], 40_000, library)
    a, b = result[heating], result[kerma]
    check(a, b.mean, b.std_dev, precision=0.03)


@pytest.mark.parametrize("biasing", [False, True], ids=["analog", "survival"])
@pytest.mark.parametrize("energy", [2e4, 1e6, 1e7])
def test_photon_detectors_and_energy_balance(library, energy, biasing):
    # The detectors evaluate the angular distributions that the tracks sample.
    carbon = mc.Material("carbon", {"C": 1}, 2.0)
    r = 1.5 / cross_section(library, carbon, energy)[0, 0]
    a, b, c = mc.Sphere(r), mc.Sphere(1.95 * r), mc.Sphere(2.05 * r)
    outside = mc.Sphere(3 * r, boundary="vacuum")
    volume = 4 / 3 * math.pi * (c.r**3 - b.r**3)
    cells = [
        mc.Cell(-a, carbon),
        mc.Cell(+a & -b, None),
        mc.Cell(+b & -c, None, volume=volume),
        mc.Cell(+c & -outside, None),
    ]
    bins = [1e3, 0.7 * energy, 1.01 * energy]
    shell = Tally.cell(cells[2], energy=bins)
    detector = Tally.detector([(2 * r, 0, 0)], energy=bins)
    heating = Tally.cell(cells[0], "heating")
    leakage = Tally.surface(outside, response=([0, 1e8], [0, 1e8]))
    result = photons(
        cells,
        energy,
        [shell, detector, heating, leakage],
        60_000,
        library,
        survival_biasing=biasing,
    )
    seen = result[shell].mean > 0
    a, b = (
        mc.Estimate(result[t].mean[seen], result[t].std_dev[seen])
        for t in (detector, shell)
    )
    check(a, b.mean, b.std_dev, precision=0.15)
    balance = result[heating].total.mean + result[leakage].total.mean
    # roulette conserves the energy on average only
    assert balance == pytest.approx(energy, rel=0.01 if biasing else 1e-12)


@pytest.mark.parametrize(
    ("element", "energy", "bins"),
    [
        ("C", 4e3, [1e3, 4.1e3]),
        ("H", 1e6, [1e3, 1.1e6]),
        ("Fe", 1e5, [7e4, 8e4]),
    ],
    ids=["coherent", "incoherent", "fluorescence"],
)
def test_photon_directions(library, element, energy, bins):
    material = mc.Material(element, {element: 1}, 2.0)
    attenuation = cross_section(library, material, energy)[0, 0]
    # the bin of the fluorescence does not contain the beam
    beam = attenuation if element != "Fe" else INF
    compare_directions(
        material,
        0.7 / attenuation,
        beam,
        energy,
        bins,
        histories=100_000,
        particle="photon",
        data=library,
    )


def test_photon_derivatives(library):
    def problem(density, slopes):
        mixture = mc.Material("mixture", {"C": 1, "H": 2}, density)
        cells = [ball(mixture, 3)]
        tallies = [
            Tally.cell(cells, "heating", derivatives=slopes),
            Tally.surface(cells[0].region.surfaces, derivatives=slopes),
            Tally.detector([(0, 0, 2)], exclusion=0.5, derivatives=slopes),
        ]
        reactions = ("total", "coherent", "incoherent", "photoelectric", "pair")
        parameters = [mc.Parameter(mixture, r) for r in reactions] if slopes else []
        parameters += [mc.Parameter(mixture, nuclide=n) for n in "CH" if slopes]
        options = {"survival_biasing": True, "parameters": parameters}
        n = 50_000 if slopes else 100_000
        seed = int(100 * density)
        result = photons(cells, 3e5, tallies, n, library, seed=seed, **options)
        return [result[t] for t in tallies]

    low, high = problem(0.9, False), problem(1.1, False)
    for tally, a, b in zip(problem(1.0, True), low, high):
        total, *reactions, carbon, hydrogen = tally.derivatives
        slope = (b.mean - a.mean) / 0.2
        error = np.hypot(a.std_dev, b.std_dev) / 0.2
        seen = total.mean != 0
        check(
            mc.Estimate(total.mean[seen], total.std_dev[seen]), slope[seen], error[seen]
        )
        np.testing.assert_allclose(sum(d.mean for d in reactions), total.mean)
        np.testing.assert_allclose(carbon.mean + hydrogen.mean, total.mean)


def test_no_absorption_by_a_shell_below_its_edge(library):
    iron = mc.Material("iron", {"Fe": 1}, 5.0)
    below = cross_section(library, iron, [79e3, 87e3])[:, 0]
    assert below[1] < below[0]


def test_missing_data(library, monkeypatch):
    gold = [ball(mc.Material("gold", {"Au": 1}, 19.3), 1)]
    with pytest.raises(KeyError, match="no photon data for Au"):
        photons(gold, 1e6, (), 200, library)
    monkeypatch.delenv("OPENMC_CROSS_SECTIONS", raising=False)
    with pytest.raises(FileNotFoundError, match="OPENMC_CROSS_SECTIONS"):
        photons(gold, 1e6, (), 200, None)


# Wrong input ---------------------------------------------------------------

MEDIUM = one_group(0.6)
FISSILE = one_group(0.5, fission=0.3, nu=2.0)


def run(source=None, tallies=None, cells=None, histories=200, **kwargs):
    tallies = [Tally.everywhere("flux")] if tallies is None else tallies
    return simulate(cells or [ball(MEDIUM, 3)], source, tallies, histories, **kwargs)


def with_cell(make_tally, **kwargs):
    cell = ball(MEDIUM, 3, **kwargs)
    return run(tallies=[make_tally(cell)], cells=[cell])


def run_photons(**source):
    # a void needs no data, and the source is checked before
    simulation = mc.Simulation([ball(None, 3)], mc.Source.point(**source), data=None)
    simulation._native_source()


def window(**kwargs):
    mesh = mc.Mesh((-3, -3, -3), (3, 3, 3), (1, 1, 1))
    return run(weight_windows=mc.WeightWindows(mesh, [0.1], **kwargs))


def slopes(parameter):
    return run(
        tallies=[Tally.everywhere("flux", derivatives=True)], parameters=parameter
    )


@pytest.mark.parametrize(
    "action",
    [
        lambda: run(cells=[mc.Cell(-mc.Sphere(1), "water")]),
        lambda: run(cells=[ball(MEDIUM, 1), ball(PU_2G, 2)]),
        lambda: run(histories=-5),
        lambda: run(seed=-1),
        lambda: run(tallies=[Tally.cell(ball(MEDIUM, 1))]),
        lambda: run(tallies=[Tally.everywhere("heating")]),
        lambda: run(tallies=[Tally.everywhere("flux", derivatives=True)]),
        lambda: run(tallies=[Tally.cell([])]),
        lambda: run(mc.Source.particles([])),
        lambda: run(mc.Source.particles([[0, 0, 0]], weights=[0])),
        lambda: run(mc.Source.particles([[0, 0, 0]] * 2, [[0, 0, 1]])),
        lambda: run(mc.Source.point(energy=mc.watt())),
        lambda: slopes([mc.Parameter(MEDIUM, "scater")]),
        lambda: slopes([mc.Parameter(WATER)]),
        lambda: slopes([mc.Parameter(MEDIUM)] * 33),
        lambda: run_photons(),
        lambda: run_photons(energy=mc.discrete([1e5, 1e6], [1])),
        lambda: run_photons(energy=mc.discrete([1e5, 1e6], [1, NAN])),
        lambda: mc.Sphere(-1),
        lambda: mc.Sphere(NAN),
        lambda: mc.Sphere(1, boundary="glass"),
        lambda: mc.Plane((0, 0, 0), 1),
        lambda: mc.Quadric([1, 2, 3]),
        lambda: mc.box((1, 0, 0), (0, 1, 1)),
        lambda: mc.slabs([]),
        lambda: mc.periodic(mc.ZPlane(0), mc.XPlane(1)),
        lambda: mc.periodic(mc.ZPlane(0), mc.ZPlane(0)),
        lambda: mc.Cell(-mc.Sphere(1), MEDIUM, density=NAN),
        lambda: mc.Material("x", {"Xx": 1}, 1.0),
        lambda: mc.Material("x", {"H": 1}, 0.0),
        lambda: mc.Material("x", {"H": NAN}, 1.0),
        lambda: mc.Material("x", {}, 1.0),
        lambda: mc.MultigroupMaterial("x", 1.0, [[1.1]]),
        lambda: mc.MultigroupMaterial("x", 1.0, [[0.5]], mean_cosine=0.5),
        lambda: mc.MultigroupMaterial("x", 1.0, [[0.5]], chi=[-1]),
        lambda: mc.VoxelGrid((0, 0, 0), (1, 1, 1), np.ones((1, 1, 1), int), [MEDIUM]),
        lambda: mc.VoxelGrid((0, 0, 0), (1, 1, 1), np.zeros((1, 1, 1)), [MEDIUM]),
        lambda: mc.Mesh((0, 0, 0), (1, 1, NAN), (1, 1, 1)),
        lambda: mc.Mesh((0, 0, 0), (1, 1, 1), (1, 1, 0)),
        lambda: Tally.everywhere("fluxx"),
        lambda: Tally.everywhere("flux", energy=[2, 1]),
        lambda: Tally.everywhere("flux", estimator="tracklength"),
        lambda: Tally.everywhere("flux", response=([1, 0], [1, 1])),
        lambda: Tally.detector([(0, 0, 0)], exclusion=-1),
        lambda: window(survival_ratio=7),
        lambda: mc.Simulation([], mc.Source.point(), particle="multigroup").run(1),
        lambda: mc.Simulation([ball(MEDIUM, 1)], particle="multigroup").run(1),
        lambda: mc.Simulation([ball(MEDIUM, 1)], particle="electron"),
        lambda: mc.Simulation([ball(None, 1)], mc.Source.point()).criticality(),
        lambda: simulate([ball(MEDIUM, 1)]).run(),
        lambda: simulate([ball(MEDIUM, 1)]).run(relative_error=0.1),
        lambda: simulate([ball(FISSILE, 1)]).criticality(10),
    ],
)
def test_wrong_input_is_refused(action):
    with pytest.raises((ValueError, TypeError)):
        action()


def test_unsupported_combinations():
    mirror = [mc.Cell(-mc.Sphere(3, boundary="reflective"), MEDIUM)]
    detector = [Tally.detector([(1, 0, 0)])]
    with pytest.raises(ValueError, match="reflective"):
        run(tallies=detector, cells=mirror)
    with pytest.raises(ValueError, match="cone"):
        run(mc.Source.point(angle=20, **ONWARD), detector)
    flux = Tally.everywhere("flux", derivatives=True)
    simulation = simulate(
        [ball(FISSILE, 3)], tallies=[flux], parameters=[mc.Parameter(FISSILE)]
    )
    with pytest.raises(ValueError, match="derivatives"):
        simulation.criticality()
    with pytest.raises(RuntimeError, match="fission source died out"):
        simulate([ball(MEDIUM, 3)]).criticality(1000)


PLAUSIBLE = {
    "group beyond the data": lambda: run(mc.Source.point(energy=1)),
    "position nan": lambda: run(mc.Source.point((NAN, 0, 0))),
    "direction zero": lambda: run(mc.Source.point(direction=(0, 0, 0))),
    "angle without direction": lambda: run(mc.Source.point(angle=10)),
    "angle above 180": lambda: run(mc.Source.point(angle=200, **ONWARD)),
    "source radius negative": lambda: run(mc.Source.sphere(-1)),
    "source inside out": lambda: run(mc.Source.sphere(1, inner=2)),
    "source axis zero": lambda: run(mc.Source.cylinder(1, 1, axis=(0, 0, 0))),
    "energy negative": lambda: run_photons(energy=-1e6),
    "energy nan": lambda: run_photons(energy=NAN),
    "negative probability": lambda: run_photons(energy=mc.discrete([1, 2], [-1, 2])),
    "edges not ascending": lambda: run_photons(energy=mc.histogram([2, 1, 5], [1, 1])),
    "watt negative": lambda: run_photons(energy=mc.watt(-1)),
    "maxwell zero": lambda: run_photons(energy=mc.maxwell(0)),
    "centre nan": lambda: run(cells=[mc.Cell(-mc.Sphere(3, (NAN, 0, 0)), MEDIUM)]),
    "quadric nan": lambda: mc.Quadric([NAN] * 10),
    "python and": lambda: -mc.Sphere(1) and -mc.ZPlane(0),
    "density infinite": lambda: mc.Cell(-mc.Sphere(1), MEDIUM, density=INF),
    "voxel density infinite": lambda: mc.VoxelGrid(
        (0, 0, 0), (1, 1, 1), np.zeros((1, 1, 1), int), [MEDIUM], [[[INF]]]
    ),
    "volume negative": lambda: mc.Cell(-mc.Sphere(1), MEDIUM, volume=-1),
    "cross section nan": lambda: one_group(0.5, total=NAN),
    "nu negative": lambda: one_group(0.5, fission=0.1, nu=-2),
    "mean cosine nan": lambda: one_group(0.5, mean_cosine=NAN),
    "thermal table as string": lambda: mc.Material("x", {"H": 1}, 1, thermal="c_H"),
    "cell twice in a tally": lambda: with_cell(lambda c: Tally.cell([c, c])),
    "surface twice in a tally": lambda: with_cell(
        lambda c: Tally.surface(c.region.surfaces * 2)
    ),
    "detector nan": lambda: run(tallies=[Tally.detector([(NAN, 0, 0)])]),
    "detector outside": lambda: run(tallies=[Tally.detector([(9, 0, 0)])]),
    "bin edges nan": lambda: Tally.everywhere("flux", energy=[0, NAN, 2]),
    "response nan": lambda: Tally.everywhere("flux", response=([0, 1], [1, NAN])),
    "mesh infinite": lambda: mc.Mesh((-INF, 0, 0), (1, 1, 1), (1, 1, 1)),
    "parameter energies reversed": lambda: slopes(
        [mc.Parameter(MEDIUM, energy=(1, 0))]
    ),
    "parameter of photons": lambda: slopes([mc.Parameter(MEDIUM, "coherent")]),
    "split into none": lambda: window(max_split=0),
    "cutoff nan": lambda: run(survival_biasing=True, weight_cutoff=NAN),
    "cutoff negative": lambda: run(survival_biasing=True, weight_cutoff=-1),
    "energy cutoff nan": lambda: run(energy_cutoff=NAN),
    "cell beyond its grid": lambda: run(
        cells=[
            ball(mc.VoxelGrid((0,) * 3, (1,) * 3, np.zeros((1,) * 3, int), [MEDIUM]), 3)
        ]
    ),
    "mesh too large": lambda: mc.Mesh((0, 0, 0), (1, 1, 1), (1 << 16, 1 << 16, 1)),
    "too many bins": lambda: run(
        tallies=[
            Tally.mesh(
                mc.Mesh((0, 0, 0), (1, 1, 1), (1 << 15, 1 << 15, 1)),
                energy=[0, 0.2, 0.4, 0.6],
            )
        ]
    ),
    "cell listed twice": lambda: run(cells=[ball(MEDIUM, 1)] * 2),
    "no time": lambda: simulate([ball(MEDIUM, 1)]).run(200, max_seconds=0),
    "k_guess zero": lambda: simulate([ball(FISSILE, 3)]).criticality(100, k_guess=0),
}


@pytest.mark.parametrize(
    "action",
    [pytest.param(f, id=name) for name, f in PLAUSIBLE.items()],
)
def test_plausible_wrong_input_is_refused(action):
    with pytest.raises((ValueError, TypeError)):
        action()


def test_supercritical_fixed_source():
    with pytest.raises(RuntimeError, match="critical"):
        simulate([ball(PU, 12)], None, (), 1000)
