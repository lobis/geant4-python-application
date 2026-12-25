"""Compare the native transport engine with exact answers and with OpenMC.

Every line shows a result, its reference and their difference in standard errors (z).
Of 100 correct results, about 5 have |z| > 2 and hardly any |z| > 3. The exit status
is 1 if any |z| exceeds 4.

    python validate.py
    python validate.py --data /path/to/cross_sections.xml --scale 10

With --data, photon transport is compared with results of OpenMC 0.15.3 for the
ENDF/B-VII.1 library (https://openmc.org/data). OpenMC includes the Doppler broadening
of Compton scattering, which hardly matters for these integral quantities.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
import warnings

import numpy as np

from geant4_python_application import transport as mc

Tally = mc.Tally


class Report:
    def __init__(self):
        self.z = []

    def title(self, text: str) -> None:
        print(f"\n{text}\n{'-' * len(text)}")

    def add(self, name: str, value, error, reference, reference_error=0.0) -> None:
        value, error, reference, reference_error = (
            float(np.ravel(x)[0]) for x in (value, error, reference, reference_error)
        )
        spread = math.hypot(error, reference_error)
        if spread == 0:
            z = 0.0 if math.isclose(value, reference, rel_tol=1e-9) else math.inf
        else:
            z = (value - reference) / spread
        self.z.append(z)
        flag = "  <--" if abs(z) > 3 else ""
        print(
            f"{name:44s} {value:12.6g} +- {error:<8.2g} {reference:12.6g} "
            f"+- {reference_error:<8.2g} z = {z:+5.1f}{flag}"
        )

    def summary(self) -> int:
        z = np.abs(self.z)
        print(
            f"\n{len(z)} comparisons: {np.mean(z > 1):.0%} beyond 1 (32% expected), "
            f"{np.mean(z > 2):.0%} beyond 2 (5%), largest {z.max():.1f} standard errors"
        )
        return int(z.max() > 4)


def ball(material, r, **kwargs):
    return mc.Cell(-mc.Sphere(r, boundary="vacuum"), material, **kwargs)


def shell_volume(inner, outer):
    return 4 / 3 * math.pi * (outer**3 - inner**3)


def exit_plane(cells):
    planes = [s for s in cells[-1].region.surfaces if isinstance(s, mc.ZPlane)]
    return max(planes, key=lambda s: s.offset)


# Los Alamos report LA-13511: analytical benchmarks of criticality codes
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


def criticality(report: Report, scale: float) -> None:
    report.title("Multiplication factors (LA-13511)")

    def sphere(material, r):
        return [ball(material, r)], mc.Source.sphere(r)

    side = mc.Cylinder(4.279960, boundary="vacuum")
    ends = [mc.ZPlane(z, boundary="reflective") for z in (-10, 10)]
    core, outside = mc.Sphere(6.12745), mc.Sphere(9.191176, boundary="vacuum")
    half, corner = 2.256751, (5, 5, 5)
    everywhere = mc.Source.box((-5, -5, -5), corner)
    closed = mc.box((-5, -5, -5), corner, "reflective")
    problems = {
        "Pu-239 sphere": (*sphere(PU, 6.082547), 1),
        "Pu-239 slab": (
            mc.slabs([(2 * half, PU)], half_width=50),
            mc.Source.box((-50, -50, 0), (50, 50, 2 * half)),
            1,
        ),
        "Pu-239 cylinder": (
            [mc.Cell(-side & +ends[0] & -ends[1], PU)],
            mc.Source.cylinder(side.r, 20),
            1,
        ),
        "U-235 sphere": (*sphere(U, 7.428998), 1),
        "U-235 sphere in water": (
            [mc.Cell(-core, U_B), mc.Cell(+core & -outside, WATER)],
            mc.Source.sphere(core.r),
            1,
        ),
        "Pu-239 sphere, two groups": (*sphere(PU_2G, 5.231567), 1),
        "Pu-239 infinite, two groups": ([mc.Cell(closed, PU_2G)], everywhere, 2.683767),
    }
    for name, (cells, source, k) in problems.items():
        for biasing in (False, True):
            simulation = mc.Simulation(
                cells, source, particle="multigroup", survival_biasing=biasing
            )
            with warnings.catch_warnings():
                # nothing limits the diffusion of the source along the slab
                warnings.filterwarnings("ignore", message="the fission source was")
                result = simulation.criticality(int(10_000 * scale), active=100)
            label = f"{name}{', survival biasing' if biasing else ''}"
            report.add(label, result.k.mean, result.k.std_dev, k)


def flux_shape(report: Report, scale: float) -> None:
    report.title("Flux in the critical Pu-239 sphere, relative to half the radius")
    r = 6.082547
    radii = [r * x for x in (0.23, 0.27, 0.48, 0.52, 0.73, 0.77)]
    spheres = [mc.Sphere(x) for x in radii] + [mc.Sphere(r, boundary="vacuum")]
    cells = [mc.Cell(-spheres[0], PU)] + [
        mc.Cell(+a & -b, PU, volume=shell_volume(a.r, b.r))
        for a, b in zip(spheres, spheres[1:])
    ]
    flux = Tally.cell([cells[1], cells[3], cells[5]])
    means = []
    for seed in range(20):
        simulation = mc.Simulation(
            cells,
            mc.Source.sphere(r),
            particle="multigroup",
            tallies=[flux],
            survival_biasing=True,
            seed=seed,
        )
        result = simulation.criticality(int(5000 * scale), inactive=20, active=30)
        means.append(result[flux].mean / result[flux].mean[1])
    # neighbouring cycles are correlated; independent runs are not
    mean = np.mean(means, axis=0)
    error = np.std(means, axis=0, ddof=1) / math.sqrt(len(means))
    exact = np.array([0.93538006, 0.75575352, 0.49884364])
    for i, x in ((0, 0.25), (2, 0.75)):
        report.add(f"r = {x} R", mean[i], error[i], exact[i] / exact[1])


def point_source(report: Report, scale: float) -> None:
    report.title("Flux around a point source in an infinite medium")
    exact = {
        0.5: {1: 5.8695e-2, 2: 7.9276e-3, 5: 1.2913e-4},
        0.9: {1: 1.43284e-1, 2: 3.71264e-2, 5: 2.91513e-3},
    }
    for c, fluxes in exact.items():
        medium = mc.MultigroupMaterial("medium", 1.0, [[c]])
        cells, shells, inner = [], [], None
        for r in fluxes:
            a, b = mc.Sphere(r - 0.02), mc.Sphere(r + 0.02)
            cells.append(mc.Cell(-a if inner is None else +inner & -a, medium))
            shells.append(mc.Cell(+a & -b, medium, volume=shell_volume(a.r, b.r)))
            inner = b
        outside = mc.Sphere(30, boundary="vacuum")
        cells += [*shells, mc.Cell(+inner & -outside, medium)]
        track = Tally.cell(shells)
        collision = Tally.cell(shells, estimator="collision")
        detector = Tally.detector([(0, 0, 1), (0, 2, 0)], exclusion=0.2)
        result = mc.Simulation(
            cells,
            mc.Source.point(),
            particle="multigroup",
            tallies=[track, collision, detector],
            survival_biasing=True,
        ).run(int(400_000 * scale))
        methods = (("tracks", track), ("collisions", collision), ("detector", detector))
        for name, tally in methods:
            estimate = result[tally]
            for r, mean, error in zip(fluxes, estimate.mean, estimate.std_dev):
                label = f"c = {c}, {r} mean free paths, {name}"
                report.add(label, mean, error, fluxes[r])


def slabs(report: Report, scale: float) -> None:
    report.title("Beam through a scattering slab (c = 0.5), with weight windows")
    # discrete ordinates with 128 angles: transmission, and derivatives by the
    # logarithms of the density, of scattering and of capture
    exact = {
        5: (1.291916e-2, -5.88313e-2, -2.22845e-2, -3.65467e-2),
        12: (1.96914e-5, -2.21354e-4, -8.77492e-5, -1.33601e-4),
        20: (1.04797e-8, -1.98384e-7, -8.00400e-8, -1.18335e-7),
    }
    medium = mc.MultigroupMaterial("medium", 1.0, [[0.5]])
    names = ("transmission", "d/d ln(density)", "d/d ln(scatter)", "d/d ln(capture)")
    for thickness, values in exact.items():
        cells = mc.slabs([(thickness, medium)])
        current = Tally.surface(exit_plane(cells), derivatives=True)
        simulation = mc.Simulation(
            cells,
            mc.Source.point((0, 0, 1e-9), direction=(0, 0, 1)),
            particle="multigroup",
            tallies=[current],
            parameters=[
                mc.Parameter(medium, r) for r in ("total", "scatter", "capture")
            ],
            survival_biasing=True,
        )
        shape = (1, 1, 2 * thickness)
        mesh = mc.Mesh((-1000, -1000, 0), (1000, 1000, thickness), shape)
        simulation.optimize(current, mesh, histories=4000)
        result = simulation.run(int(100_000 * scale))[current]
        for name, estimate, value in zip(names, [result, *result.derivatives], values):
            label = f"{thickness} mean free paths, {name}"
            report.add(label, estimate.mean, estimate.std_dev, value)


def multiplication(report: Report, scale: float) -> None:
    report.title("Fixed source in an infinite subcritical medium")
    capture, fission, nu = 0.3, 0.2, 1.5
    medium = mc.MultigroupMaterial("medium", 1.0, [[0.5]], fission=fission, nu=nu)
    cell = mc.Cell(mc.box((-1, -1, -1), (1, 1, 1), "reflective"), medium)
    flux = Tally.cell(cell, derivatives=True)
    exact = 1 / (capture + (1 - nu) * fission)
    slopes = {
        "total": -exact,
        "scatter": 0,
        "capture": -capture * exact**2,
        "fission": (nu - 1) * fission * exact**2,
    }
    for biasing in (False, True):
        result = mc.Simulation(
            [cell],
            mc.Source.point((0.1, 0.2, 0.3)),
            particle="multigroup",
            tallies=[flux],
            parameters=[mc.Parameter(medium, r) for r in slopes],
            survival_biasing=biasing,
        ).run(int(100_000 * scale))[flux]
        end = ", survival biasing" if biasing else ""
        report.add(f"flux{end}", result.mean, result.std_dev, exact)
        for (name, slope), d in zip(slopes.items(), result.derivatives):
            report.add(f"d flux/d ln({name}){end}", d.mean, d.std_dev, slope)


def coverage(report: Report, scale: float) -> None:
    report.title("Fraction of confidence intervals that contain the true value")
    runs, exact = int(400 * scale), 1.291916e-2
    medium = mc.MultigroupMaterial("medium", 1.0, [[0.5]])
    cells = mc.slabs([(5, medium)])
    current = Tally.surface(exit_plane(cells))

    def problem(seed, windows=None):
        return mc.Simulation(
            cells,
            mc.Source.point((0, 0, 1e-9), direction=(0, 0, 1)),
            particle="multigroup",
            tallies=[current],
            seed=seed,
            threads=1,
            survival_biasing=windows is not None,
            weight_windows=windows,
        )

    mesh = mc.Mesh((-1000, -1000, 0), (1000, 1000, 5), (1, 1, 10))
    windows = problem(10**6).optimize(current, mesh)
    modes = {
        "analog": (None, {"histories": 10_000}),
        "weight windows": (windows, {"histories": 2000}),
        "until 5% precise": (windows, {"relative_error": 0.05}),
    }
    for name, (bounds, arguments) in modes.items():
        z = []
        for seed in range(runs):
            total = problem(seed, bounds).run(**arguments)[current].total
            z.append((total.mean - exact) / total.std_dev)
        for limit, probability in ((1, 0.6827), (1.96, 0.95)):
            error = math.sqrt(probability * (1 - probability) / runs)
            covered = np.mean(np.abs(z) < limit)
            report.add(
                f"{name}, {probability:.0%} intervals", covered, error, probability
            )


# Photons from the centre of a sphere of 1 or 4 mean free paths. From OpenMC 0.15.3
# with electron_treatment="led", 800,000 histories: material, energy (eV), radius (cm),
# deposited energy (eV) and leaking photons, each with its standard error.
OPENMC = (
    ("water", 1e5, 5.86092, 17771.4, 31.5, 0.94963, 0.00092),
    ("water", 1e5, 23.443678, 77051.6, 35.6, 0.34593, 0.00063),
    ("water", 1e6, 14.157035, 381121, 418, 0.97119, 0.00097),
    ("water", 1e6, 56.62814, 912005, 259, 0.24496, 0.00056),
    ("water", 1e7, 45.177856, 5420534, 4841, 0.82291, 0.00090),
    ("water", 1e7, 180.711425, 9652442, 2176, 0.07419, 0.00034),
    ("iron", 1e5, 0.341254, 50728.4, 57.2, 0.50394, 0.00056),
    ("iron", 1e5, 1.365017, 95918.8, 25.2, 0.04200, 0.00026),
    ("iron", 1e6, 2.12129, 400533, 504, 0.81118, 0.00092),
    ("iron", 1e6, 8.485161, 923822, 241, 0.12984, 0.00041),
    ("iron", 1e7, 4.248089, 5629234, 5046, 0.84430, 0.00096),
    ("iron", 1e7, 16.992354, 9676905, 2000, 0.07627, 0.00033),
    ("lead", 1e5, 0.015891, 36400.1, 34.9, 0.71432, 0.00090),
    ("lead", 1e5, 0.063564, 85420.2, 33.0, 0.18165, 0.00044),
    ("lead", 1e6, 1.247445, 504304, 533, 0.54458, 0.00075),
    ("lead", 1e6, 4.98978, 957877, 210, 0.04908, 0.00026),
    ("lead", 1e7, 1.774028, 5941768, 5387, 0.60647, 0.00079),
    ("lead", 1e7, 7.096112, 9731712, 1900, 0.04864, 0.00028),
)
# leaking photons between 70 and 90 keV, mostly K fluorescence of lead
OPENMC_LEAD_LINES = {0.015891: (0.32681, 0.00069), 0.063564: (0.15867, 0.00039)}


def photons(report: Report, scale: float, data: str) -> None:
    report.title("Photons from the centre of a sphere, against OpenMC")
    library = mc.DataLibrary(data)
    materials = {
        "water": mc.Material("water", {"H": 2, "O": 1}, 1.0),
        "iron": mc.Material("iron", {"Fe": 1}, 7.874),
        "lead": mc.Material("lead", {"Pb": 1}, 11.35),
    }
    for seed, (name, energy, r, heat, heat_error, n, n_error) in enumerate(OPENMC, 1):
        cell = ball(materials[name], r)
        heating = Tally.cell(cell, "heating")
        leakage = Tally.surface(cell.region.surfaces)
        lines = Tally.surface(cell.region.surfaces, energy=[70e3, 90e3])
        escaped = Tally.surface(cell.region.surfaces, response=([0, 1e9], [0, 1e9]))
        result = mc.Simulation(
            [cell],
            mc.Source.point(energy=energy),
            tallies=[heating, leakage, lines, escaped],
            data=library,
            seed=seed,
        ).run(int(200_000 * scale))
        label = f"{name}, {energy / 1e6:g} MeV, {r:.3g} cm"
        a, b = result[heating], result[leakage]
        report.add(f"{label}, energy deposit", a.mean, a.std_dev, heat, heat_error)
        report.add(f"{label}, leakage", b.mean, b.std_dev, n, n_error)
        if r in OPENMC_LEAD_LINES:
            c = result[lines]
            report.add(f"{label}, 70-90 keV", c.mean, c.std_dev, *OPENMC_LEAD_LINES[r])
        total = a.total.mean + result[escaped].total.mean
        if not math.isclose(total, energy, rel_tol=1e-9):
            report.add(f"{label}, energy balance", total, 0, energy)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data", help="cross_sections.xml of a nuclear data library")
    parser.add_argument(
        "--scale", type=float, default=1.0, help="multiplies the number of histories"
    )
    args = parser.parse_args()
    if not args.scale >= 0.1:
        parser.error("--scale must be at least 0.1")
    report, start = Report(), time.monotonic()
    parts = (criticality, flux_shape, point_source, slabs, multiplication, coverage)
    for part in parts:
        part(report, args.scale)
    if args.data:
        photons(report, args.scale, args.data)
    status = report.summary()
    print(f"{time.monotonic() - start:.0f} s")
    return status


if __name__ == "__main__":
    sys.exit(main())
