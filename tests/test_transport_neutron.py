"""Tests of the continuous-energy neutron physics of the native transport engine.

They write small made-up libraries in the HDF5 format of OpenMC, whose consequences
are known exactly. Samples are compared with their exact distribution functions. The
seeds are fixed, and the limits are about five standard errors.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from geant4_python_application import transport as mc

h5py = pytest.importorskip("h5py")

Tally = mc.Tally
EV_PER_K = 8.617333262e-5
KT = 294 * EV_PER_K
ENDS = np.array([1e-5, 2e7])  # energy grid of constant cross sections


def put(group, tree):
    """Dictionaries become groups, arrays and tuples (data, attributes) data sets, and
    anything else attributes. What exists already is kept."""
    for key, value in tree.items():
        if isinstance(value, dict):
            put(group.require_group(key), value)
        elif not isinstance(value, (tuple, np.ndarray)):
            group.attrs[key] = value
        elif key not in group:
            group[key], at = value if isinstance(value, tuple) else (value, {})
            group[key].attrs.update(at)


def function(f):
    """From a number, or (x, y) or (x, y, interpolation law)."""
    if np.isscalar(f):
        return [float(f)], {"type": b"Polynomial"}
    at = {"breakpoints": [len(f[0])], "interpolation": [*f[2:], 2][:1]}
    return np.array(f[:2], float), {"type": b"Tabulated1D", **at}


class Density:
    """Probability density: ``lines`` (value, probability), then points (x, y) that
    are interpolated linearly or as a histogram."""

    def __init__(self, x, y, linear=True, lines=()):
        self.x, y, self.linear = np.array(x, float), np.array(y, float), linear
        steps = np.diff(self.x) * ((y[1:] + y[:-1]) / 2 if linear else y[:-1])
        self.y, self.c = y / steps.sum(), np.r_[0, np.cumsum(steps)] / steps.sum()
        at, p = np.reshape(np.array(lines, float), (-1, 2)).T
        rest, self.n_lines = 1 - p.sum(), len(p)
        cdf = np.r_[np.cumsum(p), 1 - rest + rest * self.c]
        self.table = np.array([np.r_[at, self.x], np.r_[p, rest * self.y], cdf])

    def cdf(self, v):
        """Distribution function of the continuous part."""
        v = np.clip(v, self.x[0], self.x[-1])
        i = np.clip(np.searchsorted(self.x, v, "right") - 1, 0, len(self.x) - 2)
        slope = np.diff(self.y) / np.diff(self.x) if self.linear else 0 * self.x
        t = v - self.x[i]
        return self.c[i] + self.y[i] * t + slope[i] * t**2 / 2


def back_to_back(densities, *more):
    """Densities in one table, with ``more`` rows."""
    table = np.concatenate([d.table for d in densities], axis=1)
    return np.array([*table, *more]), {
        "offsets": np.cumsum([0, *[d.table.shape[1] for d in densities[:-1]]]),
        "interpolation": [1 + d.linear for d in densities],
        "n_discrete_lines": [d.n_lines for d in densities],
    }


def spectra(kind, name, energies, densities, *more, law=2):
    energies = energies, {"interpolation": [[len(energies)], [law]]}
    return {"type": kind, "energy": energies, name: back_to_back(densities, *more)}


ISOTROPIC = {"type": b"uncorrelated"}


def tabular(energies, densities, **kwargs):
    law = spectra(b"continuous", "distribution", energies, densities, **kwargs)
    return {**ISOTROPIC, "energy": law}


def reaction(mt, xs, *products, start=0, cm=False, redundant=0):
    """Cross section from grid point ``start`` on, and products (yield, laws...)."""
    tree = {"mt": mt, "center_of_mass": int(cm), "redundant": redundant}
    for i, (multiplicity, *laws) in enumerate(products):
        product = {"particle": b"neutron", "n_distribution": len(laws)}
        product["emission_mode"] = b"delayed" if i else b"prompt"
        product["yield"] = function(multiplicity)
        distributions = {f"distribution_{j}": law for j, law in enumerate(laws)}
        tree[f"product_{i}"] = {**product, **distributions}
    return tree, xs, start


def elastic(xs, law=ISOTROPIC):
    return reaction(2, xs, (1, law), cm=True)


def nuclide(reactions, awr=200.0, grid=ENDS, kelvin=294, **more):
    name = f"{kelvin}K"
    tree = {"atomic_weight_ratio": awr, "kTs": {name: np.array(kelvin * EV_PER_K)}}
    tree.update(energy={name: np.array(grid, float)}, reactions={})
    for r, xs, start in reactions:
        values = np.broadcast_to(np.array(xs, float), len(grid) - start)
        at_kelvin = {name: {"xs": (values, {"threshold_idx": start})}}
        tree["reactions"][f"reaction_{r['mt']:03}"] = {**r, **at_kelvin}
    return {**tree, **more}


def thermal(xs, distribution, elastic_part=None):
    parts = {"inelastic": {"xs": function(xs), "distribution": distribution}}
    if elastic_part:
        parts["elastic"] = {"distribution": {"type": b""}, **elastic_part}
    head = {"energy_max": 4.0, "nuclides": [b"H1"], "kTs": {"294K": np.array(KT)}}
    return {**head, "294K": parts}


def discrete(energy_out, mu, skewed=False):
    """Outgoing energies [energy][out] with cosines [energy][out][mu]."""
    data = {"energy_out": energy_out, "mu_out": mu, "skewed": skewed}
    data = {key: np.array(value) for key, value in data.items()}
    return {"type": b"incoherent_inelastic_discrete", **data}


ONE_LINE = discrete([[0.02], [0.05]], [[[0.5]], [[0.5]]])


@pytest.fixture
def library(tmp_path):
    """Writes nuclides (name, data for each temperature) and thermal tables."""

    def write(*nuclides, **tables):
        text = "<cross_sections>"
        for name, *trees in [*nuclides, *tables.items()]:
            with h5py.File(tmp_path / f"{name}.h5", "w") as file:
                for tree in trees:
                    put(file, {name: tree})
            kind = "thermal" if name in tables else "neutron"
            text += f'<library type="{kind}" materials="{name}" path="{name}.h5"/>'
        (tmp_path / "cross_sections.xml").write_text(text + "</cross_sections>")
        return mc.DataLibrary(tmp_path)

    return write


def medium(composition, atoms=1.0, **kwargs):
    """Material with ``atoms`` per barn cm."""
    composition = composition if isinstance(composition, dict) else {composition: 1}
    unit = mc.Material("unit", composition, 1.0)
    density = atoms / sum(unit.atom_densities.values())
    return mc.Material("medium", composition, density, **kwargs)


def simulate(cells, source, tallies=(), **kwargs):
    if isinstance(cells, mc.Material):  # everywhere
        cells = [mc.Cell(mc.box((-1, -1, -1), (1, 1, 1), "reflective"), cells)]
    kwargs = {"particle": "neutron", "threads": 2, **kwargs}
    return mc.Simulation(cells, source, tallies=tallies, **kwargs)


def cross_sections(library, material, energies):
    return simulate(material, None, data=library).engine.cross_sections(0, energies).T


class Collided:
    """Neutrons after one collision, with their energy, direction and history.

    They fly along a needle, 40 mean free paths long and so thin that they leave it
    after the first collision."""

    def __init__(self, library, material, energy, n=40_000, **kwargs):
        outside = mc.Sphere(1e4, boundary="vacuum")
        needle = mc.box((-1e-7, -1e-7, -1), (1e-7, 1e-7, 4e3))
        cells = [mc.Cell(needle, material, density=1e-2), mc.Cell(~needle & -outside)]
        source = mc.Source.point(energy=energy, direction=(0, 0, 1))
        simulation = simulate(cells, source, data=library, record=[outside], **kwargs)
        simulation.run(n)
        out = simulation.crossings()
        x, y, self.mu = out["direction"].T
        self.azimuth = np.arctan2(y, x) / (2 * math.pi) + 0.5
        self.n, self.energy, self.start = n, out["energy"], energy
        self.weight, self.history = out["weight"], out["history"]

    def center_of_mass(self, awr):
        """Energy and cosine seen from the centre of mass."""
        v, v0 = np.sqrt(self.energy), math.sqrt(self.start) / (awr + 1)
        energy = self.energy - 2 * v * v0 * self.mu + v0**2
        return energy, (v * self.mu - v0) / np.sqrt(energy)

    def excitation(self, awr):
        """Energy that is neither with the neutron nor with the recoiling nucleus."""
        kick = 2 * np.sqrt(self.start * self.energy) * self.mu - self.start
        return self.start - self.energy - (self.energy - kick) / awr


def collide(library, energy, reactions, awr=200.0, grid=ENDS, **kwargs):
    data = library(("Fe56", nuclide(reactions, awr, grid)))
    return Collided(data, medium("Fe56"), energy, **kwargs)


def emit(library, energy, *laws, cm=False, **kwargs):
    """One neutron from every collision."""
    return collide(library, energy, [reaction(91, 1.0, (1, *laws), cm=cm)], **kwargs)


def check_uniform(*samples):
    """Values of exact distribution functions are uniform in (0, 1) and independent."""
    for u in samples:
        n = len(u)
        assert n > 300
        assert np.abs(u - 0.5).max() < 0.5 + 1e-6
        distance = np.abs(np.sort(u) - (np.arange(n) + 0.5) / n).max() + 0.5 / n
        assert distance * math.sqrt(n) < 2.75  # Kolmogorov-Smirnov test
    for u, v in zip(samples, samples[1:]):
        assert abs(np.mean((u - 0.5) * (v - 0.5))) * 12 * math.sqrt(len(u)) < 5


def check_counts(counts, shares):
    counts, p = np.ravel(counts), np.ravel(shares) / np.sum(shares)
    n = counts.sum()
    assert np.all(np.abs(counts - n * p) <= 5 * np.sqrt(n * p * (1 - p)))


def check(mean, reference, error, precision=0.02):
    assert np.all((error > 0) & (error < precision * np.abs(reference)))
    z = (mean - reference) / error
    assert np.abs(z).max() < 5, f"{mean} +- {error}, not {reference}: z = {z}"


def numeric_cdf(density, high, v):
    """Distribution function at v of a density on (0, high)."""
    root = math.sqrt(high) * np.linspace(0, 1, 4001)
    x = ((root[1:] + root[:-1]) / 2) ** 2
    c = np.r_[0, np.cumsum(density(x) * np.diff(root**2))]
    return np.interp(np.sqrt(v), root, c / c[-1])


both = pytest.mark.parametrize("biasing", [False, True], ids=["analog", "survival"])

# Cross sections and elastic scattering -------------------------------------


def test_cross_sections(library):
    rng = np.random.default_rng(5)
    grid = np.unique(np.r_[ENDS, np.exp(rng.uniform(math.log(1e-5), 16.8, 300))])
    y = rng.random((6, len(grid)))
    y[1, 7] = -0.5  # evaluations have such values; they count as zero
    y[5] *= -1  # but heating may be negative
    y[3, :201] = y[4, :91] = 0  # up to the thresholds
    nu = 2 + 1e-7 * grid
    reactions = [elastic(y[0]), reaction(102, y[1])]
    reactions += [reaction(18, y[2], (2.0, ISOTROPIC)), reaction(301, y[5])]
    reactions += [reaction(16, y[3, 200:], (2.0, ISOTROPIC), start=200)]
    reactions += [reaction(107, y[4, 90:], start=90)]
    # sums of the others, gas production and damage
    reactions += [reaction(mt, 9.0, redundant=1) for mt in (1, 4, 27, 101)]
    reactions += [reaction(mt, 9.0) for mt in (203, 444)]
    # O16 also stands in for the other isotopes of oxygen
    oxygen = nuclide([elastic(3.0)]), nuclide([elastic(5.0)], kelvin=600)
    total_nu = {"yield": function((grid, nu))}
    uranium = nuclide(reactions, grid=grid, total_nu=total_nu)
    data = library(("U235", uranium), ("O16", *oxygen))
    material = medium({"U235": 3, "O": 1}, 4.0, temperature=560)
    energies = np.r_[grid, 1.01 * grid[:-2]]
    with pytest.warns(UserWarning, match=r"560 K, .* U235 \(294K\) are more than 50 K"):
        xs = cross_sections(data, material, energies)
    y = *np.maximum(y[:5], 0), y[5], y[2] * nu
    y = [3 * np.interp(energies, grid, v) for v in y]
    scatter, capture = y[0] + y[3] + 5, y[1] + y[4]
    expected = [scatter + capture + y[2], scatter, capture, y[2], y[6]]
    assert xs[:5] == pytest.approx(np.array(expected))
    assert xs[8] == pytest.approx(y[5])


@pytest.mark.parametrize("awr", [1.0, 2.0, 12.0, 207.0])
def test_elastic_scattering(library, awr):
    out, e = collide(library, 1e6, [elastic(1.0)], awr), 1e6
    check_uniform((1 - out.energy / e) * (awr + 1) ** 2 / (4 * awr), out.azimuth)
    # targets at rest, apart from hydrogen
    assert np.abs(out.excitation(awr)).max() < e * (1e-2 if awr == 1 else 1e-9)
    assert abs(out.mu.mean() - 2 / (3 * awr)) < 5 * out.mu.std() / math.sqrt(out.n)


FORWARD = Density([-1, 1], [0, 1])
STEPS = Density([-1, -0.2, 0.5, 1], [1, 4, 2, 0], linear=False)


@pytest.mark.parametrize(("energy", "f"), [(5e4, 0), (4e5, 1 / 3), (5e6, 1)])
@pytest.mark.parametrize("cm", [True, False], ids=["elastic", "laboratory"])
def test_angular_distributions(library, energy, f, cm):
    angle = {"energy": np.array([1e5, 1e6]), "mu": back_to_back([FORWARD, STEPS])}
    law = {**ISOTROPIC, "angle": angle}
    kind = elastic(1.0, law) if cm else reaction(16, 1.0, (1, law))
    out = collide(library, energy, [kind], 12.0)
    mu = out.center_of_mass(12.0)[1] if cm else out.mu
    check_uniform((1 - f) * FORWARD.cdf(mu) + f * STEPS.cdf(mu))


# Reactions that emit neutrons ----------------------------------------------


@pytest.mark.parametrize("awr", [6.0, 56.0])
def test_level_excitation(library, awr):
    levels, ratio = np.array([0, 8e5, 1.5e6]), (awr / (awr + 1)) ** 2
    thresholds = levels * (awr + 1) / awr

    def excite(i, xs):
        law = {"type": b"level", "threshold": thresholds[i], "mass_ratio": ratio}
        products = 1, {**ISOTROPIC, "energy": law}
        return reaction(50 + i, xs, products, start=i, cm=True)

    reactions = [elastic(1.0), excite(1, [0, 1, 1, 1]), excite(2, [0, 4, 4])]
    grid = [1e-5, *thresholds[1:], 1e7, 2e7]
    middle = (thresholds[2] + 1e7) / 2
    for e, shares in ((0.999 * thresholds[1], [1, 0, 0]), (middle, [1, 1, 2])):
        out = collide(library, e, reactions, awr, grid)
        found = np.abs(out.excitation(awr)[:, None] - levels) < 1
        assert found.sum() == out.n
        check_counts(found.sum(axis=0), shares)
        for mine, threshold in zip(found.T, thresholds):
            if mine.any():
                # isotropic in the centre of mass: uniform between two limits
                v, v0 = math.sqrt(ratio * (1 - threshold / e)), 1 / (awr + 1)
                check_uniform((out.energy[mine] / e - (v - v0) ** 2) / (4 * v * v0))


@both
def test_multiplicity(library, biasing):
    # of four neutrons one makes two slow ones, two make 1.6 fast ones on average
    slow, fast = Density([1e4, 2e4], [1, 1]), Density([1e5, 3e5], [0, 1])
    laws = [tabular([1e6, 2e7], [d, d]) for d in (slow, fast)]
    reactions = [reaction(16, 1.0, (2.0, laws[0])), reaction(102, 1.0)]
    reactions += [reaction(5, 2.0, (([1e6, 3e6], [1, 2.2]), laws[1]))]
    options = {"survival_biasing": biasing, "weight_cutoff": 1e-3}
    out = collide(library, 2e6, reactions, **options)
    assert out.weight == pytest.approx(0.75 if biasing else 1.0)
    is_fast = out.energy > 5e4
    check_uniform(slow.cdf(out.energy[~is_fast]))
    check_uniform(fast.cdf(out.energy[is_fast]))
    code = np.bincount(out.history, 1 + 2 * is_fast, out.n).astype(int)
    # 2: two slow neutrons, 3: one fast neutron, 6: two of them
    check_counts(np.bincount(code), [1 - biasing, 0, 1, 0.8, 0, 0, 1.2])


LOW = Density([0, 1e5, 4e5], [1, 3, 0])
HIGH = Density([1e5, 5e5, 9e5], [2, 1, 0], linear=False)


def test_tabulated_spectra(library):
    out = emit(library, 1.5e6, tabular([1e6, 3e6], [LOW, HIGH]))
    # either spectrum, stretched to limits between those of both
    x = (out.energy - 0.25e5) / (0.75 * 4e5 + 0.25 * 9e5 - 0.25e5)
    cdf = 0.75 * LOW.cdf(4e5 * x) + 0.25 * HIGH.cdf(1e5 + 8e5 * x)
    check_uniform(cdf, (out.mu + 1) / 2)


def test_lines_and_several_laws(library):
    lines = Density([1e4, 9e4], [1, 1], lines=[(2e5, 0.2), (3e5, 0.3)])
    step = tabular([1e6, 3e6], [lines, HIGH], law=1)
    laws = {**step, "applicability": function(([1e6, 3e6], [1, 0]))}, flat(1e6, 2e6)
    laws[1]["applicability"] = function(([1e6, 3e6], [0, 1]))
    e = emit(library, 2.5e6, *laws, n=100_000).energy
    smooth, late = e < 1e5, e > 5e5
    counts = [smooth.sum(), (e == 2e5).sum(), (e == 3e5).sum(), late.sum()]
    assert sum(counts) == len(e)
    check_counts(counts, [0.125, 0.05, 0.075, 0.75])
    check_uniform((e[smooth] - 1e4) / 8e4)
    check_uniform(e[late] / 1e6 - 1)


@pytest.mark.parametrize("limit", [3e5, 9e6])
@pytest.mark.parametrize("kind", ["maxwell", "evaporation", "watt"])
def test_analytic_spectra(library, kind, limit):
    theta = function(([1e5, 1e7], [1e5, 1e6], 5))  # a square root; 4e5 at 1.6 MeV
    law = {"theta": theta, "a": theta, "b": function(4e-6), "u": 1.6e6 - limit}
    out = emit(library, 1.6e6, {**ISOTROPIC, "energy": {"type": kind.encode(), **law}})
    shape = {"maxwell": np.sqrt, "evaporation": np.array}
    shape = shape.get(kind, lambda e: np.sinh(np.sqrt(4e-6 * e)))
    assert out.energy.max() <= limit
    cdf = numeric_cdf(lambda e: shape(e) * np.exp(-e / 4e5), limit, out.energy)
    check_uniform(cdf, (out.mu + 1) / 2)


@pytest.mark.parametrize("n", [3, 4, 5])
def test_phase_space(library, n):
    law = {"type": b"nbody", "n_particles": n, "total_mass": 4.0, "q_value": -2e6}
    out = emit(library, 9e6, {**law, "atomic_weight_ratio": 2.0})
    top, power = 3 / 4 * (2 / 3 * 9e6 - 2e6), 1.5 * n - 4
    cdf = numeric_cdf(lambda e: np.sqrt(e) * (top - e) ** power, top, out.energy)
    check_uniform(cdf, (out.mu + 1) / 2)


@pytest.mark.parametrize("linear", [True, False], ids=["linear", "histogram"])
@pytest.mark.parametrize("kind", ["correlated", "kalbach"])
def test_angles_that_depend_on_the_outgoing_energy(library, kind, linear):
    # spectra in proportion to the incident energy, so that interpolation is exact
    x, r, a = np.array([0, 0.3, 0.8]), [0.1, 0.5, 1.0], [0.5, 2.0, 4.0]
    unit, *densities = (Density(x * e, [1, 2, 1], linear) for e in (1, 1e6, 4e6))
    if kind == "correlated":
        cosines = [FORWARD, STEPS, Density([-1, 0], [1, 2])]
        mu, at = back_to_back(cosines * 2)
        more = at["interpolation"], at["offsets"]
        law = spectra(b"correlated", "energy_out", [1e6, 4e6], densities, *more)
        out = emit(library, 2e6, {**law, "mu": mu})
        energy = unit.cdf(out.energy / 2e6)
        # the nearer point in terms of probability, or the lower one of a histogram
        borders = (unit.c[1:] + unit.c[:-1]) / 2 if linear else unit.c[1:-1]
        nearest = np.searchsorted(borders, energy)
        mu = np.choose(nearest, [c.cdf(out.mu) for c in cosines])
    else:
        name, more = "distribution", (r * 2, a * 2)
        law = spectra(b"kalbach-mann", name, [1e6, 4e6], densities, *more)
        e, mu = emit(library, 2e6, law, cm=True, awr=20.0).center_of_mass(20.0)
        energy, i = unit.cdf(e / 2e6), np.searchsorted([0.3], e / 2e6)
        r, a = (np.interp(e / 2e6, x, v) if linear else np.take(v, i) for v in (r, a))
        mu = np.sinh(a * mu) + np.sinh(a) + r * (np.cosh(a * mu) - np.cosh(a))
        mu /= 2 * np.sinh(a)
    check_uniform(energy, mu)


def flat(low, high):
    return tabular([1.0, 2e7], [Density([low, high], [1, 1])] * 2)


@both
def test_fission_neutrons(library, biasing):
    # two kinds of fission with 2.4 prompt neutrons at 0.5 MeV and 0.6 delayed ones
    nu, delayed = ([0, 1e6], [2.0, 2.8]), (0.6, flat(1e3, 1e4))
    reactions = [reaction(18, 4.0, (2.4, ISOTROPIC), redundant=1), reaction(102, 1.0)]
    reactions += [reaction(19, 1.0, (nu, flat(1e5, 2e5)), delayed)]
    # drawn again if above the end of the data at 20 MeV
    reactions += [reaction(20, 3.0, (nu, flat(1e7, 3e7)), delayed)]
    grid, options = [1e-5, 1e6, 2e7], {"survival_biasing": biasing}
    out = collide(library, 0.5e6, reactions, grid=grid, **options)
    # 3 neutrons in four of five collisions, sampled as 2 or 3 in all of them
    assert np.all(out.weight == 1)
    check_counts(np.bincount(np.bincount(out.history)), [0, 0, 0.6, 0.4])
    low, high = np.array([1e3, 1e5, 1e7]), np.array([1e4, 2e5, 2e7])
    u = (out.energy[:, None] - low) / (high - low)
    found = np.abs(u - 0.5) < 0.5
    check_counts(found.sum(axis=0), [0.2, 0.2, 0.6])
    for v, mine in zip(u.T, found.T):
        check_uniform(v[mine], (out.mu[mine] + 1) / 2)


# Two groups below and above 100 keV: fission spectrum, nu, and cross sections
CHI, NU, POISON = np.array([[0.3, 0.7], [2.4, 3.0], [0.5, 0.1]])
FISSION, CAPTURE = np.array([[1.0, 0.5], [1.5, 1.2]])


@pytest.fixture
def multiplying(library):
    grid = [1e-5, 1e5, 1e5 + 1e-3, 2e7]
    chi = Density([1e3, 1e4, 1e6, 2e6], [CHI[0] / 9e3, 0, CHI[1] / 1e6, 0], False)
    products = (grid, NU.repeat(2)), tabular([1.0, 2e7], [chi, chi])
    fuel = [elastic(2.0), reaction(18, FISSION.repeat(2), products)]
    fuel += [reaction(102, CAPTURE.repeat(2))]
    poison = [elastic(1.0), reaction(102, POISON.repeat(2))]
    # so heavy that scattering does not change the energy
    fuel, poison = (nuclide(reactions, 1e6, grid) for reactions in (fuel, poison))
    data = library(("U235", fuel), ("Fe56", poison))
    return data, medium({"U235": 1, "Fe56": 1}, 2.0)


def production(fission=1.0, capture=1.0, slow_poison=1.0):
    """The multiplication factor, and the fission neutrons made in both groups by a fast
    source neutron and all of its progeny."""
    poison = POISON * [slow_poison, 1]
    m = NU * fission * FISSION / (fission * FISSION + capture * CAPTURE + poison)
    k = CHI @ m
    return k, m * (CHI * m[1] / (1 - k) + [0, 1])


@both
def test_multiplication_and_derivatives(multiplying, biasing):
    data, material = multiplying
    parameters = [
        mc.Parameter(material, "fission"),
        mc.Parameter(material, "capture", nuclide="U235"),
        mc.Parameter(material, "absorption", nuclide="Fe56", energy=(0, 1e5)),
        mc.Parameter(material, "scatter"),  # changes nothing
    ]
    options = {"parameters": parameters, "survival_biasing": biasing, "data": data}
    made = Tally.everywhere("nu-fission", energy=[0, 1e5, 2e7], derivatives=True)
    source = mc.Source.point(energy=1.5e6)
    result, other = (
        simulate(material, source, [made], threads=n, **options).run(40_000)[made]
        for n in (1, 2)
    )
    assert np.array_equal(result.mean, other.mean)
    check(result.mean, production()[1], result.std_dev)
    *derivatives, none = result.derivatives
    assert np.all(np.abs(none.mean) < 5 * none.std_dev)
    for i, derivative in enumerate(derivatives):
        assert np.array_equal(derivative.mean, other.derivatives[i].mean)
        up, down = 1 + 1e-4 * np.eye(3)[i], 1 - 1e-4 * np.eye(3)[i]
        exact = (production(*up)[1] - production(*down)[1]) / 2e-4
        check(derivative.mean, exact, derivative.std_dev, 0.2)
    source = mc.Source.box((-1, -1, -1), (1, 1, 1), energy=1e6)
    simulation = simulate(material, source, data=data, survival_biasing=biasing)
    # the place of a fission does not matter here
    options = {"inactive": 3, "active": 40, "entropy_shape": (1, 1, 1)}
    k = simulation.criticality(4000, **options).k
    check(k.mean, production()[0], k.std_dev, 0.005)


# Thermal motion and binding ------------------------------------------------

erf = np.vectorize(math.erf)


@pytest.mark.parametrize(("awr", "e"), [(1.0, 0.5), (1.0, 6.0), (4.0, 2.0), (12.0, 9)])
def test_scattering_by_a_free_gas(library, awr, e):
    out = collide(library, e * KT, [elastic(1.0)], awr)
    eta, rho = (awr + 1) / (2 * math.sqrt(awr)), (awr - 1) / (2 * math.sqrt(awr))

    def kernel(x):  # exact for a constant cross section; energies in kT
        a, b, sign = math.sqrt(e), np.sqrt(x), np.where(x > e, 1, -1)
        down = erf(eta * b - rho * a) - sign * erf(eta * b + rho * a)
        up = erf(eta * a - rho * b) + sign * erf(eta * a + rho * b)
        return down + np.exp(e - x) * up

    check_uniform(numeric_cdf(kernel, e + 30, out.energy / KT), out.azimuth)
    # The mean momentum is that of the centre of mass, for targets that are met in
    # proportion to their relative speed. Speeds in units of the target's sqrt(2kT/M).
    x, w = np.polynomial.legendre.leggauss(80)
    v, mu, y = 4 * (x[:, None] + 1), x, math.sqrt(awr * e)
    met = np.sqrt(v**2 + y**2 - 2 * v * y * mu) * v**2 * np.exp(-(v**2))
    met *= np.outer(w, w)
    exact = (y + awr * (met * v * mu).sum() / met.sum()) / (1 + awr) / y
    momentum = np.sqrt(out.energy / (e * KT)) * out.mu
    check(momentum.mean(), exact, momentum.std() / math.sqrt(out.n), 0.05)


@both
@pytest.mark.parametrize("awr", [1.0, 9.0])
def test_thermal_equilibrium(library, awr, biasing):
    # Neutrons born in equilibrium stay in it if the absorption goes with 1/v. The
    # scattering cross section is one that does not depend on the relative speed.
    grid = np.geomspace(1e-5, 10, 4000)
    x = np.sqrt(awr * grid / KT)
    broadened = (1 + 0.5 / x**2) * erf(x) + np.exp(-(x**2)) / (x * math.sqrt(math.pi))
    reactions = [elastic(2 * broadened), reaction(102, 0.1 * np.sqrt(KT / grid))]
    data = library(("H1", nuclide(reactions, awr, grid)))
    t = np.r_[0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 9]
    flux = Tally.everywhere("flux", energy=t * KT)
    source = mc.Source.point(energy=mc.maxwell(KT))
    options = {"data": data, "survival_biasing": biasing}
    result = simulate(medium("H1"), source, [flux], **options).run(20_000)[flux]
    exact = -10 / math.gamma(1.5) * np.diff((1 + t) * np.exp(-t))
    check(result.mean, exact, result.std_dev, 0.06)


def bound(library, table):
    data = library(("H1", nuclide([elastic(4.0)])), c_H=table)
    return data, medium("H1", thermal=["c_H"])


@pytest.mark.parametrize("skewed", [False, True], ids=["equal", "skewed"])
def test_discrete_thermal_scattering(library, skewed):
    energy = 0.01 * np.array([[1, 2, 3, 4, 5, 6], [3, 5, 7, 9, 11, 13]])
    mu = np.linspace(-0.9, 0.9, 24).reshape(2, 6, 2)
    table = thermal(([0.01, 0.05], [3.0, 1.0]), discrete(energy, mu, skewed))
    problem = bound(library, table)
    xs = cross_sections(*problem, [0.02, 3.9, 4.1])[1]
    assert xs == pytest.approx([2.5, 1.0, 4.0])
    out = Collided(*problem, 0.02)
    # equally likely cosines, but not so the energies
    energy, mu = (0.75 * v[0] + 0.25 * v[1] for v in (energy, mu))
    found = np.isclose(out.energy[:, None], energy)[:, :, None]
    found = found & np.isclose(out.mu[:, None, None], mu)
    assert found.sum() == out.n
    shares = [0.1, 0.4, 1, 1, 0.4, 0.1] if skewed else np.ones(6)
    check_counts(found.sum(axis=0), np.outer(shares, [1, 1]))


def smeared_cdf(mu, centres):
    """Two equally likely cosines (last axis), each spread evenly over a range as wide
    as the distance to the other one, or to its mirror image in -1 or 1 if nearer."""
    a, b = np.transpose(centres)
    left, right = np.minimum(b - a, 2 * (a + 1)), np.minimum(b - a, 2 * (1 - b))
    parts = [(mu - a) / left + 0.5, (mu - b) / right + 0.5]
    return np.clip(parts, 0, 1).mean(axis=0)


@pytest.mark.parametrize("e", [0.018, 0.02, 0.026])
def test_continuous_thermal_scattering(library, e):
    # of two tables the nearer one is used: that at 0.02 eV
    x, mu = np.array([0, 0.01, 0.03]), np.array([[-0.9, -0.2], [-0.5, 0.4], [0.1, 0.8]])
    near, far = Density(x, [0, 50, 20]), Density(x, [1, 1, 1])
    more = [0.02, 0.04], [near, far], np.zeros(6), 2 * np.arange(6)
    law = spectra(b"incoherent_inelastic", "energy_out", *more)
    law["mu"] = np.array([[*mu.ravel(), *-mu.ravel()]])
    out = Collided(*bound(library, thermal((ENDS, [2.0, 2.0]), law)), e)
    # the energy gained counts from the actual energy, except for large losses
    scaled, shifted = out.energy / (2 * e / 0.02 - 1), out.energy + 0.02 - e
    u = near.cdf(np.where(out.energy < e - 0.01, scaled, shifted))
    i = np.searchsorted(near.c[1:-1], u)
    f = ((u - near.c[i]) / np.diff(near.c)[i])[:, None]
    check_uniform(u, smeared_cdf(out.mu, (1 - f) * mu[i] + f * mu[i + 1]))


EDGES = np.array([2e-3, 5e-3, 1.5e-2])
COHERENT = np.array([EDGES, [0.01, 0.04, 0.05]]), {"type": b"CoherentElastic"}
INCOHERENT = [6.0, 20.0], {"type": b"IncoherentElastic"}
MIXED = {"type": b"Sum", "n": 2, "func_1": COHERENT, "func_2": INCOHERENT}
COSINES = {"mu_out": np.array([[-0.6, 0.1], [-0.2, 0.7]])}
DISCRETE = {"xs": function(([0.01, 0.03], [1, 3])), "distribution": COSINES}


@pytest.mark.parametrize(
    ("part", "bragg", "smooth"),
    [
        ({"xs": COHERENT}, 1, 0),
        ({"xs": INCOHERENT}, 0, 1),
        ({"xs": MIXED, "distribution": {"coherent": {}, "incoherent": {}}}, 1, 1),
        (DISCRETE, 0, np.array([1, 1, 2])),
    ],
    ids=["coherent", "incoherent", "mixed", "discrete"],
)
def test_elastic_thermal_scattering(library, part, bragg, smooth):
    table = thermal((ENDS, [1.0, 1.0]), ONE_LINE, part)
    problem, e = bound(library, table), np.array([1e-3, 4e-3, 0.02])
    bragg = bragg * np.array([0, 0.01, 0.05]) / e
    if part is not DISCRETE:
        smooth = smooth * 6 * (1 - np.exp(-80 * e)) / (80 * e)
    assert cross_sections(*problem, e)[1] == pytest.approx(1 + bragg + smooth)
    out = Collided(*problem, e[2])
    mu = out.mu[out.energy == e[2]]
    lines = np.abs(mu[:, None] - (1 - 2 * EDGES / e[2])) < 1e-9
    spread = mu[~lines.any(axis=1)]
    counts = [out.n - len(mu), len(spread), *lines.sum(axis=0)]
    check_counts(counts, [1, smooth[2], *bragg[2] * np.array([0.2, 0.6, 0.2])])
    if part is DISCRETE:
        check_uniform(smeared_cdf(spread, [[-0.4, 0.4]]))
    elif smooth.any():
        check_uniform(np.expm1(0.8 * (spread + 1)) / math.expm1(1.6))


# Unresolved resonances, mixtures and wrong input ---------------------------


@pytest.mark.parametrize("factors", [0, 1], ids=["values", "factors"])
@pytest.mark.parametrize(("law", "e", "f"), [(2, 25_750, 0.25), (5, 1e4, 0.5)])
def test_probability_tables(library, law, e, f, factors):
    bands = np.array([[0.2, 0.7, 1], [0.4, 0.5, 1]])
    scatter, capture = np.array([[[1, 2, 3], [3, 2, 1]], [[0.5, 1, 4], [1, 2, 8]]])
    fission = np.array([[1, 3, 2], [2, 1, 1]])
    rows = [bands, 0 * bands, scatter, fission, capture, 0 * bands]
    urr = {"energy": np.array([1e3, 1e5]), "table": np.stack(rows, axis=1)}
    urr.update(interpolation=law, multiply_smooth=factors, inelastic=51, absorption=-1)
    reactions = [elastic(0.5), reaction(18, 0.5, (2, flat(1, 10)))]
    reactions += [reaction(51, 0.25, (1, ISOTROPIC), cm=True), reaction(102, 2.0)]
    cold = nuclide(reactions, 100.0, urr={"294K": urr})
    warm = nuclide(reactions, 100.0, kelvin=900, urr={"900K": urr})
    data = library(("U238", cold, warm), ("U235", cold))
    # Behind slabs of a nuclide, the same one at another temperature, which has related
    # cross sections, and of a nuclide with cross sections of its own
    materials = [medium("U238", 0.3), medium("U238", 0.2, temperature=900)]
    cells = mc.slabs([(1, m) for m in (*materials, medium("U235", 0.4))])
    planes = [c.region.surfaces[1] for c in cells]
    current = Tally.surface(planes, energy=[e * (1 - 1e-9), e * (1 + 1e-9)])
    beam = mc.Source.point((0, 0, 1e-6), energy=e, direction=(0, 0, 1))
    result = simulate(cells, beam, [current], data=data).run(100_000)[current]

    # ranges of the random number that choose the same bands at both energies
    borders = np.r_[0, 0.2, 0.4, 0.5, 0.7, 1]
    total = np.full(5, 0.25)
    for y, smooth in ((scatter, 0.5), (fission, 0.5), (capture, 2.0)):
        a, b = (y[i][np.searchsorted(bands[i], borders[1:])] for i in (0, 1))
        value = a ** (1 - f) * b**f if law == 5 else (1 - f) * a + f * b
        total += value * (smooth if factors else 1)
    one, two, other = (np.diff(borders) @ np.exp(-t * total) for t in (0.3, 0.5, 0.4))
    expected = np.array([one, two, two * other])
    check(result.mean[:, 0, 0], expected, result.std_dev[:, 0, 0], 0.1)


def test_reactions_in_a_mixture(library):
    # carbon, and a nuclide with an elastic cross section of either 1 or 3 barn
    half, zero = np.array([[0.5, 1.0]] * 2), np.zeros((2, 2))
    rows = [half, zero, np.array([[1, 3]] * 2), zero, zero, zero]
    urr = {"energy": np.array([1e3, 1e7]), "table": np.stack(rows, axis=1)}
    urr.update(interpolation=2, multiply_smooth=0, inelastic=51, absorption=-1)
    law = {"type": b"level", "threshold": 57e3, "mass_ratio": (56 / 57) ** 2}
    level = reaction(51, 1.0, (1, {**ISOTROPIC, "energy": law}), cm=True)
    iron = nuclide([elastic(2.0), level], 56.0, urr={"294K": urr})
    carbon = nuclide([elastic(2.0), reaction(102, 4.0)], 12.0)
    data = library(("C12", carbon), ("Fe56", iron))
    out = Collided(data, medium({"C12": 1, "Fe56": 1}, 2.0), 1e6)
    lost = np.array([out.excitation(12), out.excitation(56), out.excitation(56) - 56e3])
    found = (np.abs(lost) < 1e-3).sum(axis=1)
    assert found.sum() == len(out.energy)
    parts = np.array([[4, 2, 1, 1], [4, 2, 3, 1]])  # absorbed, and these three
    shares = (parts / parts.sum(axis=1, keepdims=True)).sum(axis=0)
    check_counts([out.n - found.sum(), *found], shares)


@pytest.mark.parametrize(
    ("composition", "thermal_tables", "error", "message"),
    [
        ({"H1": 1, "Fe56": 1}, [], KeyError, "no neutron data for Fe56"),
        ({"H1": 1, "O18": 1}, [], KeyError, "no neutron data for O18"),
        ("U", [], KeyError, "no neutron data for U234"),
        ("H1", ["c_D"], KeyError, "no thermal scattering table 'c_D'; .* c_H, c_too"),
        ("O16", ["c_H"], ValueError, "none of the nuclides of c_H"),
        ("H1", ["c_H", "c_too"], ValueError, "two thermal scattering tables for H1"),
        ("H1", [], ValueError, "has 30.* MeV, but the nuclear data end at 20"),
        ("H1", ["c_H"], UserWarning, r"H1 \(294K\), c_H \(294K\) are more than 50 K"),
    ],
)
def test_messages(library, composition, thermal_tables, error, message):
    table = thermal((ENDS, [2.0, 2.0]), ONE_LINE)
    data = nuclide([elastic(4.0), reaction(102, 1.0)])
    data = library(("H1", data), ("O16", data), c_H=table, c_too=table)
    is_warning = error is UserWarning
    kelvin, energy = (345, 1.0) if is_warning else (294, 3e7)
    material = medium(composition, thermal=thermal_tables, temperature=kelvin)
    simulation = simulate(material, mc.Source.point(energy=energy), data=data)
    with (pytest.warns if is_warning else pytest.raises)(error, match=message):
        simulation.run(100)
