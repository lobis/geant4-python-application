"""Detector response: energy resolution, rates, dead time, pile-up, coincidences."""

from __future__ import annotations

import math

import numpy as np
import pytest

ak = pytest.importorskip("awkward")

from geant4_python_application import response  # noqa: E402

FWHM = 2.354820045


def steps(events, **fields):
    """Events of lists of tracks, which are lists of (energy, volume, time, ...)."""
    names = ("energy", "volume", "time", "weight")
    columns = {
        name: ak.Array([[[s[i] for s in t] for t in e] for e in events])
        for i, name in enumerate(names)
        if fields.get(name, name != "weight")
    }
    return ak.Array({"track": ak.Array({"step": ak.Array(columns)})})


def poisson(rate, n, seed):
    return response.event_times(n, rate, seed)


# ---- energy resolution


def test_broaden_width_and_mean():
    n = 200_000
    broad = response.broaden(np.full(n, 662.0), response.fwhm_at(662, 0.07), seed=1)
    sigma = 0.07 * 662 / FWHM
    assert broad.mean() == pytest.approx(662, abs=5 * sigma / math.sqrt(n))
    assert broad.std() == pytest.approx(sigma, rel=5 / math.sqrt(2 * n))
    # half of a Gaussian's height is at half of the FWHM, where 76.1% is inside
    inside = np.mean(np.abs(broad - 662) < 0.035 * 662)
    assert inside == pytest.approx(0.76097, abs=5 * math.sqrt(0.18 / n))


def test_relative_resolution_scales_with_the_root_of_the_energy():
    fwhm = response.fwhm_at(662, 0.07)
    assert fwhm(662) == pytest.approx(46.34)
    assert fwhm(np.array([165.5]))[0] / 165.5 == pytest.approx(0.14)


def test_geb_uses_the_units_of_mcnp():
    # FT8 GEB 0.0 0.031196 4.6141, a NaI detector: in MeV,
    # 0.031196 sqrt(0.662 + 4.6141 * 0.662^2) = 0.031196 * 1.638323 = 0.051109
    assert response.geb(0, 0.031196, 4.6141)(662) == pytest.approx(51.109, abs=0.001)
    assert response.geb(0.002, 0)(np.array([10.0, 1e4])) == pytest.approx([2, 2])


def test_no_hit_stays_no_hit_and_nothing_is_negative():
    energies = np.array([0.0, 1.0] * 5000)
    broad = response.broaden(energies, lambda e: np.full(e.shape, 10.0), seed=2)
    assert np.all(broad[::2] == 0)
    assert broad.min() == 0
    # P(1 + 4.25 x < 0) for a standard normal x is 0.4069
    assert np.mean(broad[1::2] == 0) == pytest.approx(0.4069, abs=0.035)
    assert energies[1] == 1.0  # the input is left alone


def test_seeds():
    resolution = response.fwhm_at(662, 0.07)
    first, again, other = (
        response.broaden(np.full(1000, 662.0), resolution, seed) for seed in (1, 1, 2)
    )
    assert np.array_equal(first, again)
    assert not np.array_equal(first, other)
    # times and energies of the same seed are independent
    gaps = np.diff(response.event_times(1001, 1e6, seed=1))
    assert abs(np.corrcoef(first, gaps)[0, 1]) < 5 / math.sqrt(1000)


def test_broaden_refuses_what_makes_no_sense():
    energies = np.array([100.0, 3000.0])
    with pytest.raises(ValueError, match="3000 keV"):
        response.broaden(energies, response.geb(0, 0.05, -0.4))
    with pytest.raises(ValueError, match="negative"):
        response.broaden([-1.0], response.fwhm_at(662, 0.07))
    with pytest.raises(ValueError, match="finite"):
        response.broaden([math.nan], response.fwhm_at(662, 0.07))
    with pytest.raises(ValueError, match=r"0\.07 for 7%"):
        response.fwhm_at(662, 7)
    with pytest.raises(TypeError, match="function"):
        response.broaden(energies, 0.07)


# ---- time and rates


def test_measuring_time():
    # 5 uCi are 185,000 decays per second
    assert response.measuring_time(185_000, 185_000) == 1
    # Cs-137, a 662 keV gamma in 85% of the decays, into a cone of 60 degrees
    cone = 0.85 * (1 - math.cos(math.radians(60))) / 2
    time = response.measuring_time(1000, 1000, events_per_decay=cone)
    assert time == pytest.approx(1 / 0.2125)


def test_event_times_are_a_poisson_process():
    n, rate = 200_000, 50_000.0
    times = response.event_times(n, rate, seed=3)
    gaps = np.diff(times)
    assert np.all(gaps >= 0)
    assert times[-1] * 1e-6 == pytest.approx(n / rate, rel=5 / math.sqrt(n))
    longer = np.mean(gaps > 20)  # than the mean
    assert longer == pytest.approx(math.exp(-1), abs=5 * 0.48 / math.sqrt(n))
    # counts in fixed intervals have the variance of their mean
    counts = np.bincount((times // 200).astype(int))[:-1]
    assert counts.var() / counts.mean() == pytest.approx(1, abs=5 * 0.01)


def test_count_rate():
    # 100 counts of 10,000 events at 1000 decays per second: 10 +- 1 per second
    rate, error = response.count_rate(np.arange(100), 10_000, 1000)
    assert rate == pytest.approx(10)
    assert error == pytest.approx(math.sqrt(0.01 * 0.99 / 9999) * 1000)
    # two counts in each event are not independent
    twice = response.count_rate(np.repeat(np.arange(100), 2), 10_000, 1000)
    assert twice == pytest.approx((2 * rate, 2 * error))
    assert response.count_rate([], 100, 1000) == (0, 0)
    with pytest.raises(ValueError, match="indices of events"):
        response.count_rate([100], 100, 1000)
    with pytest.raises(ValueError, match="flatnonzero"):
        response.count_rate(np.array([True, False]), 2, 1000)


def test_count_rate_with_weights():
    """A biased source gives the rate of the analog one, with the right error."""
    rng = np.random.default_rng(4)
    n, results = 2000, []
    for _ in range(400):
        # a rare kind of event, 1%, seen with 50%; sampled in half of the events
        rare = rng.random(n) < 0.5
        weight = np.where(rare, 0.01 / 0.5, 0.99 / 0.5)
        seen = np.flatnonzero(rare & (rng.random(n) < 0.5))
        results.append(response.count_rate(seen, n, 1e4, weights=weight[seen]))
    rates, errors = np.array(results).T
    assert rates.mean() == pytest.approx(50, abs=5 * rates.std() / 20)
    assert errors.mean() == pytest.approx(rates.std(), rel=5 / math.sqrt(800))


# ---- hits


def test_hits():
    events = steps(
        [
            [[(10, "a", 1.0), (0, "a", 9.0), (30, "a", 2.0)], [(5, "b", 1.5)]],
            [],
            [[(7, "gap", 0.0)], [(3, "b", 4.0), (1, "a", 3.0)]],
        ]
    )
    hits = response.hits(events, ["a", "b"])
    assert hits.tolist() == [
        {"event": 0, "volume": "a", "time": 1.75, "energy": 40},
        {"event": 0, "volume": "b", "time": 1.5, "energy": 5},
        {"event": 2, "volume": "a", "time": 3, "energy": 1},
        {"event": 2, "volume": "b", "time": 4, "energy": 3},
    ]
    assert response.hits(events, "a", threshold=2).energy.tolist() == [40]
    assert response.hits(events).volume.tolist() == ["a", "b", "a", "b", "gap"]
    with pytest.warns(UserWarning, match="no step in 'elsewhere'"):
        nothing = response.hits(events, "elsewhere")
    for empty in (nothing, response.hits(events[:0])):
        assert len(empty) == 0
        assert empty.fields == hits.fields


def test_integration_time():
    # the window counts from the first deposit, whatever the order of the tracks
    times = [5.0, 0.0, 0.6, 1.2, 1.9, 2.3]
    events = steps([[[(1, "a", t) for t in times]], [[(8, "a", 0.5)]]])
    hits = response.hits(events, "a", integration_time=1.0)
    assert hits.event.tolist() == [0, 0, 0, 0, 1]
    assert hits.energy.tolist() == [2, 2, 1, 1, 8]
    assert hits.time.tolist() == pytest.approx([0.3, 1.55, 2.3, 5, 0.5])


def test_weights_of_hits():
    events = [
        [[(10, "a", 1.0, 0.5), (30, "a", 2.0, 0.5)]],
        [[(5, "a", 1.0, 3.0)]],
        [[(5, "b", 1.0, 1.0), (5, "b", 1.0, 0.25)]],
    ]
    hits = response.hits(steps(events, weight=True), "a")
    assert hits.energy.tolist() == [40, 5]
    assert hits.weight.tolist() == [0.5, 3]
    with pytest.raises(ValueError, match="event 2 .* weight windows"):
        response.hits(steps(events, weight=True))


def test_hits_need_fields_and_exact_times():
    with pytest.raises(ValueError, match="step_time"):
        response.hits(steps([[[(1, "a", 1.0)]]], time=False))
    # a decay after 100 years: float64 has steps of half a microsecond there
    late = steps([[[(1, "a", 3.2e15), (2, "a", 3.2e15 + 1)]]])
    with pytest.raises(ValueError, match="too coarse"):
        response.hits(late, "a", integration_time=0.1)
    with pytest.warns(UserWarning, match="from_first_deposit"):
        assert response.hits(late, "a").energy.tolist() == [3]
    hits = response.hits(late, "a", from_first_deposit=True, integration_time=2)
    assert hits.energy.tolist() == [3]
    assert hits.time.tolist() == pytest.approx([2 / 3], abs=0.5)


# ---- dead time and pile-up


@pytest.mark.parametrize("load", [0.1, 1.0, 3.0])
def test_dead_time_rates(load):
    n, tau = 200_000, 2.0
    times = poisson(load / tau * 1e6, n, seed=5)
    shuffled = np.random.default_rng(1).permutation(n)
    for paralyzable, expected in ((False, 1 / (1 + load)), (True, math.exp(-load))):
        recorded = response.dead_time(times, tau, paralyzable)
        assert recorded.mean() == pytest.approx(expected, abs=5 * 0.5 / math.sqrt(n))
        assert np.diff(times[recorded]).min() >= tau
        in_any_order = response.dead_time(times[shuffled], tau, paralyzable)
        assert np.array_equal(in_any_order, recorded[shuffled])


def test_dead_time_by_hand():
    times = [0.0, 0.7, 1.4, 2.1, 5.0]
    assert response.dead_time(times, 1, False).tolist() == [1, 0, 1, 0, 1]
    assert response.dead_time(times, 1, True).tolist() == [1, 0, 0, 0, 1]
    names = ["a", "b", "a", "b", "a"]
    assert response.dead_time(times, 1, True, names).tolist() == [1, 1, 1, 1, 1]


def test_pile_up_rates():
    n, load, tau = 200_000, 0.5, 1.0
    times = poisson(load * 1e6, n, seed=6)
    first, energies = response.pile_up(times, np.full(n, 100.0), tau)
    assert len(first) / n == pytest.approx(1 / (1 + load), abs=5 * 0.5 / math.sqrt(n))
    assert energies.sum() == pytest.approx(100 * n)
    # the number of pulses that are added is a Poisson number
    m = len(first)
    for k in range(3):
        p = math.exp(-load) * load**k / math.factorial(k)
        found = np.mean(np.isclose(energies, 100 * (k + 1)))
        assert found == pytest.approx(p, abs=5 * math.sqrt(p * (1 - p) / m))


def test_pile_up_by_hand():
    times = [3.0, 0.0, 0.5, 0.6, 1.2]
    first, energies = response.pile_up(times, [1, 2, 4, 8, 16], 1.0)
    assert first.tolist() == [1, 4, 0]
    assert energies.tolist() == [14, 16, 1]
    names = ak.Array(["a", "a", "b", "a", "b"])
    first, energies = response.pile_up(times, [1, 2, 4, 8, 16], 1.0, names)
    assert first.tolist() == [1, 2, 0]
    assert energies.tolist() == [10, 20, 1]


# ---- coincidences


def test_random_coincidences():
    """Independent detectors have 2 tau R1 R2 accidental pairs per second."""
    r1, r2, tau, n = 2e5, 1e5, 0.05, 200_000
    a, b = poisson(r1, 2 * n, seed=7), poisson(r2, n, seed=8)
    end = min(a[-1], b[-1])
    a, b = a[a < end], b[b < end]
    times = np.concatenate([a, b])
    detectors = np.repeat(["a", "b"], [len(a), len(b)])
    pairs = response.coincidences(times, np.full(len(times), 511.0), detectors, tau)
    expected = 2 * (tau * 1e-6) * r1 * r2 * end * 1e-6  # 4000
    assert len(pairs) == pytest.approx(expected, abs=5 * math.sqrt(expected))
    delay = times[pairs[:, 1]] - times[pairs[:, 0]]
    assert delay.min() >= 0
    assert delay.max() < tau
    assert np.all(detectors[pairs[:, 0]] != detectors[pairs[:, 1]])


def test_coincidence_policies():
    times = np.array([10.0, 0.0, 0.3, 0.6, 5.0, 5.1, 20.0, 20.1])
    detectors = [1, 1, 2, 3, 4, 4, 1, 2]
    energies = [511] * 7 + [100]
    # 0.0, 0.3 and 0.6 us are a triple; 5.0 and 5.1 are in the same detector
    pairs = response.coincidences(times, energies, detectors, 1.0)
    assert pairs.tolist() == [[1, 2], [1, 3], [2, 3], [6, 7]]
    pairs = response.coincidences(times, energies, detectors, 1.0, multiples="discard")
    assert pairs.tolist() == [[6, 7]]
    pairs = response.coincidences(times, energies, detectors, 0.5, (435, 585))
    assert pairs.tolist() == [[1, 2], [2, 3]]
    with pytest.raises(ValueError, match="multiples"):
        response.coincidences(times, energies, detectors, 1.0, multiples="first")
    with pytest.raises(ValueError, match="one detector for each"):
        response.coincidences(times, energies, [1, 2], 1.0)


def test_times_too_late_for_the_window():
    # 10 days are fine for 20 ns, but not for 5 ns
    times = np.array([8.64e11, 8.64e11 + 0.004])
    assert len(response.coincidences(times, [1, 1], [1, 2], 0.02)) == 1
    with pytest.raises(ValueError, match="Split long measurements"):
        response.coincidences(times, [1, 1], [1, 2], 0.005)
    with pytest.raises(ValueError, match="too coarse"):
        response.dead_time(times, 0.005, True)


def test_nothing_in_nothing_out():
    assert response.broaden([], response.fwhm_at(662, 0.07)).tolist() == []
    assert response.dead_time([], 1, False).tolist() == []
    assert [x.tolist() for x in response.pile_up([], [], 1)] == [[], []]
    assert response.coincidences([], [], [], 1).shape == (0, 2)
    assert response.coincidences([], [], [], 1, multiples="discard").shape == (0, 2)
    assert len(response.event_times(0, 1)) == 0


# ---- with Geant4

NAI = """<gdml><define/><materials/><solids>
<box name="W" x="600" y="600" z="600"/>
<tube name="d" rmax="38.1" z="76.2" deltaphi="360" aunit="deg"/></solids><structure>
<volume name="dv"><materialref ref="G4_SODIUM_IODIDE"/><solidref ref="d"/></volume>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/>
<physvol name="left"><volumeref ref="dv"/><position z="-138.1"/></physvol>
<physvol name="right"><volumeref ref="dv"/><position z="138.1"/></physvol>
</volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""


@pytest.fixture(scope="module")
def app():
    g4 = pytest.importorskip("geant4_python_application")
    if not hasattr(g4, "Application"):
        pytest.skip("built without Geant4")
    with g4.Application(gdml=NAI, seed=11) as application:
        application.set_event_fields({"id", "step_energy", "step_time", "step_volume"})
        application.generator.particle("gamma").energy(661.657, "keV")
        application.generator.position(0, 0, 0).direction(0, 0, 1)
        yield application


def gammas(energy, z, weight=None):
    """Records of gammas from the centre along the axis."""
    z = np.asarray(z, dtype=float)
    fields = {
        "particle": ["gamma"] * len(z),
        "energy": np.full(len(z), energy),
        "position": ak.zip({"x": 0 * z, "y": 0 * z, "z": 0 * z}),
        "direction": ak.zip({"x": 0 * z, "y": 0 * z, "z": z}),
    }
    if weight is not None:
        fields["weight"] = weight
    return ak.Array(fields)


def test_cesium_on_sodium_iodide(app):
    """The photopeak in the spectrum has the position and width that were asked for."""
    events = app.run(gammas(661.657, np.ones(20_000)))
    hits = response.hits(events, "right")
    assert ak.sum(hits.energy) == pytest.approx(
        ak.sum(events.energy_in_volume("right")), rel=1e-9
    )
    measured = response.broaden(hits.energy, response.fwhm_at(662, 0.07), seed=1)
    counts, edges = np.histogram(measured, bins=np.arange(0, 800, 5))
    energy = (edges[1:] + edges[:-1]) / 2
    # a Gaussian is a parabola in the logarithm; the low side has Compton scattering
    peak = (energy > 645) & (energy < 705)
    a, b, _ = np.polyfit(
        energy[peak] - 662, np.log(counts[peak]), 2, w=np.sqrt(counts[peak])
    )
    assert 662 - b / (2 * a) == pytest.approx(661.657, abs=1.5)
    assert math.sqrt(-1 / (2 * a)) * FWHM == pytest.approx(0.07 * 662, rel=0.05)


def test_from_hits_to_recorded_pulses(app):
    """The example of the module, with the arrays as they come."""
    events = app.run(2000)
    hits = response.hits(events, "right", threshold=10)
    energies = response.broaden(hits.energy, response.fwhm_at(662, 0.07), seed=1)
    start = response.event_times(len(events), activity=37_000, seed=1)
    times = start[hits.event] + hits.time
    recorded = energies[response.dead_time(times, tau=5, paralyzable=True)]
    load = len(hits) / response.measuring_time(len(events), 37_000) * 5e-6
    assert len(recorded) / len(hits) == pytest.approx(math.exp(-load), abs=0.05)
    first, summed = response.pile_up(times, energies, 1, hits.volume)
    assert len(times[first]) == len(summed) <= len(hits)
    rate, _ = response.count_rate(hits.event[hits.energy > 600], len(events), 37_000)
    assert rate == pytest.approx(37_000 * ak.sum(hits.energy > 600) / 2000)


def test_back_to_back_gammas(app):
    n, activity, tau = 20_000, 1e6, 0.1  # Bq, us
    pairs = ak.unflatten(gammas(511.0, np.tile([1, -1], n)), 2)
    events = app.run(ak.Array({"primaries": pairs}))
    hits = response.hits(events, ["left", "right"])
    event, volume = ak.to_numpy(hits.event), ak.to_numpy(hits.volume)
    # flight time to the front of the crystal, 10 cm, and at most to its far edge
    time = ak.to_numpy(hits.time) * 1000
    assert time.min() > 100 / 299.792
    assert np.median(time) < 0.6

    seen = [np.isin(np.arange(n), event[volume == v]) for v in ("left", "right")]
    both = np.count_nonzero(seen[0] & seen[1])
    # the gammas are independent of each other
    p = seen[0].mean() * seen[1].mean()
    assert both / n == pytest.approx(p, abs=5 * math.sqrt(p * (1 - p) / n))

    accidental = []
    for seed in range(10):
        start = response.event_times(n, activity, seed)
        found = response.coincidences(
            start[event] + ak.to_numpy(hits.time), hits.energy, hits.volume, tau
        )
        true = event[found[:, 0]] == event[found[:, 1]]
        assert np.count_nonzero(true) == both
        accidental.append(np.count_nonzero(~true) / (start[-1] * 1e-6))
    rates = [s.mean() * activity for s in seen]
    assert np.mean(accidental) == pytest.approx(
        2 * tau * 1e-6 * rates[0] * rates[1],
        abs=5 * np.std(accidental, ddof=1) / math.sqrt(10),
    )


def test_weighted_primaries(app):
    """Biased towards the left detector, with weights that make up for it."""
    n = 4000
    z = np.where(np.arange(n) % 4 == 0, 1.0, -1.0)
    weight = np.where(z > 0, 2.0, 2 / 3)  # average 1: the source is symmetric
    events = app.run(gammas(662.0, z, weight))
    hits = response.hits(events, ["left", "right"])
    assert np.array_equal(ak.to_numpy(hits.weight), weight[ak.to_numpy(hits.event)])
    assert ak.max(hits.energy) < 662.001
    (left, e1), (right, e2) = (
        response.count_rate(
            hits.event[hits.volume == v],
            n,
            1000,
            weights=hits.weight[hits.volume == v],
        )
        for v in ("left", "right")
    )
    assert left == pytest.approx(right, abs=5 * math.hypot(e1, e2))
    assert 350 < left < 500  # half of 1000 Bq, of which most interact


def test_ions_with_long_lives(app):
    """Na-22 lives for years, unless told otherwise."""
    ions = ak.Array([{"particle": "Na22", "energy": 0.0}] * 300)
    app.set_decay_time_limit(1)  # the default, but without a warning
    hits = response.hits(app.run(ions), threshold=1)
    # Geant4 11.2 and later ignore decays after more than a year
    assert len(hits) == 0 or ak.min(hits.time) > 1e9
    app.command("/particle/select Na22").command("/particle/property/lifetime 1 ns")
    hits = response.hits(app.run(ions), threshold=1)
    assert len(hits) > 10
    assert ak.max(hits.time) < 1
