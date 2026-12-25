"""Activation, cooling and decay chains against analytic and precise solutions."""

from __future__ import annotations

import decimal
import math
from decimal import Decimal

import numpy as np
import pytest

ak = pytest.importorskip("awkward")

from geant4_python_application.activation import (  # noqa: E402
    chain_activities,
    inventory,
    production_rates,
    source,
)
from geant4_python_application.tallies import TallyResult  # noqa: E402

LN2 = math.log(2)
HOUR, DAY, YEAR = 3600.0, 86400.0, 365.25 * 86400
STABLE = (math.inf, {})

# Ground states in G4RadioactiveDecay6.1.2: half-lives in s and branches
RADIUM = {
    "Ra226": (50492160000.0, {"Rn222": 1.0}),
    "Rn222": (330238.1, {"Po218": 1.0}),
    "Po218": (185.82, {"Pb214": 0.9998, "At218": 0.0002}),
    "At218": (1.28, {"Bi214": 0.999, "Rn218": 0.0009995}),
    "Rn218": (0.03375, {"Po214": 1.0}),
    "Pb214": (1623.6, {"Bi214": 1.0}),
    "Bi214": (1182.6, {"Po214": 0.99979, "Tl210": 0.00021}),
    "Po214": (0.00016346, {"Pb210": 1.0}),
    "Tl210": (78.0, {"Pb210": 1.0}),
    "Pb210": (700578700.0, {"Bi210": 1.0, "Hg206": 1.9e-08}),
    "Hg206": (499.2, {"Tl206": 1.0}),
    "Bi210": (433036.8, {"Po210": 1.0, "Tl206": 1.32e-06}),
    "Tl206": (252.12, {"Pb206": 1.0}),
    "Po210": (11955690.0, {"Pb206": 1.0}),
    "Pb206": STABLE,
}
URANIUM = {
    "U238": (1.409994e17, {"Th234": 1.0}),
    "Th234": (2082240.0, {"Pa234": 1.0}),
    "Pa234": (24120.0, {"U234": 1.0}),
    "U234": (7747391000000.0, {"Th230": 1.0}),
    "Th230": (2379443000000.0, {"Ra226": 1.0}),
    **RADIUM,
}
MOLYBDENUM = {
    "Mo99": (65.924 * HOUR, {"Tc99m": 0.8762, "Tc99": 0.1238}),
    "Tc99m": (6.0072 * HOUR, {"Tc99": 1.0}),
    "Tc99": (2.111e5 * YEAR, {"Ru99": 1.0}),
    "Ru99": STABLE,
}


def bateman(data, parent, target, time, *, produced):
    """Atoms per atom at the start, or per atom made in a second, with 120 digits."""
    ln2 = Decimal(2).ln()

    def decay(name):
        half_life = data[name][0]
        return Decimal(0) if math.isinf(half_life) else ln2 / Decimal(half_life)

    def paths(name):
        if name == target:
            yield [name], Decimal(1)
        for daughter, p in data[name][1].items():
            for path, factor in paths(daughter):
                yield [name, *path], factor * Decimal(p) * decay(name)

    def term(x):
        e = (-x * time).exp()
        return e if not produced else (1 - e) / x if x else time

    total = Decimal(0)
    for path, factor in paths(parent):
        x = [decay(name) for name in path]
        for i, a in enumerate(x):
            product = Decimal(1)
            for j, b in enumerate(x):
                if i != j:
                    product *= b - a
            total += factor * term(a) / product
    return total


# ---- analytic solutions


def test_saturation_and_decay():
    data = {"Mn56": (9284.04, {"Fe56": 1.0}), "Fe56": STABLE}
    x = LN2 / 9284.04
    result = inventory(
        {"Mn56": 1e6}, data, [(3 * HOUR, 1.0)], times=[0, HOUR, 3 * HOUR, 5 * HOUR]
    )
    expected = [
        0,
        1 - math.exp(-x * HOUR),
        1 - math.exp(-x * 3 * HOUR),
        (1 - math.exp(-x * 3 * HOUR)) * math.exp(-x * 2 * HOUR),
    ]
    np.testing.assert_allclose(result.activity["Mn56"], 1e6 * np.array(expected))
    np.testing.assert_allclose(result.atoms["Mn56"], 1e6 * np.array(expected) / x)
    np.testing.assert_allclose(result.total_activity, result.activity["Mn56"])
    np.testing.assert_allclose(result.cooling_times, [-3 * HOUR, -2 * HOUR, 0, 7200])
    # nothing gets lost
    every = sum(result.atoms.values())
    np.testing.assert_allclose(every, 1e6 * np.array([0, HOUR, 3 * HOUR, 3 * HOUR]))
    assert result.activity_error is None


def test_two_and_three_members():
    data = {"a": (10.0, {"b": 1.0}), "b": (3.0, {"c": 0.4}), "c": (50.0, {})}
    a, b, c = (LN2 / t for t in (10.0, 3.0, 50.0))
    t = np.array([0.1, 1.0, 20.0, 300.0])
    result = inventory({}, data, [], times=t, initial_atoms={"a": 1000.0})
    ea, eb, ec = np.exp(-a * t), np.exp(-b * t), np.exp(-c * t)
    np.testing.assert_allclose(result.atoms["a"], 1000 * ea)
    np.testing.assert_allclose(result.atoms["b"], 1000 * a / (b - a) * (ea - eb))
    third = ea / (b - a) / (c - a) + eb / (a - b) / (c - b) + ec / (a - c) / (b - c)
    np.testing.assert_allclose(result.atoms["c"], 1000 * 0.4 * a * b * third)


@pytest.mark.parametrize("difference", [0.0, 1e-14, 1e-9])
def test_equal_half_lives(difference):
    data = {
        "a": (7.0, {"b": 1.0}),
        "b": (7.0 * (1 + difference), {"c": 1.0}),
        "c": (7.0 * (1 - difference), {}),
    }
    t = np.array([1e-6, 1.0, 100.0, 2000.0])
    x = LN2 / 7 * t
    result = inventory({}, data, [], times=t, initial_atoms={"a": 1.0})
    # the result itself changes by about difference * x
    tolerance = 1e-12 + 1000 * difference
    np.testing.assert_allclose(result.atoms["b"], x * np.exp(-x), rtol=tolerance)
    np.testing.assert_allclose(result.atoms["c"], x**2 / 2 * np.exp(-x), rtol=tolerance)


def test_stiff_uranium_chain_against_high_precision():
    # half-lives from 0.16 ms to 4.5e9 years, 1 us to 3e10 years after the start
    times = [1e-6, 1.0, 1e5, 1e9, 1e13, 1e18]
    pure = inventory({}, URANIUM, [], times=times, initial_atoms={"U238": 1.0})
    made = inventory({"U238": 1.0}, URANIUM, [(1e18, 1.0)], times=times)
    with decimal.localcontext() as context:
        context.prec = 250
        for result, produced in ((pure, False), (made, True)):
            assert set(result.atoms) == set(URANIUM)
            for name, atoms in result.atoms.items():
                expected = [
                    float(bateman(URANIUM, "U238", name, Decimal(t), produced=produced))
                    for t in times
                ]
                np.testing.assert_allclose(atoms, expected, rtol=1e-13, err_msg=name)


def test_schedule_is_a_sum_of_pulses():
    data = {"a": (5 * HOUR, {"b": 1.0}), "b": (2 * HOUR, {})}
    schedule = [(HOUR, 1.0), (DAY, 0.0), (2 * HOUR, 0.25), (600.0, 3.0)]
    ends = np.cumsum([duration for duration, _ in schedule])
    result = inventory({"a": 100.0}, data, schedule)
    np.testing.assert_allclose(result.times, ends)
    a, b = LN2 / (5 * HOUR), LN2 / (2 * HOUR)

    def pulse(start, stop, now):
        """Atoms of b, integrated over the production of a."""
        old, young = now - min(start, now), now - min(stop, now)
        first = (math.exp(-a * young) - math.exp(-a * old)) / a
        second = (math.exp(-b * young) - math.exp(-b * old)) / b
        return a / (b - a) * (first - second)

    expected = [
        sum(
            100 * factor * pulse(end - duration, end, now)
            for (duration, factor), end in zip(schedule, ends)
        )
        for now in ends
    ]
    np.testing.assert_allclose(result.atoms["b"], expected, rtol=1e-10)
    # times inside of the periods, in any order, with the same periods
    split = inventory({"a": 100.0}, data, schedule, times=ends[::-1])
    np.testing.assert_allclose(split.atoms["b"], expected[::-1], rtol=1e-10)


def test_short_cooling_after_a_long_irradiation():
    data = {"Po212": (2.943e-7, {}), "Co60": (166344163.7, {})}
    rates = {"Po212": 5.0, "Co60": 5.0}
    t = np.array([0.0, 2.943e-7, 5.886e-7])
    result = inventory(rates, data, [(10 * YEAR, 1.0)], cooling_times=t)
    np.testing.assert_allclose(result.activity["Po212"], [5.0, 2.5, 1.25])
    saturation = 5 * -math.expm1(-LN2 * 10 * YEAR / 166344163.7)
    np.testing.assert_allclose(result.activity["Co60"], saturation)
    np.testing.assert_array_equal(result.cooling_times, t)


def test_groups_of_chains_that_meet():
    # a and b both end in c, and each of the three is also made by the beam
    data = {"a": (3.0, {"c": 1.0}), "b": (5.0, {"c": 0.5}), "c": (7.0, {}), "d": STABLE}
    rates = {"c": 1.0, "a": 2.0, "b": 4.0, "d": 8.0}
    schedule = [(20.0, 1.0), (4.0, 0.0)]
    errors = dict.fromkeys(rates, 0.1)
    every = inventory(
        rates, data, schedule, initial_atoms={"c": 9.0}, relative_errors=errors
    )
    parts = [inventory({k: v}, data, schedule) for k, v in rates.items()]
    parts.append(inventory({}, data, schedule, initial_atoms={"c": 9.0}))
    c = np.array([part.atoms["c"] for part in parts if "c" in part.atoms])
    np.testing.assert_allclose(every.atoms["c"], c.sum(axis=0))
    np.testing.assert_allclose(
        every.atoms_error["c"], 0.1 * np.sqrt((c[:-1] ** 2).sum(axis=0))
    )
    total = np.array([part.total_activity for part in parts])
    np.testing.assert_allclose(every.total_activity, total.sum(axis=0))
    np.testing.assert_allclose(
        every.total_activity_error, 0.1 * np.sqrt((total[:-1] ** 2).sum(axis=0))
    )


def test_empty_input():
    result = inventory({}, {}, [(1.0, 1.0)], relative_errors={})
    assert result.atoms == {}
    np.testing.assert_array_equal(result.total_activity, [0.0])
    stable = inventory({"Fe56": 2.0}, {"Fe56": STABLE}, [(5.0, 1.0), (0.0, 1.0)])
    np.testing.assert_array_equal(stable.atoms["Fe56"], [10.0, 10.0])
    np.testing.assert_array_equal(stable.activity["Fe56"], [0.0, 0.0])
    assert "Fe56" not in stable.table()
    assert len(inventory({"Fe56": 1}, {"Fe56": STABLE}, [], times=[]).times) == 0


# ---- errors


def test_errors_are_linear_and_correlated_within_a_chain():
    data = {"a": (10.0, {"b": 1.0}), "b": (30.0, {}), "c": (20.0, {})}
    rates = {"a": 4.0, "b": 2.0, "c": 1.0}
    errors = {"a": 0.1, "b": 0.2, "c": 0.3}
    schedule = [(25.0, 1.0), (3.0, 0.0)]
    result = inventory(rates, data, schedule, relative_errors=errors)

    # shift each rate by its error; the sum of squares of the changes is the variance
    changes = [
        inventory({**rates, name: rates[name] * (1 + errors[name])}, data, schedule)
        for name in rates
    ]
    for name in rates:
        expected = np.sqrt(
            sum((x.activity[name] - result.activity[name]) ** 2 for x in changes)
        )
        np.testing.assert_allclose(result.activity_error[name], expected)
    total = result.total_activity
    total = np.sqrt(sum((x.total_activity - total) ** 2 for x in changes))
    np.testing.assert_allclose(result.total_activity_error, total)
    # activities of a and b that come from a rise and fall together
    alone = inventory({"a": 4.0}, data, schedule, relative_errors={"a": 0.1})
    np.testing.assert_allclose(alone.total_activity_error, 0.1 * alone.total_activity)


def test_production_rates_from_counts():
    rates, errors = production_rates({"Co60": 25, "Mn56": 100, "Na24": 0}, 1e10, 1000)
    assert rates == pytest.approx({"Co60": 2.5e8, "Mn56": 1e9})
    assert errors == pytest.approx({"Co60": 0.2, "Mn56": 0.1})
    with pytest.raises(ValueError, match="primaries"):
        production_rates({"Co60": 25}, 1e10)
    with pytest.raises(ValueError, match="whole number"):
        production_rates({"Co60": 2.5}, 1e10, 100)


def test_production_rates_from_a_tally():
    # 40 events made one nucleus and 5 events made two
    tally = TallyResult({"Co60": 50.0}, {"Co60": 60.0}, 1000)
    rates, errors = production_rates(tally, 1e6)
    assert rates == pytest.approx({"Co60": 5e4})
    # 1 / sqrt(50) would be too small
    assert errors["Co60"] == pytest.approx(math.sqrt(60 / 50**2), rel=0.03)
    with pytest.raises(ValueError, match="leave out primaries"):
        production_rates(tally, 1e6, 1000)
    with pytest.raises(ValueError, match="tally of nuclides"):
        production_rates(TallyResult(np.ones(1), np.ones(1), 10), 1e6)


# ---- chains


def test_radium_of_an_age():
    a, b = LN2 / RADIUM["Ra226"][0], LN2 / RADIUM["Pb210"][0]
    t = 30 * YEAR
    result = chain_activities("Ra226", RADIUM, t, activity=1000)
    assert "Pb206" not in result
    assert result["Ra226"] == 1000
    # radon and its short-lived daughters have the activity of the radium, 1 : 1
    for name in ("Rn222", "Po218", "Pb214", "Bi214", "Po214"):
        assert result[name] == pytest.approx(1000, rel=3e-4)
    # Pb-210 grows as if radium decayed to it at once, apart from the days of the radon
    lead = 1000 * b / (b - a) * (1 - math.exp(-(b - a) * t))
    assert result["Pb210"] == pytest.approx(lead, rel=1e-3)

    old = chain_activities("Ra226", RADIUM, t, initial_activity=1000)
    assert old["Pb210"] == pytest.approx(result["Pb210"] * math.exp(-a * t), rel=1e-12)
    atoms = chain_activities("Ra226", RADIUM, t, initial_atoms=1000 / a)
    assert atoms == pytest.approx(old, rel=1e-12)


def test_equilibrium():
    ratios = chain_activities("Ra226", RADIUM, activity=1.0)
    aged = chain_activities("Ra226", RADIUM, 60 * RADIUM["Pb210"][0], activity=1.0)
    assert ratios == pytest.approx(aged, rel=1e-12)
    # secular equilibrium, up to the ratio of the half-lives (22.2 to 1600 years)
    assert ratios["Rn222"] == pytest.approx(1, abs=1e-5)
    assert ratios["Pb210"] == pytest.approx(1 / (1 - 22.2 / 1600), rel=1e-4)
    with pytest.raises(ValueError, match="never in equilibrium with Tc99"):
        chain_activities("Mo99", MOLYBDENUM, activity=1.0)


def test_technetium_generator():
    a, b = LN2 / (65.924 * HOUR), LN2 / (6.0072 * HOUR)
    # the largest activity of Tc-99m comes at ln(b / a) / (b - a), about 23 h
    peak = math.log(b / a) / (b - a)
    assert peak / HOUR == pytest.approx(22.8, abs=0.1)
    times = peak + np.array([-HOUR, 0, HOUR])
    result = inventory({}, MOLYBDENUM, [], times=times, initial_atoms={"Mo99": 1 / a})
    technetium = result.activity["Tc99m"]
    assert technetium[1] > max(technetium[0], technetium[2])
    # there it equals the activity of its parent times the branching
    assert technetium[1] == pytest.approx(0.8762 * result.activity["Mo99"][1])
    # transient equilibrium
    late = chain_activities("Mo99", MOLYBDENUM, 10 * DAY, activity=1.0)
    assert late["Tc99m"] == pytest.approx(0.8762 * b / (b - a), rel=1e-9)


# ---- sources


def test_source_samples_activities():
    data = {"a": (100.0, {}), "b": (1e9, {}), "c": (5.0, {})}
    n = 100_000
    primaries, seconds = source({"a": 30.0, "b": 10.0, "c": 0.0}, data, n, seed=1)
    assert seconds == pytest.approx(n / 40)
    assert primaries.fields == ["particle", "energy"]
    assert not np.any(primaries.energy)
    names, counts = np.unique(ak.to_list(primaries.particle), return_counts=True)
    assert names.tolist() == ["a", "b"]
    assert counts[1] == pytest.approx(n / 4, abs=5 * math.sqrt(n * 3 / 16))
    again, _ = source({"a": 30.0, "b": 10.0}, data, n, seed=1)
    assert ak.all(again.particle == primaries.particle)
    assert len(source({"a": 1.0}, data, 0)[0]) == 0


def test_short_lived_daughters_decay_with_their_parent():
    activities = chain_activities("Ra226", RADIUM, 30 * YEAR, activity=1.0)
    n = 50_000
    primaries, seconds = source(activities, RADIUM, n, seed=2)
    names = set(ak.to_list(primaries.particle))
    assert "Bi214" in names
    assert "Po214" not in names
    long_lived = sum(a for k, a in activities.items() if k not in ("Po214", "Rn218"))
    assert seconds == pytest.approx(n / long_lived, rel=1e-6)
    # with a shorter limit it is started on its own
    primaries, _ = source(activities, RADIUM, n, longest_half_life=1e-6, seed=2)
    assert "Po214" in set(ak.to_list(primaries.particle))
    # Po-214 without its parent in the source
    primaries, seconds = source({"Po214": 2.0}, RADIUM, 10, seed=2)
    assert set(ak.to_list(primaries.particle)) == {"Po214"}
    assert seconds == 5


# ---- output and wrong input


def test_table():
    data = {"a": (1.0, {}), "b": (100.0, {})}
    result = inventory(
        {},
        data,
        [],
        cooling_times=[0, 50],
        initial_atoms={"a": 3 / LN2, "b": 100 / LN2},
    )
    lines = result.table(largest=1).splitlines()
    assert lines[0].split() == ["cooling", "[s]", "total", "[Bq]", "largest"]
    assert lines[1].split() == ["0", "4", "a", "75%"]
    assert lines[2].split() == ["50", "0.7071", "b", "100%"]
    during = inventory({"a": 1.0}, data, [(1, 1), (1, 0)], relative_errors={"a": 0.1})
    assert during.table().splitlines()[0].split()[:2] == ["time", "[s]"]
    assert during.table().splitlines()[1].split()[1:3] == ["0.5", "0.05"]


@pytest.mark.parametrize(
    ("data", "message"),
    [
        ({}, "no decay data for 'a'"),
        ({"a": (1.0, {"b": 1.0})}, "no decay data for 'b'"),
        ({"a": (0.0, {})}, "half-life of a must be positive"),
        ({"a": (math.nan, {})}, "half-life of a must be positive"),
        ({"a": (1.0, {"b": 99.0}), "b": STABLE}, "add up to more than 1"),
        ({"a": (math.inf, {"b": 1.0}), "b": STABLE}, "infinite half-life"),
        ({"a": (1.0, {"b": 1.0}), "b": (1.0, {"a": 1.0})}, "into each other"),
    ],
)
def test_wrong_decay_data(data, message):
    with pytest.raises(ValueError, match=message):
        inventory({"a": 1.0}, data, [(1.0, 1.0)])


def test_wrong_arguments():
    data = {"a": (1.0, {"fission": 0.1})}
    schedule = [(1.0, 1.0)]
    with pytest.raises(ValueError, match="production rate of a"):
        inventory({"a": -1.0}, data, schedule)
    with pytest.raises(ValueError, match="duration"):
        inventory({"a": 1.0}, data, [(math.inf, 1.0)])
    with pytest.raises(ValueError, match="either times or cooling_times"):
        inventory({"a": 1.0}, data, schedule, times=[1], cooling_times=[1])
    with pytest.raises(ValueError, match="not negative"):
        inventory({"a": 1.0}, data, schedule, times=[-1])
    with pytest.raises(ValueError, match="same nuclides"):
        inventory({"a": 1.0}, data, schedule, relative_errors={"b": 0.1})
    with pytest.raises(ValueError, match="without periods"):
        inventory({"a": 1.0}, data, [])
    with pytest.raises(ValueError, match="give one of"):
        chain_activities("a", data, 1.0)
    with pytest.raises(ValueError, match="nothing is left"):
        chain_activities("a", data, 1e4, activity=1.0)
    with pytest.raises(ValueError, match="stable"):
        chain_activities("Pb206", RADIUM, 1.0, activity=1.0)
    with pytest.raises(ValueError, match="all activities are zero"):
        source({"a": 0.0}, data, 10)


# ---- with Geant4


def test_alpha_rate_of_a_radium_source_in_geant4():
    package = pytest.importorskip("geant4_python_application")
    if not hasattr(package, "Application"):
        pytest.skip("built without Geant4")
    from geant4_python_application import Application, basic_gdml  # noqa: PLC0415

    n = 5000
    with Application(gdml=basic_gdml, seed=1) as app:
        app.set_event_fields({"id", "track_particle", "track_creator_process"})
        data = app.decay_data("Ra226")
        activities = chain_activities("Ra226", data, 30 * YEAR, activity=1000)
        primaries, seconds = source(activities, data, n, seed=1)
        app.stop_decay_chains()
        app.command("/process/had/rdm/thresholdForVeryLongDecayTime 1.0e+60 year")
        track = app.run(primaries).track
    alphas = ak.sum(
        (track.particle == "alpha") & (track.creator_process == "RadioactiveDecay")
    )
    # Ra-226, Rn-222, Po-218 and Po-214 with 1000 Bq each, and Po-210 behind the Pb-210
    expected = seconds * (4000 + activities["Po210"])
    assert alphas == pytest.approx(expected, abs=5 * math.sqrt(expected))
