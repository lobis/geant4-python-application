"""Activation by a beam, cooling, and sources of decay chains of a given age.

Geant4 counts the nuclides that reactions leave behind. How many there are after days of
irradiation and cooling follows from their half-lives, without another simulation::

    app.tallies.nuclides("activation", "target")
    app.run(1_000_000)
    rates, errors = activation.production_rates(app.tallies["activation"], beam=6.2e12)
    data = app.decay_data(rates)
    schedule = [(8 * 3600, 1.0), (16 * 3600, 0.0)] * 5  # five days of 8 hours
    result = activation.inventory(
        rates, data, schedule, cooling_times=[0, 3600, 86400], relative_errors=errors
    )
    result.activity["Co60"], result.activity_error["Co60"], result.total_activity
    print(result.table())

For a source with its daughters, Geant4 follows the whole chain of every nucleus,
however long it takes. To simulate what decays today, start each nuclide by its own
activity and stop the chains after one decay::

    data = app.decay_data("Ra226")
    age = 30 * 365.25 * 86400
    activities = activation.chain_activities("Ra226", data, age, activity=1e4)
    primaries, seconds = activation.source(activities, data, 100_000, seed=1)
    app.stop_decay_chains()
    events = app.run(primaries)  # what happens in this many seconds

Times and half-lives are in SECONDS here, unlike the microseconds of events, activities
in Bq and production rates in atoms per second. Decay data are dictionaries ``{nuclide:
(half-life, {daughter: probability})}``, with ``math.inf`` and ``{}`` for stable ones,
as ``Application.decay_data`` returns them. All descendants need an entry, except
``"fission"``. Probabilities may add up to less than one: the rest leaves the chain.

Not included: reactions of the nuclides that the beam made (burn-up of the target or of
the products), so the number of transmuted atoms must stay small next to all atoms;
alpha particles and nucleons that decays emit, which are not added to the inventory; and
the decay of short-lived products while they still move. Geant4's high-precision neutron
model does not make isomers in inelastic reactions, so such nuclides are missing in its
counts.

The equations are linear, with constant coefficients. They are solved with the
exponential of the decay matrix, by uniformisation for a short time and then doubling
the time. Only non-negative numbers are added and multiplied on the way, so nothing
cancels, however different or equal the half-lives are.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Mapping, Sequence

import awkward as ak
import numpy as np

from geant4_python_application import _random
from geant4_python_application.tallies import TallyResult
from geant4_python_application.transport import _checks

__all__ = [
    "Inventory",
    "chain_activities",
    "inventory",
    "production_rates",
    "source",
]

_LN2 = math.log(2)
_FISSION = "fission"  # a daughter in Application.decay_data that is no nuclide
_CHUNK = 2_000_000  # matrix elements that are worked on at once


def _chain(nuclides, decay_data) -> tuple[list[str], dict]:
    """The nuclides and all descendants, parents first: decay constant and daughters."""
    checked = {}
    waiting = list(nuclides)
    while waiting:
        name = waiting.pop()
        if name in checked:
            continue
        if name not in decay_data:
            msg = (
                f"no decay data for {name!r}; Application.decay_data returns those of "
                f"nuclides and their descendants. If stable: {{{name!r}: (inf, {{}})}}"
            )
            raise ValueError(msg)
        half_life, daughters = decay_data[name]
        half_life = float(half_life)
        if not half_life > 0:
            msg = f"the half-life of {name} must be positive, or inf if it is stable"
            raise ValueError(msg)
        daughters = {
            k: _checks.not_negative(p, f"probability of {name} to {k}")
            for k, p in daughters.items()
            if k != _FISSION
        }
        if sum(daughters.values()) > 1.001:
            msg = f"the probabilities of the daughters of {name} add up to more than 1"
            raise ValueError(msg)
        if math.isinf(half_life) and any(daughters.values()):
            msg = f"{name} has daughters but an infinite half-life"
            raise ValueError(msg)
        daughters = {k: p for k, p in daughters.items() if p > 0}
        checked[name] = (_LN2 / half_life, daughters)
        waiting += daughters

    parents = dict.fromkeys(checked, 0)
    for _, daughters in checked.values():
        for daughter in daughters:
            parents[daughter] += 1
    order = [name for name in checked if parents[name] == 0]
    for name in order:  # grows on the way
        for daughter in checked[name][1]:
            parents[daughter] -= 1
            if parents[daughter] == 0:
                order.append(daughter)
    if len(order) < len(checked):
        msg = f"nuclides decay into each other: {sorted(set(checked) - set(order))}"
        raise ValueError(msg)
    return order, {name: checked[name] for name in order}


def _groups(order: list[str], chain: Mapping, origins) -> list[tuple[list, list]]:
    """Splits the origins (nuclides that are made or there at the start) into groups.

    Returns the origins of each group, all in the chain of the first of them, with the
    nuclides of that chain. This keeps the matrices small. The groups add up.
    """
    groups = []
    waiting = dict.fromkeys(name for name in order if name in origins)
    while waiting:
        first = next(iter(waiting))  # none of the others has it in its chain
        members = {first: None}
        for name in order:
            if name in members:
                members.update(dict.fromkeys(chain[name][1]))
        groups.append(([name for name in members if name in waiting], list(members)))
        waiting = {name: None for name in waiting if name not in members}
    return groups


def _propagators(decay, matrix, times) -> tuple[np.ndarray, np.ndarray]:
    """exp(A t), and its integral from 0 to t, for each time.

    ``matrix[j, i]`` is the rate from nuclide i to j; A also has ``-decay`` on its
    diagonal.
    """
    n = len(decay)
    largest = decay.max()
    if largest == 0:
        return (
            np.broadcast_to(np.eye(n), (len(times), n, n)),
            np.eye(n) * times[:, None, None],
        )
    doublings = max(0, math.ceil(math.log2(max(largest * times.max(), 1e-300))))
    step = np.ldexp(times, -doublings)
    i = np.arange(n)

    def set_diagonal():
        # Known exactly. Without this, each doubling would double the relative error.
        x = decay * step[:, None]
        exponential[:, i, i] = np.exp(-x)
        integral[:, i, i] = np.where(
            decay > 0, -np.expm1(-x) / np.where(decay > 0, decay, 1), step[:, None]
        )

    # exp(A t) = sum_k U^k Poisson(k; x) with U = 1 + A / largest, x = largest t <= 1,
    # and the integral has the probability of more than k instead. A chain of n nuclides
    # needs n terms to arrive at its end, and 20 more are enough for all digits.
    x = largest * step
    poisson = np.empty((n + 40, len(times)))
    poisson[0] = np.exp(-x)
    for k in range(1, len(poisson)):
        poisson[k] = poisson[k - 1] * x / k
    more = np.cumsum(poisson[:0:-1], axis=0)[::-1]  # more[k] sums poisson[k + 1:]
    jump = (matrix + np.diag(largest - decay)) / largest
    power = np.eye(n)
    exponential = np.zeros((len(times), n, n))
    integral = np.zeros((len(times), n, n))
    # Some BLAS libraries set floating point flags for no reason.
    with np.errstate(all="ignore"):
        for k in range(n + 20):
            exponential += poisson[k][:, None, None] * power
            integral += more[k][:, None, None] / largest * power
            power = jump @ power
        set_diagonal()
        for _ in range(doublings):
            integral = integral + exponential @ integral
            exponential = exponential @ exponential
            step = 2 * step
            set_diagonal()
    return exponential, integral


def _solve(decay, matrix, start, sources, periods, outputs) -> np.ndarray:
    """Atoms at each output, in one column for the start and one for each source.

    ``periods`` are (duration, factor), ``outputs`` (number of periods before, time
    since then, factor since then), and ``sources`` (index of the nuclide, atoms per
    second).
    """
    index = np.array([i for i, _ in sources], dtype=int)
    rate = np.array([r for _, r in sources], dtype=float)

    def advance(atoms, exponential, integral, factor):
        with np.errstate(all="ignore"):
            atoms = exponential @ atoms
        atoms[:, 1:] += factor * integral[:, index] * rate
        return atoms

    atoms = np.zeros((len(decay), 1 + len(sources)))
    atoms[:, 0] = start
    states = [atoms]
    # Schedules repeat the same few durations.
    distinct = sorted({duration for duration, _ in periods})
    if distinct:
        exponential, integral = _propagators(decay, matrix, np.array(distinct))
        where = {duration: k for k, duration in enumerate(distinct)}
        for duration, factor in periods:
            k = where[duration]
            states.append(advance(states[-1], exponential[k], integral[k], factor))

    result = np.empty((len(outputs), *atoms.shape))
    size = max(1, _CHUNK // len(decay) ** 2)
    order = sorted(range(len(outputs)), key=lambda k: outputs[k][1])
    for first in range(0, len(order), size):
        some = order[first : first + size]
        exponential, integral = _propagators(
            decay, matrix, np.array([outputs[k][1] for k in some])
        )
        for k, x, y in zip(some, exponential, integral):
            before, _, factor = outputs[k]
            result[k] = advance(states[before], x, y, factor)
    return result


@dataclass(frozen=True, repr=False)
class Inventory:
    """Atoms and activities at some times; made by :func:`inventory`.

    ``atoms`` and ``activity`` (Bq) are dictionaries ``{nuclide: array}`` with one value
    for each of the ``times`` (s since the start of the schedule), parents before
    daughters. ``cooling_times`` are the same times since the end of the schedule,
    negative before it. The errors are one standard deviation, or ``None`` if the
    production had none.
    """

    times: np.ndarray
    cooling_times: np.ndarray
    atoms: dict[str, np.ndarray]
    activity: dict[str, np.ndarray]
    total_activity: np.ndarray
    atoms_error: dict[str, np.ndarray] | None = None
    activity_error: dict[str, np.ndarray] | None = None
    total_activity_error: np.ndarray | None = None

    def __repr__(self) -> str:
        return f"<Inventory of {len(self.atoms)} nuclides at {len(self.times)} times>"

    def table(self, largest: int = 5) -> str:
        """Text: total activity at each time and the nuclides that make most of it.

        Times count from the end of the schedule, unless some are before it.
        """
        largest = _checks.count(largest, "the number of nuclides", 0)
        cooling = np.all(self.cooling_times >= 0)
        times = self.cooling_times if cooling else self.times
        errors = self.total_activity_error
        lines = [
            f"{'cooling [s]' if cooling else 'time [s]':>12}  {'total [Bq]':>11}"
            + ("" if errors is None else f"  {'error [Bq]':>11}")
            + "  largest"
        ]
        for i, (time, total) in enumerate(zip(times, self.total_activity)):
            line = f"{time:12.6g}  {total:11.4g}"
            if errors is not None:
                line += f"  {errors[i]:11.2g}"
            top = sorted(self.activity, key=lambda name: -self.activity[name][i])
            shares = [
                f"{name} {100 * self.activity[name][i] / total:.3g}%"
                for name in top[:largest]
                if self.activity[name][i] > 0
            ]
            lines.append((line + "  " + ", ".join(shares)).rstrip())
        return "\n".join(lines)


def inventory(
    production_rates: Mapping[str, float],
    decay_data: Mapping,
    schedule: Sequence[tuple[float, float]],
    *,
    times: Sequence[float] | None = None,
    cooling_times: Sequence[float] | None = None,
    initial_atoms: Mapping[str, float] | None = None,
    relative_errors: Mapping[str, float] | None = None,
) -> Inventory:
    """Atoms and activity of all nuclides and their descendants during and after a beam.

    ``production_rates`` are atoms per second at full beam, for example from
    :func:`production_rates`, and ``decay_data`` as described at the top of this module.
    ``schedule`` lists periods ``(duration in s, factor)``, one after the other. The
    factor multiplies the production: 1 is full beam, 0 no beam. After the last period
    the beam is off. ``initial_atoms`` are there at the start.

    The results are for ``times`` (s since the start of the schedule), or for
    ``cooling_times`` (s since its end), or at the end of each period if neither is
    given. Prefer ``cooling_times`` for short times after a long irradiation, which get
    lost in the digits of the total time otherwise.

    ``relative_errors`` of the production rates (one standard deviation, 0.1 for 10%)
    are taken as independent of each other. Those of half-lives, of the beam and of the
    initial atoms are not included.
    """
    rates = {
        name: _checks.not_negative(rate, f"production rate of {name}")
        for name, rate in production_rates.items()
    }
    initial = {
        name: _checks.not_negative(atoms, f"initial number of atoms of {name}")
        for name, atoms in (initial_atoms or {}).items()
    }
    if relative_errors is not None:
        if set(relative_errors) != set(rates):
            msg = (
                "relative_errors and production_rates must have the same nuclides; "
                f"check {sorted(set(relative_errors) ^ set(rates))}"
            )
            raise ValueError(msg)
        relative_errors = {
            name: _checks.not_negative(error, f"relative error of {name}")
            for name, error in relative_errors.items()
        }
    periods = [
        (
            _checks.not_negative(duration, "duration of a period"),
            _checks.not_negative(factor, "beam factor of a period"),
        )
        for duration, factor in schedule
    ]
    outputs, times, cooling_times = _outputs(periods, times, cooling_times)

    order, chain = _chain([*rates, *initial], decay_data)
    atoms = {name: np.zeros(len(outputs)) for name in order}
    variance = {name: np.zeros(len(outputs)) for name in order}
    produced = list(rates)
    # activity of all nuclides together, by the nuclide that was produced
    origins = np.zeros((len(outputs), len(produced)))
    total = np.zeros(len(outputs))
    for origin, members in _groups(order, chain, {*rates, *initial}):
        index = {name: i for i, name in enumerate(members)}
        decay = np.array([chain[name][0] for name in members])
        matrix = np.zeros((len(members), len(members)))
        for name in members:
            for daughter, probability in chain[name][1].items():
                matrix[index[daughter], index[name]] = probability * chain[name][0]
        made = [name for name in origin if name in rates]
        start = np.zeros(len(members))
        for name in origin:
            start[index[name]] = initial.get(name, 0.0)
        solution = _solve(
            decay,
            matrix,
            start,
            [(index[name], rates[name]) for name in made],
            periods,
            outputs,
        )
        total += np.einsum("tij,i->t", solution, decay)
        for name, i in index.items():
            atoms[name] += solution[:, i].sum(axis=1)
        if relative_errors is not None:
            error = np.array([relative_errors[name] for name in made])
            for name, i in index.items():
                variance[name] += ((solution[:, i, 1:] * error) ** 2).sum(axis=1)
            columns = [produced.index(name) for name in made]
            origins[:, columns] = np.einsum("tij,i->tj", solution[:, :, 1:], decay)
            origins[:, columns] *= error

    result = {
        "times": times,
        "cooling_times": cooling_times,
        "atoms": atoms,
        "activity": {name: chain[name][0] * atoms[name] for name in order},
        "total_activity": total,
    }
    if relative_errors is not None:
        errors = {name: np.sqrt(variance[name]) for name in order}
        result["atoms_error"] = errors
        result["activity_error"] = {
            name: chain[name][0] * errors[name] for name in order
        }
        result["total_activity_error"] = np.sqrt((origins**2).sum(axis=1))
    return Inventory(**result)


def _outputs(periods, times, cooling_times):
    """The outputs for ``_solve``, and the times since the start and since the end."""
    ends = np.cumsum([0.0, *(duration for duration, _ in periods)])
    if times is not None and cooling_times is not None:
        msg = "give either times or cooling_times"
        raise ValueError(msg)
    if times is None and cooling_times is None:
        if not periods:
            msg = "without periods in the schedule, give times"
            raise ValueError(msg)
        outputs = [(k, *period) for k, period in enumerate(periods)]
        return outputs, ends[1:], ends[1:] - ends[-1]

    after = times is None
    given = np.asarray(cooling_times if after else times, dtype=float)
    if given.ndim != 1 or not np.all(np.isfinite(given)) or np.any(given < 0):
        msg = "times must be a list of finite numbers that are not negative"
        raise ValueError(msg)
    if after:
        return [(len(periods), t, 0.0) for t in given], ends[-1] + given, given.copy()
    factors = [factor for _, factor in periods] + [0.0]
    before = np.maximum(np.searchsorted(ends, given) - 1, 0)
    outputs = [(k, t - ends[k], factors[k]) for k, t in zip(before, given)]
    return outputs, given.copy(), given - ends[-1]


def production_rates(
    counts: TallyResult | Mapping[str, float],
    beam: float,
    primaries: int | None = None,
) -> tuple[dict[str, float], dict[str, float]]:
    """Atoms per second of each nuclide, and their relative statistical errors.

    ``counts`` is the result of ``app.tallies.nuclides``, or a dictionary with how often
    each nuclide was left behind in a run with this number of ``primaries``. ``beam`` is
    the number of primaries per second: a current of 1 uA of protons is 1e-6 /
    1.602176634e-19 per second. With several primaries in one event, count events in
    both places.

    The errors of plain counts are 1 / sqrt(count), so the counts must not be weighted;
    use a tally for a run with weights. Nuclides that were never seen are left out. They
    have no error that could be calculated: fewer than about 3 / primaries atoms are
    made per primary, at 95% confidence.
    """
    beam = _checks.not_negative(beam, "beam")
    if isinstance(counts, TallyResult):
        if primaries is not None:
            msg = "a tally knows its number of events; leave out primaries"
            raise ValueError(msg)
        mean, error = counts.mean, counts.error
        if not isinstance(mean, dict):
            msg = "this is not the result of a tally of nuclides"
            raise ValueError(msg)
        if counts.events < 2:
            msg = "the tally needs at least two events"
            raise ValueError(msg)
        errors = {name: error[name] / m for name, m in mean.items() if m > 0}
        return {name: beam * mean[name] for name in errors}, errors

    if primaries is None:
        msg = "primaries, the number that was simulated, is needed with a dictionary"
        raise ValueError(msg)
    primaries = _checks.count(primaries, "the number of primaries")
    numbers = {k: _checks.count(n, f"the count of {k}", 0) for k, n in counts.items()}
    return (
        {name: beam * n / primaries for name, n in numbers.items() if n},
        {name: 1 / math.sqrt(n) for name, n in numbers.items() if n},
    )


def chain_activities(
    parent: str,
    decay_data: Mapping,
    age: float | None = None,
    *,
    activity: float | None = None,
    initial_activity: float | None = None,
    initial_atoms: float | None = None,
) -> dict[str, float]:
    """Activities (Bq) of a nuclide and its radioactive descendants in a source.

    The source was pure ``parent`` and nothing got lost, ``age`` seconds ago. Give
    either the ``activity`` of the parent today, or its ``initial_activity`` or
    ``initial_atoms`` when the source was made.

    Without an age, the chain is in equilibrium: all activities fall with the half-life
    of the parent. Only a parent that lives longer than all of its descendants gets
    there, after several half-lives of the longest-lived of them. This needs
    ``activity``.
    """
    given = [x for x in (activity, initial_activity, initial_atoms) if x is not None]
    if len(given) != 1:
        msg = "give one of activity, initial_activity and initial_atoms"
        raise ValueError(msg)
    amount = _checks.not_negative(given[0], "amount of the parent")
    order, chain = _chain([parent], decay_data)
    decay = chain[parent][0]
    if decay == 0:
        msg = f"{parent} is stable"
        raise ValueError(msg)

    if age is None:
        if activity is None:
            msg = "equilibrium has no start; give the activity of the parent today"
            raise ValueError(msg)
        ratios = dict.fromkeys(order, 0.0)
        ratios[parent] = 1.0
        for name in order:
            constant, daughters = chain[name]
            if name != parent and constant > 0:
                if constant <= decay:
                    msg = (
                        f"{parent} is never in equilibrium with {name}, which lives as "
                        "long or longer. Give the age of the source"
                    )
                    raise ValueError(msg)
                ratios[name] *= constant / (constant - decay)
            for daughter, probability in daughters.items():
                ratios[daughter] += probability * ratios[name]
        return {k: amount * ratios[k] for k in order if chain[k][0] > 0}

    age = _checks.not_negative(age, "age")
    result = inventory({}, decay_data, [], times=[age], initial_atoms={parent: 1.0})
    activities = {k: float(result.activity[k][0]) for k in order if chain[k][0] > 0}
    if activity is None:
        atoms = amount if initial_atoms is not None else amount / decay
        return {k: atoms * a for k, a in activities.items()}
    if activities[parent] < 1e-250 * decay:
        msg = f"nothing is left of {parent} after this age; give its initial amount"
        raise ValueError(msg)
    return {k: amount * (a / activities[parent]) for k, a in activities.items()}


def source(
    activities: Mapping[str, float],
    decay_data: Mapping,
    n: int,
    *,
    longest_half_life: float = 1.0,
    seed: int | np.random.Generator | None = None,
) -> tuple[ak.Array, float]:
    """``n`` nuclei at rest for ``Application.run``, sampled by their activities (Bq).

    Also returns the seconds in which a source with these activities makes so many
    events: counts divided by them are counts per second. The activities come from
    :func:`chain_activities`, or from an :class:`Inventory` for one of its times::

        activities = {name: a[0] for name, a in result.activity.items()}

    Call ``app.stop_decay_chains(longest_half_life)`` before the run. Without it Geant4
    also follows the descendants of each nucleus and they count several times. Daughters
    that live at most ``longest_half_life`` (s) still decay in the event of their
    parent, which keeps coincidences such as those of Bi-214 and Po-214. They are only
    started on their own as far as their parents here do not account for their activity.
    So the number must be the same in both places, and should be the
    ``shortest_half_life`` of ``app.decay_data`` too; all three are 1 s by default.

    That also lets nuclei decay that live longer than a year, which Geant4 does not do by
    default. Decays happen at random times according to the half-life, which can be billions of
    years in an event. The position is that of ``app.generator``; add one to each
    primary with ``primaries["position"] = ...``.

    For pile-up, coincidences or dead time, use
    ``response.hits(..., from_first_deposit=True)`` with ``response.event_times``.
    """
    n = _checks.count(n, "the number of primaries", 0)
    longest_half_life = _checks.positive(longest_half_life, "longest half-life")
    activities = {
        name: _checks.not_negative(a, f"activity of {name}")
        for name, a in activities.items()
    }
    activities = {name: a for name, a in activities.items() if a > 0}
    chain = _chain(activities, decay_data)[1]
    alone = dict(activities)
    for name, a in activities.items():
        constant, daughters = chain[name]
        if constant == 0:
            msg = f"{name} is stable and cannot have an activity"
            raise ValueError(msg)
        for daughter, probability in daughters.items():
            in_event = float(decay_data[daughter][0]) <= longest_half_life
            if in_event and daughter in alone:
                alone[daughter] -= probability * a
    # differences below the rounding errors are nothing
    alone = {k: a if a > 1e-9 * activities[k] else 0.0 for k, a in alone.items()}
    total = sum(alone.values())
    if not total > 0:
        msg = "nothing decays: all activities are zero"
        raise ValueError(msg)
    names = list(alone)
    chosen = _random.generator(seed, _random.DECAY_SOURCE).choice(
        len(names), size=n, p=np.array([alone[name] / total for name in names])
    )
    primaries = ak.zip({"particle": ak.Array(names)[chosen], "energy": np.zeros(n)})
    return primaries, n / total
