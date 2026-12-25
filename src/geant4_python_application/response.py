"""What a real detector makes of simulated events.

Geant4 records every energy deposit exactly and starts each event at time zero. The
functions here add, after ``app.run``, what a measurement adds to that::

    events = app.run(1_000_000)
    hits = response.hits(events, "crystal", threshold=10)
    energies = response.broaden(hits.energy, response.fwhm_at(662, 0.07), seed=1)
    counts, edges = np.histogram(energies, bins=np.arange(0, 800, 2))

    start = response.event_times(len(events), activity=37_000, seed=1)
    times = start[hits.event] + hits.time
    recorded = energies[response.dead_time(times, tau=5, paralyzable=True)]

Energies are in keV and times in MICROSECONDS, as in the events, also windows and dead
times (4 ns are ``0.004``); rates and activities are per second.

Absolute times are single 64-bit numbers. They resolve 0.015 ns after a day, 0.12 ns
after 10 days and 2 ns after 4 months. Functions that compare times raise an error
where this is coarser than 1% of the window, so split long measurements into runs.

Dead time, pile-up and coincidences only make sense for events that stand for one decay
each. They have no place for weights: a hit of weight 5 is not five hits at one time.
"""

from __future__ import annotations

import math
import warnings
from typing import Callable, Sequence

import awkward as ak
import numpy as np

from geant4_python_application import _arrays, _random
from geant4_python_application.transport import _checks

_FWHM = 2 * math.sqrt(2 * math.log(2))  # of a Gaussian, in standard deviations
_SECOND = 1e6  # in microseconds


def _array(values, what: str) -> np.ndarray:
    """One-dimensional finite numbers."""
    if isinstance(values, ak.Array):
        values = ak.to_numpy(values, allow_missing=False)
    array = np.asarray(values, dtype=float)
    if array.ndim != 1:
        msg = f"the {what} must be a flat array"
        raise ValueError(msg)
    if not np.all(np.isfinite(array)):
        msg = f"the {what} must be finite"
        raise ValueError(msg)
    return array


def _labels(detectors, n: int) -> np.ndarray:
    """Whole numbers in place of the names of detectors."""
    if detectors is None:
        return np.zeros(n, dtype=int)
    if isinstance(detectors, ak.Array):
        detectors = ak.to_numpy(detectors, allow_missing=False)
    detectors = np.asarray(detectors)
    if detectors.shape != (n,):
        msg = f"expected one detector for each of the {n} times"
        raise ValueError(msg)
    return np.unique(detectors, return_inverse=True)[1].reshape(n)


def _check_resolution(times: np.ndarray, width: float, what: str) -> None:
    if len(times) and np.spacing(np.abs(times).max()) > 0.01 * width:
        msg = (
            f"times up to {np.abs(times).max():.3g} us are only known to "
            f"{np.spacing(np.abs(times).max()):.2g} us, too coarse for the {what} of "
            f"{width:g} us. Split long measurements; for radioactive ions with long "
            "half-lives, see response.hits"
        )
        raise ValueError(msg)


def _openers(times: np.ndarray, width: float, labels: np.ndarray) -> np.ndarray:
    """Which times open a window, of those sorted by label and then time.

    A time opens one unless it is less than ``width`` after the last opener.
    """
    n = len(times)
    opens = np.ones(n, dtype=bool)
    opens[1:] = (np.diff(times) >= width) | (np.diff(labels) != 0)
    # Only chains of close times that last longer than a window need one more look.
    chain = np.cumsum(opens) - 1
    late = times - times[opens][chain] >= width
    long = np.zeros(chain[-1] + 1 if n else 0, dtype=bool)
    long[chain[late]] = True
    start = 0.0
    for i in np.flatnonzero(long[chain]).tolist():
        if opens[i]:
            start = times[i]
        elif times[i] - start >= width:
            opens[i] = True
            start = times[i]
    return opens


def geb(a: float, b: float, c: float = 0.0) -> Callable[[np.ndarray], np.ndarray]:
    """Energy resolution FWHM = a + b sqrt(E + c E^2), for :func:`broaden`.

    The coefficients are those of the GEB option of MCNP, with E in MeV: ``a`` in MeV,
    ``b`` in MeV^(1/2) and ``c`` in 1/MeV. The function returned works in keV.
    """
    a, b, c = (_checks.number(x, "coefficient") for x in (a, b, c))

    def fwhm(energies: np.ndarray) -> np.ndarray:
        e = np.asarray(energies, dtype=float) / 1000
        with np.errstate(invalid="ignore"):  # broaden reports what is not a number
            return 1000 * (a + b * np.sqrt(e + c * e**2))

    return fwhm


def fwhm_at(energy: float, fraction: float) -> Callable[[np.ndarray], np.ndarray]:
    """Energy resolution known at one energy in keV, for :func:`broaden`.

    ``fraction`` is FWHM / energy, 0.07 for 7%. Elsewhere it scales with 1/sqrt(E), as
    the statistics of light or charge carriers do; ``fwhm_at(662, 0.07)`` is a common
    size for sodium iodide.
    """
    energy = _checks.positive(energy, "energy")
    if not 0 <= fraction < 1:
        msg = "the resolution is a fraction of the energy, such as 0.07 for 7%"
        raise ValueError(msg)
    return lambda energies: fraction * np.sqrt(energy * np.asarray(energies))


def broaden(
    energies, resolution: Callable[[np.ndarray], np.ndarray], seed=None
) -> np.ndarray:
    """Energies in keV as a detector with Gaussian resolution measures them.

    ``resolution`` gives the full width at half maximum in keV for an array of energies
    in keV: :func:`geb`, :func:`fwhm_at` or a function of yours. Zero stays zero (no
    hit), and what would fall below zero becomes zero.

    ``seed`` is a whole number or a numpy random generator. Use different seeds for
    detectors that you broaden separately, or their noise is the same.

    It takes the energies of single pulses, such as ``hits.energy``, not a histogram or
    a tally, whose counts have no energies to smear any more.
    """
    energies = _array(energies, "energies")
    if np.any(energies < 0):
        msg = "energies must not be negative"
        raise ValueError(msg)
    if not callable(resolution):
        msg = "the resolution must be a function, such as fwhm_at(662, 0.07)"
        raise TypeError(msg)
    broad = energies.copy()
    hit = energies > 0
    fwhm = np.broadcast_to(
        np.asarray(resolution(energies[hit]), dtype=float), (np.count_nonzero(hit),)
    )
    if not np.all(np.isfinite(fwhm) & (fwhm >= 0)):
        wrong = energies[hit][~(np.isfinite(fwhm) & (fwhm >= 0))][0]
        msg = f"the resolution at {wrong:g} keV is negative or not a number"
        raise ValueError(msg)
    noise = _random.generator(seed, _random.BROADEN).standard_normal(len(energies))[hit]
    broad[hit] = np.maximum(energies[hit] + fwhm / _FWHM * noise, 0)
    return broad


def measuring_time(
    n_events: int, activity: float, events_per_decay: float = 1.0
) -> float:
    """Seconds in which a source of ``activity`` in Bq gives as many events.

    ``events_per_decay`` is for sources that only simulate a part of every decay: the
    branching ratio of the simulated gamma (or their sum, for one gamma per event),
    times the fraction of the full solid angle into which it is emitted,
    ``(1 - cos(angle)) / 2`` for a cone with that half-opening.

    The activity is constant. It must not have been put into the simulation already,
    through the number of primaries per event for example.
    """
    return _checks.count(n_events, "the number of events") / _event_rate(
        activity, events_per_decay
    )


def _event_rate(activity: float, events_per_decay: float) -> float:
    return _checks.positive(activity, "activity") * _checks.positive(
        events_per_decay, "number of events per decay"
    )


def count_rate(
    counts,
    n_events: int,
    activity: float,
    *,
    weights=None,
    events_per_decay: float = 1.0,
) -> tuple[float, float]:
    """Counts per second and their standard error, for a source of ``activity`` in Bq.

    ``counts`` has the event of every count, such as ``hits.event[in_peak]``; counts of
    the same event are correlated, which the error includes. ``n_events`` are all the
    events of the run, also those without a hit. ``weights`` are those of the counts, if
    the primaries had any. They must average to 1 over the primaries of the run: divide
    them by their average otherwise. For ``events_per_decay``, see
    :func:`measuring_time`.

    The error is that of the simulation. A measurement of ``t`` seconds has fluctuations
    of ``sqrt(rate / t)`` of its own. Without any counts the error is zero and means
    nothing; the rate is then below ``3 / measuring_time(...)`` with 95% confidence.
    """
    rate = _event_rate(activity, events_per_decay)
    n = _checks.count(n_events, "the number of events", 2)
    if np.asarray(counts).dtype == bool:
        msg = "counts must be indices of events: use numpy.flatnonzero on True/False"
        raise ValueError(msg)
    counts = _array(counts, "events of the counts")
    if np.any((counts != np.floor(counts)) | (counts < 0) | (counts >= n)):
        msg = f"counts must be the indices of events, from 0 to {n - 1}"
        raise ValueError(msg)
    weights = np.ones(len(counts)) if weights is None else _array(weights, "weights")
    if weights.shape != counts.shape:
        msg = "expected one weight per count"
        raise ValueError(msg)
    if not len(counts):
        return 0.0, 0.0
    per_event = np.bincount(
        np.unique(counts, return_inverse=True)[1].reshape(-1), weights
    )
    mean = per_event.sum() / n
    # the events without counts are the zeros of the average
    variance = max((per_event**2).sum() / n - mean**2, 0) / (n - 1)
    return rate * mean, rate * math.sqrt(variance)


def event_times(
    n_events: int, activity: float, seed=None, events_per_decay: float = 1.0
) -> np.ndarray:
    """Start of every event in microseconds, for a source of ``activity`` in Bq.

    The starts are those of a Poisson process, in ascending order. Add them to the times
    of the hits: ``event_times(...)[hits.event] + hits.time``. The last one is close to
    :func:`measuring_time`, but fluctuates. The activity is constant, so measurements
    that last as long as the half-life need more than this. For ``events_per_decay``,
    see :func:`measuring_time`.
    """
    n = _checks.count(n_events, "the number of events", 0)
    mean = _SECOND / _event_rate(activity, events_per_decay)
    return np.cumsum(_random.generator(seed, _random.EVENT_TIMES).exponential(mean, n))


def _events_of(nested: ak.Array) -> np.ndarray:
    """Index of the event for all steps, in the order of ``ak.flatten``."""
    per_event = ak.sum(ak.num(nested, axis=2), axis=1)
    return np.repeat(np.arange(len(nested)), ak.to_numpy(per_event))


def hits(
    events: ak.Array,
    volumes: str | Sequence[str] | None = None,
    *,
    integration_time: float | None = None,
    threshold: float = 0.0,
    from_first_deposit: bool = False,
) -> ak.Array:
    """The pulses of each detector in each event, as one flat array of records.

    A detector is a physical volume, one of ``volumes`` or by default everything where
    energy is deposited, also passive volumes and the world. Copies with the same name
    count as one detector. Its deposits add up from the first one on for
    ``integration_time`` in microseconds, by default for the whole event; later ones
    make further hits. Pulses below ``threshold`` in keV are left out. It applies to
    the exact energy: to cut on the measured one, call :func:`broaden` first and select.

    The fields are ``event`` (index in ``events``, not its ``id``), ``volume``,
    ``time`` (mean, weighted with the energy, in microseconds after the start of the
    event), ``energy`` in keV, and ``weight`` if steps have one. The hits are sorted by
    event, volume and time. The events need the fields ``step_energy``, ``step_volume``
    and ``step_time``.

    With weighted primaries, a hit has the weight of its event and its true energy.
    Weight windows are different: they change weights within an event, whose energies
    then do not add up to pulses, which is an error here.

    A radioactive ion as primary decays at a random time after the start of its event,
    as long as it lives. For a source with a given activity, that time is not the time of
    the decay: set ``from_first_deposit``, which counts the times of each event from its
    first deposit anywhere, and place the events with :func:`event_times`. Otherwise
    there would be no accidental coincidences and no dead time, and a warning says so. Next to months, nanoseconds get lost, already inside Geant4.
    What would decay later than a year, does not decay at all by default, and ions with
    a mean life above a year, such as Na-22, Co-60 and Cs-137, never do (see
    ``app.set_decay_time_limit``). A short life avoids both. Run
    one event with the ion first, which makes it known to Geant4, and then
    ``app.commands(["/particle/select Na22", "/particle/property/lifetime 1 ns"])``. Its
    daughters keep their lives.
    """
    steps = events.track.step if "track" in events.fields else None
    needed = ("energy", "volume", "time")
    if steps is None or not set(needed) <= set(steps.fields):
        msg = "hits need events with the fields step_energy, step_volume and step_time"
        raise ValueError(msg)
    if integration_time is not None:
        integration_time = _checks.positive(integration_time, "integration time")
    threshold = _checks.not_negative(threshold, "threshold")

    selected = steps.energy > 0
    if from_first_deposit:
        first = ak.min(ak.min(steps.time[selected], axis=2), axis=1)
        first = ak.fill_none(first, 0.0)
        steps = ak.zip(
            {
                **{name: steps[name] for name in steps.fields},
                "time": steps.time - first,
            },
            depth_limit=3,
        )
    if volumes is not None:
        volumes = [volumes] if isinstance(volumes, str) else list(volumes)
        inside = ak.zeros_like(selected)
        for volume in volumes:
            here = steps.volume == volume
            if ak.num(events, axis=0) and not ak.any(here, axis=None):
                names_seen = np.unique(
                    ak.to_numpy(ak.flatten(steps.volume, axis=None))
                ).tolist()
                warnings.warn(
                    f"no step in '{volume}', only in {names_seen}; give names of "
                    "physical volumes",
                    stacklevel=2,
                )
            inside = inside | here
        selected = selected & inside

    event = _events_of(steps.energy)[ak.to_numpy(ak.flatten(selected, axis=None))]
    energy, time = (
        ak.to_numpy(ak.flatten(steps[name][selected], axis=None)).astype(float)
        for name in ("energy", "time")
    )
    names, detector = np.unique(
        ak.to_numpy(ak.flatten(steps.volume[selected], axis=None)), return_inverse=True
    )
    detector = detector.reshape(-1)

    order = np.lexsort((time, detector, event))
    event, detector, time, energy = (x[order] for x in (event, detector, time, energy))
    label = event * max(len(names), 1) + detector
    if integration_time is None:
        opens = np.ones(len(time), dtype=bool)
        opens[1:] = np.diff(label) != 0
    else:
        _check_resolution(time, integration_time, "integration time")
        opens = _openers(time, integration_time, label)
    hit = np.cumsum(opens) - 1
    total = np.bincount(hit, energy)
    # relative to the first deposit, which keeps the digits of late times
    delay = np.bincount(hit, energy * (time - time[opens][hit]))
    keep = total >= threshold
    if not from_first_deposit and np.any(time > 1e6):
        warnings.warn(
            "some hits are more than 1 s after the start of their event, as for "
            "radioactive primaries; see from_first_deposit",
            stacklevel=2,
        )
    fields = {
        "event": event[opens][keep],
        "volume": _arrays.from_numpy(names[detector[opens]][keep]),
        "time": (time[opens] + delay / total)[keep],
        "energy": total[keep],
    }
    if "weight" in steps.fields:
        fields["weight"] = _event_weights(steps.weight, fields["event"])
    return ak.Array(fields)


def _event_weights(weights: ak.Array, event: np.ndarray) -> np.ndarray:
    low, high = (
        ak.to_numpy(f(f(weights, axis=2), axis=1)[event], allow_missing=False)
        for f in (ak.min, ak.max)
    )
    if np.any(low != high):
        msg = (
            f"event {event[low != high][0]} has particles of different weights, whose "
            "energies do not add up to a pulse; run without weight windows, and give "
            "the primaries of an event the same weight"
        )
        raise ValueError(msg)
    return low


def pile_up(
    times, energies, tau: float, detectors=None
) -> tuple[np.ndarray, np.ndarray]:
    """Add up pulses that come within ``tau`` microseconds of the first one.

    Returns ``first, energies``: the indices of the pulses that others were added to (or
    that stayed alone), and the energies of the sums. ``times[first]`` are their times,
    and any other array can be indexed in the same way. They are sorted by time. Leave
    out hits of zero energy before.

    The pulse takes up everything that comes before ``tau`` is over, and then the next
    one starts: ``n`` pulses per microsecond become ``n / (1 + n tau)``, of which the
    fraction ``exp(-n tau)`` is undisturbed. ``detectors`` has the detector of each
    pulse; without it, all are in the same one.
    """
    times = _array(times, "times")
    energies = _array(energies, "energies")
    if energies.shape != times.shape:
        msg = "expected one energy for each time"
        raise ValueError(msg)
    tau = _checks.positive(tau, "pulse time")
    _check_resolution(times, tau, "pulse time")
    labels = _labels(detectors, len(times))
    order = np.lexsort((times, labels))
    opens = _openers(times[order], tau, labels[order])
    total = np.bincount(np.cumsum(opens) - 1, energies[order])
    first = order[opens]
    by_time = np.argsort(times[first], kind="stable")
    return first[by_time], total[by_time]


def dead_time(times, tau: float, paralyzable: bool, detectors=None) -> np.ndarray:
    """Which pulses a detector records that is dead for ``tau`` microseconds after one.

    Returns True or False for each of ``times``, which need no order. A non-paralyzable
    detector ignores what comes while it is dead, and records ``n / (1 + n tau)`` of
    ``n`` pulses per microsecond. In a paralyzable one, these pulses start the dead time
    anew, which leaves ``n exp(-n tau)``. ``detectors`` has the detector of each pulse,
    if there are several that are dead independently.
    """
    times = _array(times, "times")
    tau = _checks.positive(tau, "dead time")
    _check_resolution(times, tau, "dead time")
    labels = _labels(detectors, len(times))
    order = np.lexsort((times, labels))
    if paralyzable:
        opens = np.ones(len(times), dtype=bool)
        opens[1:] = (np.diff(times[order]) >= tau) | (np.diff(labels[order]) != 0)
    else:
        opens = _openers(times[order], tau, labels[order])
    recorded = np.empty(len(times), dtype=bool)
    recorded[order] = opens
    return recorded


def coincidences(
    times,
    energies,
    detectors,
    window: float,
    energy_window: tuple[float, float] | None = None,
    *,
    multiples: str = "keep",
) -> np.ndarray:
    """Pairs of hits in different detectors, less than ``window`` microseconds apart.

    Returns the indices of the hits, one row per pair with the earlier hit first. A pair
    from one event is a true coincidence (or a scattered one), others are accidental::

        pairs = coincidences(times, energies, hits.volume, 0.004, (435, 585))
        true = hits.event[pairs[:, 0]] == hits.event[pairs[:, 1]]

    ``window`` is the largest time difference, on both sides, so that detectors with
    rates R1 and R2 have ``2 window R1 R2`` accidental pairs. ``energy_window`` has the
    lowest and highest energy in keV; other hits, and those of zero energy, are ignored
    from the start.

    With three hits or more in coincidence, ``multiples="keep"`` returns every pair, and
    ``"discard"`` none of the pairs that share a hit with another one. Scanners differ
    in this, which matters at high rates.
    """
    times = _array(times, "times")
    energies = _array(energies, "energies")
    if energies.shape != times.shape:
        msg = "expected one energy for each time"
        raise ValueError(msg)
    window = _checks.positive(window, "coincidence window")
    _check_resolution(times, window, "coincidence window")
    if multiples not in ("keep", "discard"):
        msg = "multiples must be 'keep' or 'discard'"
        raise ValueError(msg)
    labels = _labels(detectors, len(times))
    wanted = energies > 0
    if energy_window is not None:
        low, high = energy_window
        if not low < high:
            msg = "the energy window needs a lower and a higher energy"
            raise ValueError(msg)
        wanted &= (energies >= low) & (energies <= high)
    index = np.flatnonzero(wanted)
    index = index[np.argsort(times[index], kind="stable")]
    t = times[index]

    # all pairs (i, j) with i < j and t[j] < t[i] + window
    n = np.searchsorted(t, t + window, side="left") - np.arange(len(t)) - 1
    i = np.repeat(np.arange(len(t)), n)
    j = i + 1 + np.arange(len(i)) - np.repeat(np.cumsum(n) - n, n)
    pairs = np.column_stack([index[i], index[j]])
    pairs = pairs[labels[pairs[:, 0]] != labels[pairs[:, 1]]]
    if multiples == "discard":
        used = np.bincount(pairs.ravel(), minlength=len(times))
        pairs = pairs[(used[pairs] == 1).all(axis=1)]
    return pairs
