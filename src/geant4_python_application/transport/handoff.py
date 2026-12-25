"""Passing particles between the native engine and the Geant4 application.

A typical use: the native engine carries photons through a thick shield with weight
windows and records those that come out, then Geant4 simulates the detector behind
it in full detail, including electrons.

Two ways of coupling avoid counting a particle twice:

- End the native simulation at a plane behind the shield, and give Geant4 the complete
  geometry. Particles that scatter back into the shield are then followed by Geant4.
  To do so, make the plane a ``vacuum`` boundary, record it, and cut every cell off
  there: ``cell.region = cell.region & -plane``.
- Keep a model of the detector in the native geometry, take the particles
  :func:`entering` it, and give Geant4 the detector alone, surrounded by vacuum.
  Particles that leave the detector and return are then counted by the native
  engine.
"""

from __future__ import annotations

from functools import reduce
from operator import or_
from typing import TYPE_CHECKING

import numpy as np

from geant4_python_application.transport.simulation import Simulation
from geant4_python_application.transport.source import Source
from geant4_python_application.transport.tallies import Estimate

if TYPE_CHECKING:
    import awkward as ak

    from geant4_python_application.transport.geometry import Cell

_NAMES = {"photon": "gamma", "neutron": "neutron"}  # native: Geant4
_NUDGE = 1e-7  # cm; far enough to leave a surface, whose thickness is 1e-10 cm


class Handoff:
    """Particles for Geant4, and how to normalise what Geant4 makes of them.

    - ``primaries``: pass it, or slices of it, to ``Application.run``.
    - ``history``: native history that the particles of each event stem from.
    - ``crossing``: index of the crossing that each primary is a copy of, in the
      order of the flattened primaries.
    - ``source_particles_per_event``: divide a mean per Geant4 event by it to get the
      result per source particle of the native simulation.
    """

    def __init__(self, primaries, history, crossing, histories: int, per_event: float):
        self.primaries, self.history, self.crossing = primaries, history, crossing
        self.histories, self.source_particles_per_event = histories, per_event

    def __len__(self) -> int:
        return len(self.history)

    def __repr__(self) -> str:
        return (
            f"Handoff({len(self.crossing)} particles in {len(self)} events, "
            f"{self.source_particles_per_event:.6g} source particles per event)"
        )

    def per_source_particle(self, scores) -> Estimate:
        """Result per native source particle from one score per Geant4 event.

        ``scores`` has the shape (events, ...). The error covers both simulations:
        events that stem from the same history count as one sample, and histories
        that never arrived count as zeros.
        """
        scores = np.asarray(scores, dtype=float)
        if len(scores) != len(self):
            message = f"expected one score for each of the {len(self)} events"
            raise ValueError(message)
        _, index = np.unique(self.history, return_inverse=True)
        sums = np.zeros((index.max() + 1, *scores.shape[1:]))
        np.add.at(sums, index, scores)
        # what an event is worth per source particle, times all source particles
        sums *= self.histories / (self.source_particles_per_event * len(self))
        n = self.histories
        mean = sums.sum(axis=0) / n
        variance = ((sums**2).sum(axis=0) / n - mean**2) / max(n - 1, 1)
        return Estimate(mean, np.sqrt(np.maximum(variance, 0)))


def to_primaries(
    crossings: Simulation | np.ndarray,
    count: int | None = None,
    rng: np.random.Generator | int | None = None,
    *,
    histories: int | None = None,
    particle: str | None = None,
    group: bool = False,
) -> Handoff:
    """Turn recorded crossings into primaries for ``Application.run``.

    ``crossings`` is a simulation that has recorded some, or a selection of the array
    returned by ``Simulation.crossings``; the latter needs the number of
    ``histories`` that were run, and ``particle`` unless they are photons.

    Geant4 primaries have no weights, so ``count`` (default: as many as there are
    crossings) particles are drawn with probabilities proportional to the weights,
    without bias: a crossing is taken as many times as its weight is worth, rounded
    up or down at random (systematic sampling, a comb).

    Every particle gets an event of its own, as pulse height spectra need, and
    ``Handoff.history`` tells which ones belong together. ``group=True`` puts all
    particles of a history into one event instead, where a detector sees them at the
    same time. That is only meaningful for an analog simulation: the copies made by
    splitting and by the comb would pile up. Means are right either way.
    """
    if isinstance(crossings, Simulation):
        simulation = crossings
        _check_complete(simulation)
        crossings = simulation.crossings()
        crossings = crossings[~crossings["repeat"]]
        histories = simulation.histories if histories is None else histories
        particle = simulation.particle if particle is None else particle
    if histories is None:
        message = "give the number of histories behind the crossings (histories=...)"
        raise ValueError(message)
    particle = "photon" if particle is None else particle
    if particle not in _NAMES:
        message = f"Geant4 can take over {' or '.join(_NAMES)}s, not '{particle}'"
        raise ValueError(message)
    if len(crossings) == 0:
        message = (
            "no crossings were recorded: list surfaces in Simulation(record=...), "
            "and use weight windows if particles hardly reach them"
        )
        raise ValueError(message)
    count = len(crossings) if count is None else int(count)
    if count < 1:
        message = "count must be positive"
        raise ValueError(message)

    order = np.argsort(crossings["history"], kind="stable")
    teeth, weight = _comb(crossings["weight"][order], count, np.random.default_rng(rng))
    index = order[teeth]
    chosen = crossings[index]
    if group:
        history, sizes = np.unique(chosen["history"], return_counts=True)
    else:
        history, sizes = chosen["history"].copy(), np.ones(count, dtype=int)
    primaries = _records(chosen, _NAMES[particle], sizes)
    per_event = histories * count / (weight * len(history))
    return Handoff(primaries, history, index, int(histories), per_event)


def _check_complete(simulation: Simulation) -> None:
    if simulation.engine.counters()["dropped"]:
        message = (
            f"the list of crossings is full ({simulation.max_records}) and later ones "
            "are missing; raise max_records or run fewer histories"
        )
        raise ValueError(message)


def _comb(weights: np.ndarray, count: int, rng) -> tuple[np.ndarray, float]:
    """Indices of ``count`` equally spaced teeth on the summed weights, and the sum."""
    total = np.cumsum(weights)
    teeth = (np.arange(count) + rng.random()) * (total[-1] / count)
    index = np.searchsorted(total, teeth, side="right")
    return np.minimum(index, len(weights) - 1), float(total[-1])


def _records(particles: np.ndarray, name: str, sizes: np.ndarray) -> ak.Array:
    import awkward as ak  # noqa: PLC0415

    def vector(field: str) -> ak.Array:
        return ak.zip({x: particles[field][:, i] for i, x in enumerate("xyz")})

    flat = ak.zip(
        {
            "particle": ak.Array([name])[np.zeros(len(particles), dtype=int)],
            "energy": particles["energy"] / 1e3,  # keV
            "position": vector("position"),  # cm
            "direction": vector("direction"),
        },
        depth_limit=1,
    )
    return ak.Array({"primaries": ak.unflatten(flat, sizes)})


def entering(simulation: Simulation, cells: Cell | list[Cell]) -> np.ndarray:
    """The recorded crossings that lead into ``cells`` from outside of them.

    The simulation must record all surfaces of the cells, for example with
    ``record=cell.region.surfaces``. Particles also enter a cell from volumes inside of
    it: list those as well to count only what comes from outside.
    """
    cells = list(cells) if isinstance(cells, (list, tuple)) else [cells]
    wanted = {i for i, c in enumerate(simulation.cells) if any(c is x for x in cells)}
    if len(wanted) != len(cells):
        message = "these cells do not belong to the simulation"
        raise ValueError(message)
    recorded = {id(s) for s in simulation.record}
    if any(id(s) not in recorded for c in cells for s in c.region.surfaces):
        message = (
            "some surfaces of the cells are not recorded; use "
            "Simulation(record=[s for c in cells for s in c.region.surfaces])"
        )
        raise ValueError(message)
    _check_complete(simulation)
    crossings = simulation.crossings()
    crossings = crossings[~crossings["repeat"]]
    step = _NUDGE * crossings["direction"]
    before, after = (
        [
            not wanted.isdisjoint(simulation.engine.containing_cells(r))
            for r in (crossings["position"] + sign * step).tolist()
        ]
        for sign in (-1, 1)
    )
    return crossings[np.array(after, dtype=bool) & ~np.array(before, dtype=bool)]


def from_events(events, volume: str | list[str], particle: str = "photon") -> Source:
    """Source of the particles that enter ``volume`` in a Geant4 simulation.

    ``events`` comes from ``Application.run`` with the event fields ``track_id``,
    ``track_parent_id``, ``track_particle``, ``track_initial_time``, ``step_volume``,
    ``step_volume_post``, ``step_position``, ``step_momentum``, ``step_time`` and
    ``step_track_kinetic_energy`` (see ``Application.set_event_fields``). ``volume`` is
    the name of a physical volume, or a list of names that count as one volume.

    Only the first entry of a particle counts, and none of the descendants that it has
    afterwards: from then on the native engine follows it, also out of the volume and
    back.

    Results of the native simulation are then per Geant4 event. History ``i`` starts
    from the entering particle ``i`` modulo their number, so run many times more
    histories than that. The errors do not include the statistics of the Geant4
    simulation. Weights that weight windows gave the particles are taken over.
    """
    import awkward as ak  # noqa: PLC0415

    if particle not in _NAMES:
        message = f"the native engine takes {' or '.join(_NAMES)}s, not '{particle}'"
        raise ValueError(message)
    fields = (
        {
            f"{level}_{name}"
            for level, table in (("track", events), ("step", events["track"]))
            if level in table.fields
            for name in table[level].fields
        }
        if "track" in events.fields
        else set()
    )
    needed = (
        "track_id",
        "track_parent_id",
        "track_particle",
        "track_initial_time",
        "step_volume",
        "step_volume_post",
        "step_position",
        "step_momentum",
        "step_time",
        "step_track_kinetic_energy",
    )
    missing = [name for name in needed if name not in fields]
    if missing:
        message = (
            f"the events lack {', '.join(missing)}; request them before the run, for "
            "example app.set_event_fields(app.get_event_fields_complete())"
        )
        raise ValueError(message)
    track, steps = events.track, events.track.step
    names = [volume] if isinstance(volume, str) else list(volume)

    def inside(volumes):
        return reduce(or_, [volumes == name for name in names])

    enters = ~inside(steps.volume) & inside(steps.volume_post)
    enters = enters & (track.particle == _NAMES[particle])
    enters = enters & _first_entries(ak, track, enters)
    # of several entries of a track, the first
    enters = enters & (ak.local_index(enters, axis=2) == ak.argmax(enters, axis=2))

    def pick(array) -> np.ndarray:
        return ak.to_numpy(ak.flatten(array[enters], axis=None)).astype(float)

    energy = pick(steps.track_kinetic_energy) * 1e3  # eV
    if len(energy) == 0:
        message = f"no {particle} enters a volume named {' or '.join(map(repr, names))}"
        raise ValueError(message)
    position, direction = (
        np.stack([pick(vector[x]) for x in names], axis=1)
        for vector, names in (
            (steps.position, ("x", "y", "z")),
            (steps.momentum, ("px", "py", "pz")),
        )
    )
    weight = np.full(len(energy), len(energy) / len(events))
    if "weight" in steps.fields:  # of a run with weight windows
        weight *= pick(steps.weight)
    return Source.particles(position / 10, direction, energy, weight)


def _first_entries(ak, track, enters):
    """Whether each track stems from no other one after that has entered."""
    count = ak.num(track.id, axis=1)
    entering = ak.any(enters, axis=2)
    keep = np.ones(int(ak.sum(count)), dtype=bool)
    first = np.concatenate([[0], np.cumsum(ak.to_numpy(count))])
    for event in np.flatnonzero(ak.to_numpy(ak.sum(entering, axis=1)) > 1):
        ids = ak.to_list(track.id[event])
        parents = dict(zip(ids, ak.to_list(track.parent_id[event])))
        born = dict(zip(ids, ak.to_list(track.initial_time[event])))
        times = ak.to_list(ak.firsts(track.step.time[event][enters[event]], axis=1))
        entered = {i: t for i, t in zip(ids, times) if t is not None}
        for k, i in enumerate(ids):
            if i not in entered:
                continue
            child, ancestor = i, parents[i]
            while ancestor in parents:
                if ancestor in entered and born[child] >= entered[ancestor]:
                    keep[first[event] + k] = False
                    break
                child, ancestor = ancestor, parents[ancestor]
    return ak.unflatten(keep, count)
