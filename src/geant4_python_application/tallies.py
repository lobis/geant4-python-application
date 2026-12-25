"""Results that Geant4 adds up during a run, without storing events.

>>> app.tallies.fluence("flux", "detector", particle="neutron", edges=edges)
>>> app.tallies.pulse_height("spectrum", "crystal", edges=range(0, 1000, 2))
>>> app.set_event_fields({"id"})  # nothing else has to be stored
>>> app.run(1_000_000)
>>> app.tallies["flux"].mean, app.tallies["flux"].error
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Iterable

import numpy as np

if TYPE_CHECKING:
    from geant4_python_application.application import Application


class TallyResult:
    """Means per event of the last run, and their statistical errors.

    ``mean`` and ``error`` (one standard deviation) have one value per energy bin, whose
    ``edges`` are in keV, or a single one without bins. For a tally of nuclides they are
    dictionaries by nuclide. ``events`` is the number of simulated events.

    Results of independent runs of the same tally can be added up with ``+``.
    """

    def __init__(self, sums, squares, events: int, scale: float = 1.0, edges=None):
        self._sums = sums
        self._squares = squares
        self._scale = scale
        self.events = events
        self.edges = None if edges is None else np.asarray(edges, dtype=float)

    def _statistics(self, total, squares):
        n = self.events
        if n == 0:
            return np.nan * total, np.nan * total
        mean = total / n
        if n == 1:
            return mean * self._scale, np.nan * mean
        variance = np.maximum(squares / n - mean**2, 0) / (n - 1)
        return mean * self._scale, np.sqrt(variance) * self._scale

    def _values(self, index: int):
        if isinstance(self._sums, dict):
            return {
                name: float(
                    self._statistics(self._sums[name], self._squares[name])[index]
                )
                for name in sorted(self._sums, key=self._sums.get, reverse=True)
            }
        values = self._statistics(self._sums, self._squares)[index]
        return float(values[0]) if self.edges is None else values

    @property
    def mean(self):
        return self._values(0)

    @property
    def error(self):
        return self._values(1)

    def __add__(self, other: TallyResult) -> TallyResult:
        if not isinstance(other, TallyResult):
            return NotImplemented
        same_edges = (self.edges is None) == (other.edges is None) and (
            self.edges is None or np.array_equal(self.edges, other.edges)
        )
        if (
            not same_edges
            or isinstance(self._sums, dict) != isinstance(other._sums, dict)
            or not np.isclose(self._scale, other._scale)
        ):
            message = "only results of the same tally can be added"
            raise ValueError(message)
        if isinstance(self._sums, dict):
            names = {*self._sums, *other._sums}
            sums, squares = (
                {name: a.get(name, 0.0) + b.get(name, 0.0) for name in names}
                for a, b in (
                    (self._sums, other._sums),
                    (self._squares, other._squares),
                )
            )
        else:
            sums = self._sums + other._sums
            squares = self._squares + other._squares
        events = self.events + other.events
        return TallyResult(sums, squares, events, self._scale, self.edges)

    def __radd__(self, other):
        return self if other == 0 else NotImplemented  # for sum()

    def __repr__(self) -> str:
        if isinstance(self._sums, dict):
            return f"<TallyResult {len(self._sums)} nuclides, {self.events} events>"
        if self.edges is None:
            return f"<TallyResult {self.mean:.4g} +- {self.error:.2g}, {self.events} events>"
        return f"<TallyResult {len(self._sums)} bins, {self.events} events>"


def _edges(edges) -> np.ndarray:
    edges = np.asarray(list(edges) if isinstance(edges, range) else edges, dtype=float)
    if (
        edges.ndim != 1
        or len(edges) < 2
        or not np.all(np.isfinite(edges))
        or not np.all(np.diff(edges) > 0)
        or edges[0] < 0
    ):
        message = "edges must be at least two ascending energies in keV"
        raise ValueError(message)
    return edges


class Tallies:
    """The tallies of an application, by name.

    Volumes are given by the name of a physical or a logical volume, which includes all of
    its copies. Volumes inside of it only count with ``daughters=True``. Tallies can be
    added and removed between runs. Weights, for example from weight windows, are included.
    """

    def __init__(self, application: Application):
        self._application = application
        self._definitions = {}
        self._edges = {}
        self._stale = set()  # defined since the last run

    def _set(self, name, kind, volume, *, edges=None, daughters=False, **options):
        response = options.get("response", ([], []))
        self._define(
            {
                **self._definitions,
                name: (
                    kind,
                    volume,
                    bool(daughters),
                    options.get("particles", []),
                    [] if edges is None else (1e-3 * edges).tolist(),
                    response[0],
                    response[1],
                    options.get("logarithmic", True),
                    options.get("size", 0.0),
                ),
            }
        )
        self._edges[name] = edges
        self._stale.add(name)

    def _define(self, definitions) -> None:
        self._application._call("", "set_tallies", definitions)
        self._definitions = definitions

    def fluence(
        self,
        name: str,
        volume: str,
        particle: str | Iterable[str] | None = None,
        *,
        edges=None,
        response=None,
        interpolation: str = "log-log",
        volume_cm3: float | None = None,
        daughters: bool = False,
    ) -> None:
        """Fluence per event in 1/cm2, averaged over a volume, from the lengths of tracks.

        ``edges`` are bins in energy (keV). ``response`` is a pair of energies (keV) and
        values, for example fluence-to-dose coefficients; the result is then the
        integral of fluence times response, in the unit of the response times 1/cm2.
        Particles with energies outside of the response's table do not contribute.

        The track of a charged particle counts in the energy bins that it slows down
        through. Geant4 computes the size of the volume, for complicated shapes only to
        about 0.1 %. ``volume_cm3`` overrides it, and is needed for parameterised volumes
        and radial replicas. ``daughters=True`` is refused if a volume inside is also in
        other places, which Geant4 cannot tell apart here. With ``response=(energies, values)`` equal to the
        energy, this is the energy fluence.
        """
        particles = [particle] if isinstance(particle, str) else list(particle or [])
        options = {"particles": particles}
        if response is not None:
            energy, value = (np.asarray(x, dtype=float) for x in response)
            if (
                energy.ndim != 1
                or energy.shape != value.shape
                or len(energy) < 2
                or not np.all(np.diff(energy) > 0)
                or not np.all(np.isfinite(value))
                or not energy[0] >= 0
            ):
                message = (
                    "response must be a pair of ascending energies in keV and as many "
                    "values"
                )
                raise ValueError(message)
            options["response"] = ((1e-3 * energy).tolist(), value.tolist())
        if interpolation not in {"log-log", "linear"}:
            message = "interpolation must be 'log-log' or 'linear'"
            raise ValueError(message)
        options["logarithmic"] = interpolation == "log-log"
        if volume_cm3 is not None:
            if not volume_cm3 > 0:
                message = "volume_cm3 must be positive"
                raise ValueError(message)
            options["size"] = 1e3 * float(volume_cm3)
        edges = None if edges is None else _edges(edges)
        self._set(name, "fluence", volume, edges=edges, daughters=daughters, **options)

    def pulse_height(
        self, name: str, volume: str, edges, *, daughters: bool = False
    ) -> None:
        """Counts per event by energy (keV) that one event leaves in the volume.

        This is the spectrum of a detector. It stays right with weight windows and
        importances: the copies of a split particle are never added up in one count.
        For that, Russian roulette is off during runs with such tallies. Events that leave
        no energy do not count. All primaries of one event need the same weight. For the
        resolution of a detector, record events and use ``response.hits`` and
        ``response.broaden``, which smears single pulses, not a spectrum.
        """
        edges = _edges(edges)
        self._set(name, "pulse_height", volume, edges=edges, daughters=daughters)

    def nuclides(self, name: str, volume: str, *, daughters: bool = False) -> None:
        """Nuclides per event that nuclear reactions leave behind in the volume.

        Counts nuclei from deuterons on, but not the products of radioactive decays, nor
        nuclei that elastic scattering only pushed. Names are those of Geant4, such as
        ``"Co60"`` and ``"Co60[58.590]"`` for a level with this energy in keV.
        """
        self._set(name, "nuclides", volume, daughters=daughters)

    def remove(self, name: str) -> None:
        if name not in self._definitions:
            raise KeyError(name)
        self._define({k: v for k, v in self._definitions.items() if k != name})

    def __iter__(self):
        return iter(self._definitions)

    def __len__(self) -> int:
        return len(self._definitions)

    def __getitem__(self, name: str) -> TallyResult:
        """Result of the last run."""
        if name not in self._definitions:
            raise KeyError(name)
        results = self._application._call("", "get_tally_results")
        if name not in results or name in self._stale:
            message = f"tally '{name}' has no result yet; run the application first"
            raise RuntimeError(message)
        sums, squares, nuclides, size, events = results[name]
        if self._definitions[name][0] == "nuclides":
            sums = {key: value[0] for key, value in nuclides.items()}
            squares = {key: value[1] for key, value in nuclides.items()}
            return TallyResult(sums, squares, events)
        # mm / mm3 to 1/cm2
        scale = 100.0 / size if self._definitions[name][0] == "fluence" else 1.0
        return TallyResult(
            np.array(sums), np.array(squares), events, scale, self._edges[name]
        )
