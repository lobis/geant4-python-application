"""Setting up and running simulations with the native engine."""

from __future__ import annotations

import copy
import hashlib
import json
import math
import os
import time
import warnings
from typing import Sequence

import numpy as np

from geant4_python_application import _transport
from geant4_python_application.transport import _checks
from geant4_python_application.transport import data as _data
from geant4_python_application.transport.geometry import Cell, Surface, VoxelGrid
from geant4_python_application.transport.materials import (
    Material,
    MultigroupMaterial,
    split_name,
)
from geant4_python_application.transport.source import Source
from geant4_python_application.transport.tallies import (
    Estimate,
    Mesh,
    Tally,
    TallyResult,
    variance_of_variance,
)

_CHUNK = 200  # histories merged at a time by the engine
# random number stages: fixed source runs use 0, criticality cycles count from 1
_GENERATOR_STAGE = 1 << 40
# Scores per tally of a criticality calculation kept to judge their correlation. With
# many bins, at least 20 groups of cycles are kept nevertheless.
_MAX_SERIES = 20_000_000


class Parameter:
    """A quantity that tallies with ``derivatives=True`` are differentiated by.

    It scales one ``reaction`` of a material (or of one ``nuclide`` in it) for
    particles with energies in ``energy``; ``"total"`` scales all reactions, which
    is the same as scaling the density. Other reactions: ``scatter``,
    ``absorption``, ``capture`` and ``fission``; for photons also ``coherent``,
    ``incoherent``, ``photoelectric`` and ``pair``.
    """

    def __init__(
        self,
        material: Material | MultigroupMaterial,
        reaction: str = "total",
        *,
        nuclide: str | None = None,
        energy: tuple[float, float] = (0.0, math.inf),
    ):
        low, high = map(float, energy)
        if not 0 <= low < high:
            msg = "energy must be a range of ascending values"
            raise ValueError(msg)
        self.material, self.reaction = material, reaction
        self.nuclide, self.energy = nuclide, (low, high)

    def __repr__(self) -> str:
        what = f"{self.nuclide} in " if self.nuclide else ""
        return f"Parameter({self.reaction} of {what}{self.material.name})"


class WeightWindows:
    """Weight window lower bounds on a mesh, relative to the source weight.

    ``bounds`` has shape (n_energy, nx, ny, nz); zero means no window. ``particle`` is
    the one that they are meant for, as in :class:`Simulation`.
    """

    def __init__(
        self,
        mesh: Mesh,
        bounds: np.ndarray,
        energy: Sequence[float] | None = None,
        *,
        upper_ratio: float = 5.0,
        survival_ratio: float = 3.0,
        max_split: int = 20,
        particle: str | None = None,
    ):
        self.mesh = mesh
        self.energy = []
        if energy is not None and len(energy):
            self.energy = _checks.ascending(energy, "energy edges")
        n = len(self.energy) - 1 if self.energy else 1
        self.bounds = np.asarray(bounds, dtype=float).reshape(n, *mesh.shape)
        if not (np.isfinite(self.bounds).all() and (self.bounds >= 0).all()):
            msg = "bounds must be finite and not negative"
            raise ValueError(msg)
        if not 1 < survival_ratio < upper_ratio < math.inf:
            msg = "the ratios must fulfil 1 < survival < upper"
            raise ValueError(msg)
        self.upper_ratio, self.survival_ratio = upper_ratio, survival_ratio
        self.max_split = _checks.count(max_split, "max_split")
        self.particle = particle


class Result:
    """Results of a fixed source run; index it with a tally, its name or its number."""

    def __init__(self, tallies: list[TallyResult], histories, seconds, counters):
        self._tallies = tallies
        self.histories, self.seconds, self.counters = histories, seconds, counters

    def __getitem__(self, tally: Tally | str | int) -> TallyResult:
        if isinstance(tally, int):
            return self._tallies[tally]
        found = [t for t in self._tallies if t.tally is tally or t.tally.name == tally]
        if len(found) != 1:
            msg = f"{tally!r} is {'not a tally' if not found else 'several tallies'} "
            raise KeyError(msg + "of this simulation")
        return found[0]

    def summary(self) -> str:
        return "\n".join(t.summary() for t in self._tallies)


class CriticalityResult(Result):
    """Results of a criticality calculation.

    ``k`` combines the collision and track-length estimates of every active cycle;
    its error accounts for the correlation between cycles. ``entropy`` is the
    Shannon entropy (bits) of the fission source of every cycle.
    """

    def __init__(self, k, k_naive_std_dev, cycles, entropy, inactive, converged, **kw):
        super().__init__(**kw)
        self.k, self.k_naive_std_dev = k, k_naive_std_dev
        self.k_cycles, self.entropy = cycles, entropy
        self.inactive, self.source_converged = inactive, converged

    def __repr__(self) -> str:
        return f"k = {self.k.mean:.5f} +- {self.k.std_dev:.5f}"


class Simulation:
    """A transport problem solved by the native engine.

    ``particle`` is ``"photon"``, ``"neutron"`` or ``"multigroup"``; the first two
    read evaluated data from ``data`` (a :class:`DataLibrary` or its path). Results
    are identical for any number of ``threads`` (0: all).

    ``survival_biasing`` replaces absorption by a reduction of the particle weight,
    with Russian roulette below ``weight_cutoff``. Photons below ``energy_cutoff``
    (eV) deposit their energy on the spot; neutrons below it just disappear, without
    contributing to heating.

    The problem may be changed until it is run. Afterwards, call :meth:`reset` to make a
    change take effect; it discards the results.
    """

    def __init__(
        self,
        cells: Sequence[Cell],
        source: Source | None = None,
        *,
        particle: str = "photon",
        tallies: Sequence[Tally] = (),
        parameters: Sequence[Parameter] = (),
        data: _data.DataLibrary | str | os.PathLike | None = None,
        seed: int = 1,
        threads: int = 0,
        survival_biasing: bool = False,
        weight_cutoff: float = 0.25,
        energy_cutoff: float | None = None,
        weight_windows: WeightWindows | None = None,
        record: Sequence[Surface] = (),
        max_records: int = 1_000_000,
    ):
        if particle not in ("photon", "neutron", "multigroup"):
            msg = "particle must be 'photon', 'neutron' or 'multigroup'"
            raise ValueError(msg)
        self.cells, self.source, self.particle = list(cells), source, particle
        self.tallies, self.parameters = list(tallies), list(parameters)
        self.data = data
        self.seed = _checks.count(seed, "seed", 0)
        self.threads = _checks.count(threads, "threads", 0)
        self.survival_biasing = survival_biasing
        self.weight_cutoff = _checks.positive(weight_cutoff, "weight cutoff")
        if energy_cutoff is None:
            energy_cutoff = 1000.0 if particle == "photon" else 0.0
        self.energy_cutoff = _checks.not_negative(energy_cutoff, "energy cutoff")
        self.weight_windows = weight_windows
        self.record = list(record)
        self.max_records = _checks.count(max_records, "max_records")
        self._engine: _transport.Engine | None = None
        self._trends: list[list] = []
        self._seconds = 0.0
        self._groups: int | None = None
        self._eigenvalue = False  # whether the results are of a criticality run
        self._neutrons = 0  # source neutrons of its active cycles
        self._built = ""  # fingerprint of the problem that the engine was built from
        self._built_data = None

    # Building the native problem -------------------------------------------

    def _add_surfaces(self, engine) -> dict[int, int]:
        surfaces: dict[int, Surface] = {}
        for s in [s for c in self.cells for s in c.region.surfaces]:
            surfaces[id(s)] = s
        for s in [s for t in self.tallies for s in t.surfaces] + self.record:
            if id(s) not in surfaces:
                msg = "a tally or record uses a surface that bounds no cell"
                raise ValueError(msg)
        for s in list(surfaces.values()):
            if s._partner is not None:
                surfaces[id(s._partner[0])] = s._partner[0]
        index = {}
        for key, s in surfaces.items():
            index[key] = engine.add_surface(*s._definition(), s.boundary)
        for key, s in surfaces.items():
            if s._partner is not None:
                other, shift = s._partner
                engine.set_periodic(index[key], index[id(other)], shift)
        self._surface_index = index
        self._surfaces = list(surfaces.values())
        return index

    def _materials(self) -> list:
        found: dict[int, object] = {}
        for cell in self.cells:
            fills = (
                cell.fill.palette if isinstance(cell.fill, VoxelGrid) else [cell.fill]
            )
            for fill in fills:
                if fill is not None:
                    found[id(fill)] = fill
        kind = MultigroupMaterial if self.particle == "multigroup" else Material
        for m in found.values():
            if not isinstance(m, kind):
                msg = f"{self.particle} problems need {kind.__name__}, not {m!r}"
                raise TypeError(msg)
        return list(found.values())

    def _add_physics(self, engine, materials) -> list[list[str]]:
        """Set up the physics model; returns the component names of each material."""
        if self.particle == "multigroup":
            groups = {m.groups for m in materials}
            if len(groups) > 1:
                msg = "materials differ in their number of energy groups"
                raise ValueError(msg)
            self._groups = groups.pop() if groups else 1
            engine.set_multigroup(self._groups)
            for m in materials:
                engine.add_multigroup_material(
                    m.total,
                    m.capture,
                    m.fission,
                    m.nu_fission,
                    m.chi,
                    m.scatter.ravel(),
                    [] if m.mean_cosine is None else m.mean_cosine.ravel(),
                )
            return [[m.name] for m in materials]
        library = self.data
        if not isinstance(library, _data.DataLibrary):
            library = _data.DataLibrary(library)
        if self.particle == "photon":
            engine.set_photon()
            loaded: dict[str, int] = {}
            names = []
            for m in materials:
                elements = m.elements()
                for symbol in elements:
                    if symbol not in loaded:
                        loaded[symbol] = _data.load_photon_element(
                            engine, library, symbol
                        )
                engine.add_photon_material(
                    [loaded[s] for s in elements], list(elements.values())
                )
                names.append(list(elements))
            return names
        from geant4_python_application.transport.neutron import load_neutron_materials

        return load_neutron_materials(engine, library, materials)

    def _build(self) -> _transport.Engine:
        if not self.cells or len({id(c) for c in self.cells}) < len(self.cells):
            msg = "the geometry needs cells, each of them once"
            raise ValueError(msg)
        if len({id(t) for t in self.tallies}) < len(self.tallies):
            msg = "a tally is listed twice"
            raise ValueError(msg)
        engine = _transport.Engine()
        surfaces = self._add_surfaces(engine)
        materials = self._materials()
        index = {id(m): i for i, m in enumerate(materials)}
        index[id(None)] = -1
        components = self._add_physics(engine, materials)

        for cell in self.cells:
            rpn = [
                t if isinstance(t, int) else t[1] * (surfaces[id(t[0])] + 1)
                for t in cell.region._tokens
            ]
            material, grid = -1, -1
            if isinstance(cell.fill, VoxelGrid):
                fill = cell.fill
                palette = np.array([index[id(m)] for m in fill.palette], dtype=np.int32)
                grid = engine.add_grid(
                    fill.lower,
                    fill.spacing,
                    fill.materials.shape,
                    palette[fill.materials].ravel(),
                    [] if fill.density is None else fill.density.ravel(),
                    fill.tracking == "delta",
                )
            else:
                material = index[id(cell.fill)]
            engine.add_cell(rpn, material, cell.density, grid)

        for p in self.parameters:
            if id(p.material) not in index:
                msg = f"{p!r}: the material is not used in the geometry"
                raise ValueError(msg)
            photons_only = ("coherent", "incoherent", "photoelectric", "pair")
            unknown = (
                ("fission", "capture") if self.particle == "photon" else photons_only
            )
            if p.reaction in unknown:
                msg = f"{p!r}: {self.particle} data have no such reaction"
                raise ValueError(msg)
            i = index[id(p.material)]
            component = -1
            if p.nuclide is not None:
                name = p.nuclide
                if self.particle == "photon":
                    name = _element_of(p)
                if name not in components[i]:
                    msg = f"{p!r}: no such nuclide; have {components[i]}"
                    raise ValueError(msg)
                component = components[i].index(name)
            engine.add_param(i, component, p.reaction, *map(float, p.energy))

        cells = {id(c): i for i, c in enumerate(self.cells)}
        for tally in self.tallies:
            self._add_tally(engine, tally, cells, surfaces)
        engine.set_options(
            self.seed,
            self.threads,
            self.survival_biasing,
            self.weight_cutoff,
            max(1.0, self.weight_cutoff),
            self.energy_cutoff,
        )
        engine.record_surfaces([surfaces[id(s)] for s in self.record], self.max_records)
        self._set_windows(engine)
        engine.finalize()
        for tally in self.tallies:
            self._check_detectors(engine, tally)
        return engine

    def _check_detectors(self, engine, tally: Tally) -> None:
        r = tally.exclusion
        axes = np.concatenate([np.eye(3), -np.eye(3)]).tolist()
        for point in tally.points:
            # a detector on the outer boundary is inside in some directions only
            cells = {engine.find_cell(point, u) for u in axes} - {-1}
            if not cells:
                msg = f"the detector at {point} is outside every cell"
                raise ValueError(msg)
            around = set()
            if r > 0:
                around = {
                    engine.find_cell([a + r * b for a, b in zip(point, u)], u)
                    for u in axes
                }
            fills = {
                (id(self.cells[i].fill), self.cells[i].density) if i >= 0 else None
                for i in cells | around
            }
            if len(fills) > 1 and r > 0:
                warnings.warn(
                    f"the exclusion sphere of the detector at {point} reaches into "
                    "another material, but its flux is averaged as if it did not",
                    stacklevel=5,
                )

    def _add_tally(self, engine, tally: Tally, cells, surfaces) -> None:
        if tally.derivatives and not self.parameters:
            msg = f"tally '{tally.name}' wants derivatives of no parameters"
            raise ValueError(msg)
        if (
            tally.score == "heating"
            and tally.derivatives
            and self.particle == "neutron"
            and any(p.reaction != "total" for p in self.parameters)
        ):
            msg = (
                "neutron data give the heating of all reactions together: its "
                "derivatives exist only for parameters that scale the 'total'"
            )
            raise ValueError(msg)
        if tally.score == "heating" and self.particle == "multigroup":
            msg = "multigroup data have no heating"
            raise ValueError(msg)
        if tally.kind == "point":
            if self.particle == "neutron":
                msg = "point detectors support photons and multigroup particles only"
                raise NotImplementedError(msg)
            if any(
                s.boundary not in ("vacuum", "transmission") for s in self._surfaces
            ):
                msg = "point detectors do not support reflective or periodic boundaries"
                raise ValueError(msg)
        mesh = tally.mesh_grid or Mesh((0, 0, 0), (1, 1, 1), (1, 1, 1))
        missing = [c for c in tally.cells if id(c) not in cells]
        if missing:
            msg = f"tally '{tally.name}' uses cells outside the geometry"
            raise ValueError(msg)
        energy = tally.energy
        engine.add_tally(
            kind=tally.kind,
            score=tally.score,
            estimator=tally.estimator,
            bins=[cells[id(c)] for c in tally.cells]
            + [surfaces[id(s)] for s in tally.surfaces],
            lower=mesh.lower,
            spacing=mesh.spacing,
            shape=mesh.shape,
            points=tally.points,
            exclusion=tally.exclusion,
            collided_only=tally.collided_only,
            energy=energy,
            response_energy=tally.response[0],
            response=tally.response[1],
            derivatives=tally.derivatives,
        )

    def _set_windows(self, engine) -> None:
        w = self.weight_windows
        if w is None:
            engine.set_weight_windows(
                (0, 0, 0), (1, 1, 1), (1, 1, 1), [], [], 5.0, 3.0, 20
            )
            return
        engine.set_weight_windows(
            w.mesh.lower,
            w.mesh.spacing,
            w.mesh.shape,
            w.energy,
            w.bounds.ravel(),
            w.upper_ratio,
            w.survival_ratio,
            w.max_split,
        )

    @property
    def engine(self) -> _transport.Engine:
        """The native engine, built on first use. Later changes need :meth:`reset`."""
        if self._engine is None:
            self._built, self._built_data = self._fingerprint(), self.data
            self._engine = self._build()
            self._trends = [[] for _ in self.tallies]
        return self._engine

    def _fingerprint(self) -> str:
        """Identifies the problem, apart from the data library and weight windows."""
        return _digest(
            [
                (self.particle, self.seed, self.survival_biasing),
                (self.weight_cutoff, self.energy_cutoff),
                (self.cells, self.tallies, self.parameters, self.record, self.source),
            ]
        )

    def _changed(self) -> bool:
        """Whether the engine was built from another problem."""
        return self._engine is not None and (
            self._built_data != self.data or self._built != self._fingerprint()
        )

    def _ready(self) -> _transport.Engine:
        """The engine, with changes since the last run applied or refused."""
        if self._changed():
            if self._engine.samples and not self._eigenvalue:
                msg = (
                    "the problem was changed after it was run; call reset() to discard "
                    "the results and use the change"
                )
                raise RuntimeError(msg)
            self.reset()
        engine = self.engine
        engine.set_threads(self.threads)
        engine.set_max_records(self.max_records)
        self._set_windows(engine)
        return engine

    @property
    def histories(self) -> int:
        """Source particles behind the results; active ones after ``criticality``."""
        return self._neutrons if self._eigenvalue else self.engine.samples

    def reset(self) -> None:
        """Forget all results and rebuild the problem at the next run."""
        self._engine = None
        self._trends = []
        self._seconds = 0.0
        self._eigenvalue, self._neutrons = False, 0

    def _forget(self, engine) -> None:
        engine.reset()
        self._trends = [[] for _ in self.tallies]
        self._seconds = 0.0
        self._eigenvalue, self._neutrons = False, 0

    # Fixed source ----------------------------------------------------------

    def _native_source(self):
        if self.source is None:
            msg = "the simulation has no source"
            raise ValueError(msg)
        return self.source._build(self._groups)

    def _check_direct_flux(self) -> None:
        ordinary = [
            t for t in self.tallies if t.kind == "point" and not t.collided_only
        ]
        if ordinary and self.source is not None and self.source.misses_detectors:
            msg = (
                "point detectors cannot count the direct flux of cone sources, broad "
                "beams and particles with given directions; use "
                "Tally.detector(..., collided_only=True) and add it yourself"
            )
            raise ValueError(msg)

    def run(
        self,
        histories: int | None = None,
        *,
        relative_error: float | None = None,
        tally: Tally | None = None,
        max_histories: int = 10**9,
        max_seconds: float = math.inf,
    ) -> Result:
        """Run ``histories`` more histories, or as many as a precision needs.

        With ``relative_error`` the run continues until the total of ``tally`` (by
        default the first) is that precise and its variance of variance is below
        0.1, or a limit is reached. Calling ``run`` again adds to the results:
        two runs of 1000 histories give exactly the result of one of 2000. (Other
        numbers than multiples of 200 change it by rounding errors.) The results of an
        interrupted run remain valid and can be continued as well. After a criticality
        calculation, ``run`` starts afresh.
        """
        engine = self._ready()
        source = self._native_source()
        self._check_direct_flux()
        if (histories is None) == (relative_error is None):
            msg = "give either histories or relative_error"
            raise ValueError(msg)
        if histories is not None:
            histories = _checks.count(histories, "histories")
        else:
            _checks.positive(relative_error, "relative error")
            if not self.tallies:
                msg = "relative_error needs a tally"
                raise ValueError(msg)
        max_histories = _checks.count(max_histories, "max_histories")
        if not max_seconds > 0:
            msg = "max_seconds must be positive"
            raise ValueError(msg)
        if self._eigenvalue:
            self._forget(engine)
        watched = self.tallies.index(tally) if tally is not None else 0
        start, done = time.monotonic(), 0
        limit = histories if histories is not None else max_histories
        # equal steps of a fixed-size run show its trends; an open-ended run grows
        step = max(_CHUNK, _chunks(limit / 20)) if histories is not None else _CHUNK
        while done == 0 or (done < limit and time.monotonic() - start < max_seconds):
            n = min(step, limit - done)
            before, begun = engine.samples, time.monotonic()
            try:
                engine.run(source, n, before, 0)
            finally:  # an interrupted run keeps what was finished
                self._seconds += time.monotonic() - begun
                if engine.samples > before:
                    self._update_trends(engine)
            done += n
            self._check_lost(engine)
            if relative_error is not None:
                samples, _, error, vov, _ = self._trends[watched][-1]
                if error <= relative_error and vov < 0.1 and done >= 10 * _CHUNK:
                    break
                # the last half of the run has to have steps enough to show its trends
                step = _chunks(samples / 10)
                if math.isfinite(error) and error > 0:
                    needed = samples * (error / relative_error) ** 2 - samples
                    step = min(max(step, _chunks(needed / 2)), _chunks(samples / 6))
        return self._result(engine)

    def _update_trends(self, engine) -> None:
        for i, trend in enumerate(self._trends):
            moments = np.array(engine.total_moments(i))
            n = engine.samples
            mean = moments[0] / n
            variance = max(moments[1] / n - mean**2, 0) / max(n - 1, 1)
            error = math.sqrt(variance) / abs(mean) if mean else math.inf
            vov = float(variance_of_variance(moments, n))
            fom = 0.0
            if 0 < error < math.inf and self._seconds > 0:
                fom = 1 / (error**2 * self._seconds)
            trend.append((n, mean, error, vov, fom))

    def _check_lost(self, engine) -> None:
        counters = engine.counters()
        if counters["lost"] > max(10, 1e-5 * engine.samples):
            msg = f"{counters['lost']} particles were lost: {counters['lost_message']}"
            raise RuntimeError(msg)
        if counters["truncated"]:
            msg = "a history exceeded the limit of events; particles may be trapped"
            raise RuntimeError(msg)

    def _tally_results(self, engine, correlations=None) -> list[TallyResult]:
        return [
            TallyResult(
                t,
                engine.moments(i),
                engine.total_moments(i),
                engine.largest_scores(i),
                engine.samples,
                list(self._trends[i]),
                correlations[i] if correlations else None,
            )
            for i, t in enumerate(self.tallies)
        ]

    def _result(self, engine) -> Result:
        counters = engine.counters()
        if counters["lost"]:
            warnings.warn(
                f"{counters['lost']} particles were lost: {counters['lost_message']}",
                stacklevel=3,
            )
        return Result(
            self._tally_results(engine), engine.samples, self._seconds, counters
        )

    def crossings(self) -> np.ndarray:
        """Particles recorded at the ``record`` surfaces, as a structured array.

        ``repeat`` marks records of the same crossing as the one before, by another
        surface at the same place.
        """
        dropped = self.engine.counters()["dropped"]
        if dropped:
            warnings.warn(
                f"{dropped} crossings were not recorded, because the list was full: "
                "raise max_records",
                stacklevel=2,
            )
        raw = self.engine.crossings()
        out = np.zeros(
            len(raw),
            dtype=[
                ("position", float, 3),
                ("direction", float, 3),
                ("energy", float),
                ("weight", float),
                ("surface", int),
                ("history", np.int64),
                ("repeat", bool),
            ],
        )
        out["position"], out["direction"] = raw[:, :3], raw[:, 3:6]
        out["energy"], out["weight"] = raw[:, 6], raw[:, 7]
        back = {self._surface_index[id(s)]: i for i, s in enumerate(self.record)}
        out["surface"] = [back[int(s)] for s in raw[:, 8]]
        out["history"], out["repeat"] = raw[:, 9].astype(np.int64), raw[:, 10] != 0
        return out

    # Checkpoints -----------------------------------------------------------

    def save(self, path: str | os.PathLike) -> None:
        """Write the accumulated results, to be continued with :meth:`load`.

        Weight windows and recorded crossings are included.
        """
        engine = self.engine
        if self._eigenvalue:
            msg = "criticality calculations cannot be continued"
            raise RuntimeError(msg)
        arrays = {
            "samples": engine.samples,
            "seconds": self._seconds,
            "seed": self.seed,
            "tallies": len(self.tallies),
            "counters": json.dumps(engine.counters()),
            "problem": self._built,
            "crossings": engine.crossings(),
        }
        w = self.weight_windows
        if w is not None:
            arrays["window_mesh"] = np.array([w.mesh.lower, w.mesh.upper, w.mesh.shape])
            arrays["window_energy"], arrays["window_bounds"] = w.energy, w.bounds
            ratios = (w.upper_ratio, w.survival_ratio, w.max_split)
            arrays["window_ratios"] = np.array(ratios)
        for i in range(len(self.tallies)):
            arrays[f"moments_{i}"] = engine.moments(i)
            arrays[f"total_{i}"] = engine.total_moments(i)
            arrays[f"largest_{i}"] = engine.largest_scores(i)
            arrays[f"trend_{i}"] = np.array(self._trends[i]).reshape(-1, 5)
        with open(path, "wb") as file:
            np.savez_compressed(file, **arrays)

    def load(self, path: str | os.PathLike) -> None:
        """Continue from a checkpoint of the same problem, with its weight windows.

        The next run starts with the history after the last one of the checkpoint,
        so the final result equals that of an uninterrupted run. The nuclear data are
        not compared: they have to be the same.
        """
        self._ready()
        engine = self.engine
        with np.load(path, allow_pickle=False) as file:
            if int(file["tallies"]) != len(self.tallies):
                msg = "the checkpoint belongs to a different problem"
                raise ValueError(msg)
            if int(file["seed"]) != self.seed:
                msg = "the checkpoint was made with a different seed"
                raise ValueError(msg)
            if str(file["problem"]) != self._built:
                msg = (
                    "the checkpoint belongs to a different problem: cells, tallies, "
                    "source or options differ"
                )
                raise ValueError(msg)
            self._forget(engine)
            self.weight_windows = None
            if "window_mesh" in file:
                lower, upper, shape = file["window_mesh"]
                upper_ratio, survival_ratio, max_split = file["window_ratios"].tolist()
                self.weight_windows = WeightWindows(
                    Mesh(lower, upper, shape),
                    file["window_bounds"],
                    file["window_energy"],
                    upper_ratio=upper_ratio,
                    survival_ratio=survival_ratio,
                    max_split=max_split,
                    particle=self.particle,
                )
            self._set_windows(engine)
            engine.load_crossings(file["crossings"])
            n = range(len(self.tallies))
            engine.load(
                int(file["samples"]),
                [file[f"moments_{i}"] for i in n],
                [file[f"total_{i}"].tolist() for i in n],
                [file[f"largest_{i}"].tolist() for i in n],
            )
            self._trends = [[tuple(row) for row in file[f"trend_{i}"]] for i in n]
            self._seconds = float(file["seconds"])
            engine.set_counters(**json.loads(str(file["counters"])))

    # Automatic variance reduction -------------------------------------------

    def optimize(
        self,
        tally: Tally,
        mesh: Mesh,
        *,
        energy: Sequence[float] | None = None,
        histories: int = 20_000,
        iterations: int = 20,
        verbose: bool = False,
    ) -> WeightWindows:
        """Generate weight windows that favour the particles that matter to ``tally``.

        Short runs estimate the importance of every bin of ``mesh`` (and of the
        ``energy`` groups): the expected score of a particle there. While the tally
        is out of reach, windows that spread the particles evenly push them towards
        it. The windows are then used by :meth:`run`. They change the precision, not
        the expected result, and use random numbers of their own.
        """
        index = self.tallies.index(tally)
        histories = max(_CHUNK, _chunks(_checks.count(histories, "histories")))
        iterations = _checks.count(iterations, "iterations")
        engine = self._ready()
        if self._eigenvalue:
            self._forget(engine)
        source = self._native_source()
        self._check_direct_flux()
        if engine.samples:
            msg = "optimize before running, or call reset() first"
            raise RuntimeError(msg)
        energy = [] if energy is None else [float(e) for e in energy]
        shape = (len(energy) - 1 if energy else 1, *mesh.shape)
        settled = 0
        try:
            for i in range(iterations):
                engine.reset()
                engine.set_generator(
                    mesh.lower, mesh.spacing, mesh.shape, energy, index
                )
                engine.run(source, histories, 0, _GENERATOR_STAGE + i)
                self._check_lost(engine)
                weight, score = (s.reshape(shape) for s in engine.generator_sums())
                if not weight.any():
                    msg = "no particle entered the mesh; it has to cover the problem"
                    raise ValueError(msg)
                total = np.array(engine.total_moments(index))
                # windows are relative to the weight that a source particle has
                started = engine.counters()["source_weight"]
                # effective number of independent contributions to the target
                contributions = total[0] ** 2 / total[1] if total[1] > 0 else 0.0
                if verbose:
                    print(  # noqa: T201
                        f"iteration {i}: {contributions:.1f} effective contributions"
                    )
                adjoint = contributions >= 10
                if adjoint and not score.any():
                    msg = "the mesh misses the particles that contribute to the tally"
                    raise ValueError(msg)
                bounds = (
                    _adjoint_windows(weight, score, total[0] / started)
                    if adjoint
                    else _uniform_windows(weight / started)
                )
                self.weight_windows = WeightWindows(
                    mesh, bounds, energy, particle=self.particle
                )
                self._set_windows(engine)
                settled += adjoint
                if settled >= 3:
                    break
        finally:
            engine.clear_generator()
            engine.reset()
        if not settled:
            warnings.warn(
                "no particles reached the tally; use more iterations or histories, "
                "or a finer mesh",
                stacklevel=2,
            )
        return self.weight_windows

    # Criticality -------------------------------------------------------------

    def criticality(
        self,
        histories: int = 10_000,
        *,
        inactive: int = 50,
        active: int = 200,
        k_guess: float = 1.0,
        entropy_shape: Sequence[int] = (8, 8, 8),
    ) -> CriticalityResult:
        """Multiplication factor by power iteration on the fission source.

        ``source`` is the initial guess of the fission source. ``inactive`` cycles
        let it converge, then ``active`` cycles are averaged. Tallies are per source
        neutron of a cycle and use the active cycles only. The errors of k and of the
        tallies account for the correlation between cycles as far as it shows in
        them: in large, loosely coupled systems run several hundred active cycles.
        """
        if self.particle == "photon":
            msg = "criticality needs neutrons"
            raise ValueError(msg)
        if self.weight_windows is not None:
            msg = "weight windows are not supported in criticality runs"
            raise ValueError(msg)
        if any(t.derivatives for t in self.tallies):
            msg = (
                "derivatives would neglect the change of the fission source; they "
                "are not supported in criticality runs"
            )
            raise ValueError(msg)
        if any(t.collided_only for t in self.tallies):
            msg = "in criticality calculations every neutron is a source particle, so "
            msg += "that detectors with collided_only=True would miss most of the flux"
            raise ValueError(msg)
        histories = _checks.count(histories, "histories", 100)
        active = _checks.count(active, "active", 10)
        inactive = _checks.count(inactive, "inactive", 0)
        k_guess = _checks.positive(k_guess, "initial guess of k")
        engine = self._ready()
        self._forget(engine)
        self._eigenvalue = True
        series = [
            _Series(int(np.prod(t.shape, dtype=int)), active) for t in self.tallies
        ]
        source = self._native_source()
        rng = np.random.default_rng([self.seed, 0x6B])
        k, estimates, entropy = float(k_guess), [], []
        lower = upper = None
        start = time.monotonic()
        for cycle in range(inactive + active):
            collision, track, sites = engine.run_cycle(
                source,
                histories,
                cycle + 1,
                k,
                cycle >= inactive,
                max(cycle - inactive, 0) * histories,
            )
            # crossings of several cycles count as different histories
            self._neutrons = max(cycle + 1 - inactive, 0) * histories
            self._check_lost(engine)
            if len(sites) == 0:
                msg = (
                    "the fission source died out; there is too little fissile "
                    "material or the initial source misses it"
                )
                raise RuntimeError(msg)
            estimates.append((collision, track))
            if cycle >= inactive:
                for i, s in enumerate(series):
                    s.add(engine.cycle_scores(i))
            if cycle < inactive:
                k = track
            else:
                k = float(np.mean([e[1] for e in estimates[inactive:]]))
            if lower is None:
                lower, upper = sites[:, :3].min(axis=0), sites[:, :3].max(axis=0)
                margin = 0.05 * (upper - lower) + 1e-9
                lower, upper = lower - margin, upper + margin
            entropy.append(_entropy(sites, lower, upper, entropy_shape))
            # comb the sites, which are ordered by parent, down to one per history
            comb = (np.arange(histories) + rng.random()) * len(sites) / histories
            chosen = sites[np.minimum(comb.astype(int), len(sites) - 1)]
            source = _transport.Source()
            source.particles(chosen[:, :3].ravel(), [], chosen[:, 3], [])
            source.isotropic()
            source.finalize()
        self._seconds = time.monotonic() - start
        cycles, entropy = np.array(estimates), np.array(entropy)
        mean, naive, corrected = _combine(cycles[inactive:])
        converged = _entropy_settled(entropy, inactive)
        if not converged:
            warnings.warn(
                "the fission source was still changing after the inactive cycles; "
                "use more of them",
                stacklevel=2,
            )
        return CriticalityResult(
            Estimate(mean, corrected),
            naive,
            cycles,
            entropy,
            inactive,
            converged,
            tallies=self._tally_results(engine, [s.correlation() for s in series]),
            histories=histories * active,
            seconds=self._seconds,
            counters=engine.counters(),
        )

    # Geometry checks ---------------------------------------------------------

    def check_geometry(self, lower, upper, points: int = 10_000) -> None:
        """Raise an error if random points of a box lie in several cells.

        Also estimates nothing about gaps: those surface as lost particles.
        """
        engine = self.engine
        if self._changed():  # check what the user sees now, but keep all results
            other = copy.copy(self)
            other.reset()
            engine = other.engine
        rng = np.random.default_rng(self.seed)
        lower, upper = np.asarray(lower, float), np.asarray(upper, float)
        for r in lower + rng.random((points, 3)) * (upper - lower):
            found = engine.containing_cells(tuple(r))
            if len(found) > 1:
                names = ", ".join(repr(self.cells[i]) for i in found)
                msg = f"cells overlap at {tuple(r)}: {names}"
                raise ValueError(msg)


def _element_of(parameter: Parameter) -> str:
    """Photon data are per element: a nuclide will do if it is all there is of one."""
    name, material = parameter.nuclide, parameter.material
    symbol, number = split_name(name)
    same = [n for n in material.atom_densities if split_name(n)[0] == symbol]
    if number is not None and same != [name]:
        msg = f"{parameter!r}: photon data are given by element; " + (
            f"use nuclide='{symbol}'" if same else f"there is no {name} in it"
        )
        raise ValueError(msg)
    return symbol


def _digest(value) -> str:
    """Hash of nested containers, arrays and objects by content. Shared objects count
    as such: exchanging one for an equal copy in one place changes the result."""
    state, seen, kept = hashlib.sha256(), {}, []

    def feed(x) -> None:
        if isinstance(x, np.generic):
            x = x.item()  # its repr depends on the version of NumPy
        if x is None or isinstance(x, (bool, int, float, str, bytes)):
            state.update(f"{type(x).__name__}:{x!r};".encode())
            return
        if isinstance(x, (tuple, list)):
            state.update(f"[{len(x)};".encode())
            for item in x:
                feed(item)
            return
        if isinstance(x, np.ndarray):
            state.update(f"{x.dtype.str}{x.shape};".encode())
            state.update(np.ascontiguousarray(x).tobytes())
            return
        if id(x) in seen:
            state.update(f"@{seen[id(x)]};".encode())
            return
        seen[id(x)] = len(seen)
        kept.append(x)
        items = x if isinstance(x, dict) else vars(x)
        state.update(f"{type(x).__name__}{{{len(items)};".encode())
        for key in items:
            if key not in ("name", "volume"):
                feed(key)
                feed(items[key])

    feed(value)
    return state.hexdigest()


def _chunks(n: float) -> int:
    return max(1, math.ceil(n / _CHUNK)) * _CHUNK


def _entropy(sites, lower, upper, shape) -> float:
    counts, _ = np.histogramdd(
        np.clip(sites[:, :3], lower, upper), bins=shape, range=list(zip(lower, upper))
    )
    p = counts[counts > 0] / counts.sum()
    return float(-(p * np.log2(p)).sum())


def _entropy_settled(entropy: np.ndarray, inactive: int) -> bool:
    """Whether the first active cycles look like the rest of them."""
    active = entropy[inactive:]
    n = len(active)
    head, tail = active[: max(n // 5, 2)], active[n // 2 :]
    spread = tail.std(ddof=1) * math.sqrt(1 / len(head) + 1 / len(tail))
    # neighbouring cycles resemble each other, hence the generous limit
    return bool(abs(head.mean() - tail.mean()) < 6 * spread + 1e-12)


def _combine(cycles: np.ndarray) -> tuple[float, float, float]:
    """Minimum variance combination of two correlated estimates per cycle.

    Returns the mean, its standard deviation for independent cycles, and one that
    accounts for the correlation between cycles.
    """
    covariance = np.cov(cycles.T)
    spread = covariance[0, 0] + covariance[1, 1] - 2 * covariance[0, 1]
    f = 0.5
    if spread > 1e-30:
        f = (covariance[1, 1] - covariance[0, 1]) / spread
    # a weight outside [0, 1] exploits noise in the estimated covariance
    f = min(max(f, 0.0), 1.0)
    x = f * cycles[:, 0] + (1 - f) * cycles[:, 1]
    n = len(x)
    naive = x.std(ddof=1) / math.sqrt(n)
    factor = float(_correlation_factor(x[:, None])[0])
    return float(x.mean()), naive, naive * factor


def _correlation_factor(x: np.ndarray) -> np.ndarray:
    """How much larger the error of the mean of each column of ``x`` is than it would
    be if the rows were independent, from their autocorrelation."""
    n = len(x)
    d = x - x.mean(axis=0)
    variance = (d * d).mean(axis=0)
    inflation, going = np.ones(x.shape[1]), variance > 0
    scale = np.where(going, n * variance, 1.0)
    for lag in range(1, n // 4):
        rho = (d[:-lag] * d[lag:]).sum(axis=0) / scale
        # beyond the first value that is not positive there is only noise
        going = going & (rho > 0)
        if not going.any():
            break
        inflation += np.where(going, 2 * (1 - lag / n) * rho, 0.0)
    return np.sqrt(inflation)


class _Series:
    """Scores of a tally in every active cycle, or in groups of cycles if there are
    many bins."""

    def __init__(self, bins: int, cycles: int):
        self.rows = max(20, min(cycles, _MAX_SERIES // max(bins, 1)))
        self.batch = math.ceil(cycles / self.rows)
        self.rows = cycles // self.batch
        self.scores, self.cycles = np.zeros((self.rows, bins)), 0
        self.sums, self.squares = np.zeros((2, bins if self.batch > 1 else 0))
        self.totals: list[float] = []

    def add(self, scores: np.ndarray) -> None:
        row = self.cycles // self.batch
        self.cycles += 1
        if row < self.rows:
            self.scores[row] += scores
        if self.batch > 1:
            self.sums += scores
            self.squares += scores**2
        self.totals.append(float(scores.sum()))

    def correlation(self) -> tuple[np.ndarray, float]:
        bins = _correlation_factor(self.scores)
        if self.batch > 1:  # the correlation of the cycles within a group
            variance = self.squares / self.cycles - (self.sums / self.cycles) ** 2
            single = np.maximum(variance, 0) * self.batch
            grouped = self.scores.var(axis=0)
            ratio = np.divide(grouped, single, np.ones_like(single), where=single > 0)
            bins *= np.sqrt(np.maximum(ratio, 1))
        total = _correlation_factor(np.array(self.totals)[:, None])
        return bins, float(total[0])


def _uniform_windows(weight: np.ndarray) -> np.ndarray:
    """Windows proportional to the particle density, to even out the population.

    They are extrapolated up to two decades beyond the bins reached so far, so that
    the few particles that get there multiply instead of dying out.
    """
    log_w = np.full_like(weight, np.nan)
    np.log(weight / weight.max(), out=log_w, where=weight > 0)
    drops = [np.abs(np.diff(log_w, axis=axis)).ravel() for axis in (1, 2, 3)]
    drops = np.concatenate(drops)
    drops = drops[np.isfinite(drops)]
    drop = max(float(np.median(drops)), 1e-3) if len(drops) else 1.0
    filled = _fill(log_w, drop=drop, limit=max(1, int(math.log(100) / drop)))
    return np.where(np.isfinite(filled), np.exp(filled), 0.0) / 3


def _adjoint_windows(
    weight: np.ndarray, score: np.ndarray, mean_score: float
) -> np.ndarray:
    """Windows inversely proportional to the importance (expected score per weight)."""

    def log_importance(score, weight):
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(score > 0, np.log(score / weight), np.nan)

    # Some energies hardly contribute far from the tally. Their importance follows
    # that of all energies together, by the ratio found where both are known.
    overall = _fill(
        log_importance(score.sum(axis=0, keepdims=True), weight.sum(axis=0)[None])
    )
    log_i = overall + _fill(log_importance(score, weight) - overall)
    # a source particle has importance mean_score and should be born at weight 1
    centre = np.exp(math.log(mean_score) - log_i)
    return np.minimum(centre, 1e6) / 3


def _fill(
    values: np.ndarray, drop: float = 0.0, limit: int | None = None
) -> np.ndarray:
    """Fill NaNs from their neighbours in space, then from other energy groups.

    Every layer of bins away from the known ones is lower by ``drop``; at most
    ``limit`` layers are filled.
    """
    values = values.copy()
    known = ~np.isnan(values)
    if not known.any():
        return values
    full = np.flatnonzero(known.any(axis=(1, 2, 3)))
    layer = 0
    while limit is None or layer < limit:
        layer += 1
        total, count = np.zeros_like(values), np.zeros_like(values)
        filled = np.where(known, values, 0.0)
        for axis in (1, 2, 3):
            for forward in (True, False):
                _shift_add(total, filled, axis, forward)
                _shift_add(count, known.astype(float), axis, forward)
        update = ~known & (count > 0)
        if not update.any():
            break
        values[update] = total[update] / count[update] - drop
        known |= update
    for g in range(len(values)):
        if g not in full:
            values[g] = values[full[np.argmin(np.abs(full - g))]]
    return values


def _shift_add(out: np.ndarray, source: np.ndarray, axis: int, forward: bool) -> None:
    a = [slice(None)] * out.ndim
    b = [slice(None)] * out.ndim
    a[axis], b[axis] = slice(1, None), slice(None, -1)
    if not forward:
        a, b = b, a
    out[tuple(a)] += source[tuple(b)]
