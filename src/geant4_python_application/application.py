from __future__ import annotations

import importlib.util
import multiprocessing
import operator
import os
import re
import threading
import warnings
from collections import namedtuple
from pathlib import Path

import awkward as ak
import numpy as np

import geant4_python_application
import geant4_python_application.events
from geant4_python_application._geant4_application import (
    Application as Geant4Application,
)

Message = namedtuple("Message", ["target", "method", "args", "kwargs"])

# "event", "userflags" and "polarization" come from files and are not simulated
_primary_fields = {
    "particle",
    "pdg",
    "energy",
    "position",
    "direction",
    "time",
    "weight",
    "event",
    "userflags",
    "polarization",
}

_default_event_fields = {
    "run",
    "id",
    "primaries",
    "track_id",
    "track_parent_id",
    "track_initial_energy",
    "track_initial_time",
    "track_initial_position",
    "track_particle",
    "track_creator_process",
    "step_energy",
    "step_time",
    "step_process",
    "step_volume",
    "step_position",
}


_package_dir = Path(__file__).parent
# Written into wheels whose Qt-linked libraries were repointed at the Qt shipped
# in the PyQt5-Qt5 package (see tools/relink_qt_wheel.py).
_PIP_QT_MARKER = _package_dir / "_qt_from_pyqt5_qt5"
_PIP_QT_DIR = _package_dir.parent / "PyQt5" / "Qt5"


def _visualization_problem() -> str | None:
    """Why the Qt viewer can't be opened, or None if it can. Never loads Qt."""
    if importlib.util.find_spec("geant4_python_application._geant4_vis") is None:
        return (
            "This installation was built without the Qt viewer. Reinstall from "
            "source with -Ccmake.define.GEANT4_PYTHON_APPLICATION_VISUALIZATION=ON "
            "using a Geant4 built with Qt and OpenGL."
        )
    if _PIP_QT_MARKER.exists() and not (_PIP_QT_DIR / "lib").is_dir():
        return (
            "The Qt viewer needs Qt from the 'gui' extra: "
            "pip install 'geant4_python_application[gui]'"
        )
    return None


def _visualize(app, commands: list[str]) -> None:
    """Runs in the Geant4 child process, which then owns the Qt event loop."""
    problem = _visualization_problem()
    if problem is not None:
        raise RuntimeError(problem)
    # A platform plugin only loads into the exact Qt build it was compiled for,
    # so point Qt at the plugins shipped alongside the Qt libraries in use.
    if _PIP_QT_MARKER.exists():
        os.environ["QT_PLUGIN_PATH"] = str(_PIP_QT_DIR / "plugins")
    from geant4_python_application import _geant4_vis

    if not app.is_initialized():
        app.initialize()
    _geant4_vis.start_visualization(commands)


def _start_application(pipe: multiprocessing.Pipe, environment: dict | None = None):
    # the environment of the caller when it made the application, also with start
    # methods that do not copy it
    if environment is not None:
        os.environ.clear()
        os.environ.update(environment)
    app = Geant4Application()
    app.set_event_fields(_default_event_fields)
    while True:
        counter = None
        try:
            message_with_counter = pipe.recv()
            if message_with_counter is None:
                break

            counter, message = message_with_counter
            if message.target == "" and message.method == "visualize":
                # Handled here so the Qt viewer module is only ever imported in
                # this process, and only when a viewer is actually requested.
                _visualize(app, *message.args, **message.kwargs)
                pipe.send((counter, None))
                continue
            target = app
            target_list = message.target.split(".")
            target_list = [element for element in target_list if element]
            for target_name in target_list:
                if not hasattr(target, target_name):
                    raise ValueError(f"{target} has no attribute {target_name}")
                target = getattr(target, target_name)

            method = message.method
            # verify that the method exists on app
            if not hasattr(target, method):
                raise ValueError(f"Unknown method: {method}")

            result = getattr(target, method)(*message.args, **message.kwargs)
            pipe.send((counter, result))
        except KeyboardInterrupt:
            pass
        except EOFError or BrokenPipeError:
            break
        except Exception as e:
            if counter is not None:
                pipe.send((counter, e))


class Application:
    def __init__(
        self,
        n_threads: int = 0,
        gdml: str = None,
        physics: str = "custom",
        seed: int = 0,
        *,
        optical: bool = False,
    ):
        geant4_python_application.install_datasets(show_progress=True)

        self._pipe, child_pipe = multiprocessing.Pipe()
        self._process = multiprocessing.Process(
            target=_start_application,
            args=(child_pipe, dict(os.environ)),
            daemon=True,
        )
        self._message_counter = 0
        self._lock = threading.Lock()

        self._seed = seed
        self._detector = geant4_python_application.Detector(self)
        self._generator = geant4_python_application.Generator(self)
        self._tallies = geant4_python_application.Tallies(self)
        self._decay_limit = None  # years, if it was set
        self._n_threads = n_threads
        self._gdml = gdml
        self._physics = physics
        self._optical = optical

    def start(self, setup: bool = True, initialize: bool = False) -> Application:
        if self._process.is_alive():
            raise RuntimeError("Application is already running")
        self._process.start()

        if setup:
            self.seed = self._seed
            self.setup_manager(self._n_threads)
            self.setup_physics(self._physics, optical=self._optical)

            if self._gdml is not None:
                self.setup_detector(self._gdml)
                self.setup_action()

        if initialize:
            if not setup:
                raise ValueError("Cannot initialize without setup")
            self.initialize()

        return self

    def stop(self):
        if not self._process.is_alive():
            return
        try:
            self._pipe.send(None)
            self._pipe.close()
            self._process.join()
        except (EOFError, BrokenPipeError):
            pass

    def __enter__(self) -> Application:
        return self.start()

    def __exit__(self, exc_type, exc_value, traceback):
        self.stop()

    def _send(self, counter: int, message: Message):
        self._pipe.send((counter, message))

    def _recv(self):
        return self._pipe.recv()

    def _send_and_recv(self, message: Message):
        if self._process is None or not self._process.is_alive():
            raise RuntimeError("Application is not running")
        with self._lock:
            try:
                self._send(self._message_counter, message)
                counter, response = self._recv()
                if counter != self._message_counter:
                    raise RuntimeError("Message counter mismatch")
                self._message_counter += 1
            except (EOFError, BrokenPipeError):
                raise RuntimeError("Application process died. Recreate the application")
            if isinstance(response, Exception):
                raise response
            return response

    def _call(self, target: str, method: str, *args):
        return self._send_and_recv(Message(target, method, args, {}))

    def setup_manager(self, n_threads: int = 0) -> Application:
        self._send_and_recv(Message("", "setup_manager", (n_threads,), {}))
        return self

    def setup_physics(
        self, physics_list: str = "custom", *, optical: bool = False
    ) -> Application:
        self._send_and_recv(Message("", "setup_physics", (physics_list, optical), {}))
        return self

    @staticmethod
    def available_physics_lists() -> list[str]:
        return list(Geant4Application.available_physics_lists())

    @staticmethod
    def available_extra_physics() -> list[str]:
        """Extra G4VPhysicsConstructor names usable with add_physics (incl. DNA)."""
        return list(Geant4Application.available_extra_physics())

    def add_physics(self, constructor_name: str) -> Application:
        """Register an extra physics constructor (e.g. DNA, optical, EM extra).

        Must be called after setup_physics and before initialize/run.
        Example: app.add_physics("G4EmDNAPhysics_option2")
        """
        self._send_and_recv(Message("", "add_physics", (constructor_name,), {}))
        return self

    def setup_detector(self, gdml: str) -> Application:
        self._send_and_recv(Message("", "setup_detector", (gdml,), {}))
        return self

    def setup_action(self) -> Application:
        self._send_and_recv(Message("", "setup_action", (), {}))
        return self

    def set_event_fields(self, fields: set[str]) -> Application:
        self._send_and_recv(Message("", "set_event_fields", (fields,), {}))
        return self

    def get_event_fields(self) -> set[str]:
        return self._send_and_recv(Message("", "get_event_fields", (), {}))

    def get_event_fields_complete(self) -> set[str]:
        return self._send_and_recv(Message("", "get_event_fields_complete", (), {}))

    def set_weight_windows(self, windows, particle: str | None = None) -> Application:
        """Make runs concentrate on the particles that matter, with weight windows.

        Particles are split where they are important and thinned out where they are not.
        Their weights make up for it, so means stay right while particles get through
        shields that hardly any would pass otherwise. All secondaries, such as
        electrons, inherit the weight.

        ``windows`` are those that ``transport.Simulation.optimize`` returns, or a
        dictionary of them by ``particle``. By default they are for the particle that they
        were made with. Windows made by hand, as ``transport.WeightWindows``, can be for
        any particle, such as ``"e-"``. ``None`` switches them off. Set them for the first
        time before the first run; only photons, neutrons and the particles that have
        windows then can get others later.

        Every step and track then has a ``weight``, which ``Scoring`` and
        ``energy_in_volume`` include. Averages over events are meaningful, but spectra
        of the energy per event are not: the copies of a particle, which stand for
        different events, pile up in one. Use ``tallies.pulse_height`` for spectra.

        Weights never rise above 1, whatever the windows say, so that no result hangs on
        a few heavy particles. Results that the windows were not made for are right as
        well, but can converge more slowly than without windows, such as the energy that
        stays in the shield.

        Mind the neutrons: the default physics list and most others, but not those with
        ``HP`` and ``Shielding``, remove neutrons older than 10 us. They only look at the
        start of a step, and windows make steps shorter. Where slow neutrons matter with
        such a list, lift the limit with and without windows, after ``initialize``:
        ``command("/physics_engine/neutron/timeLimit 10 s")``.
        """
        if not isinstance(windows, dict):
            windows = {particle: windows}
        names = {"photon": "gamma", "neutron": "neutron"}
        native = {}
        for name, w in windows.items():
            if w is None:
                continue
            if not hasattr(w, "mesh"):
                message = f"expected weight windows, not {type(w).__name__}"
                raise TypeError(message)
            made_for = names.get(w.particle)
            if name in {"gamma", "neutron"} and made_for not in {None, name}:
                message = f"these windows were made for {w.particle}s, not for '{name}'"
                raise ValueError(message)
            native[name or made_for or "gamma"] = (
                [10 * x for x in w.mesh.lower],  # cm to mm
                [10 * x for x in w.mesh.spacing],
                list(w.mesh.shape),
                [1e-6 * e for e in w.energy],  # eV to MeV
                # survivors of roulette then weigh 1 at most
                w.bounds.clip(max=1 / w.survival_ratio).ravel().tolist(),
                float(w.upper_ratio),
                float(w.survival_ratio),
                int(w.max_split),
            )
        self._send_and_recv(Message("", "set_weight_windows", (native,), {}))
        return self

    def set_importances(
        self,
        importances: dict[str, float] | None,
        particles=("gamma",),
        *,
        daughters: bool = True,
    ) -> Application:
        """Split particles that enter important volumes, without changing the averages.

        ``importances`` maps the names of physical or logical volumes to numbers. Particles
        start with importance 1. One that enters a volume with importance 4 becomes four
        with a quarter of the weight each, and if they come to a volume with importance 1
        again, three out of four are removed. Volumes without an importance, such as the
        air between two shields, leave particles as they are. ``daughters`` applies it to
        everything inside of the volumes as well. ``particles`` are the kinds that are
        split, for example ``("gamma", "neutron", "e-")``. Their secondaries inherit the
        weight.

        For a thick shield, cut it into slices and let the importance grow by about a
        factor of 2 for each slice that lets half of the particles through, beginning with
        1 for the first slice. Set the
        importances for the first time before the first run; their values can change later.
        For weights and spectra see ``set_weight_windows``.
        """
        importances = dict(importances or {})
        particles = {particles} if isinstance(particles, str) else set(particles)
        for name, value in importances.items():
            if not 0 < value < float("inf"):
                message = f"the importance of '{name}' must be positive, not {value}"
                raise ValueError(message)
        if importances and not particles:
            message = "importances need at least one kind of particle"
            raise ValueError(message)
        entries = [(name, float(v), daughters) for name, v in importances.items()]
        self._call("", "set_importances", entries, particles)
        return self

    def set_process_biasing(self, *biasing: dict) -> Application:
        """Make rare processes more frequent, without changing the averages.

        Each argument is a dictionary with ``particle``, ``process`` and ``factor`` (at
        least 1), and optionally ``volumes``, a list of names, to do it only there and in
        everything inside. For example, 100 times as many photonuclear reactions in lead:
        ``{"particle": "gamma", "process": "photonNuclear", "factor": 100, "volumes":
        ["lead"]}``.

        At each of these interactions, a part 1/factor of the particle interacts, and the
        rest flies on with the remaining weight as if nothing had happened. So an event
        contains several alternatives, and only averages over events are meaningful, not
        spectra of the energy per event. Only processes without an effect along the way
        can be biased: nuclear reactions, all interactions of photons, and optical
        absorption and scattering. Processes that act on every step are refused.

        Call this once, after ``setup_physics`` and before the first run.
        """
        entries = []
        for item in biasing:
            unknown = set(item) - {"particle", "process", "factor", "volumes"}
            if unknown or not {"particle", "process", "factor"} <= set(item):
                message = "each biasing needs particle, process and factor, and can have volumes"
                raise ValueError(message)
            factor, volumes = float(item["factor"]), item.get("volumes")
            if not 1 <= factor < float("inf"):
                message = f"the factor must be at least 1, not {factor}"
                raise ValueError(message)
            volumes = [volumes] if isinstance(volumes, str) else volumes
            if volumes is not None and len(volumes) == 0:
                message = "volumes must not be empty; leave it out for all volumes"
                raise ValueError(message)
            entries.append(
                (
                    item["particle"],
                    item["process"],
                    factor,
                    [(name, factor, True) for name in volumes or []],
                )
            )
        pairs = [entry[:2] for entry in entries]
        if len(set(pairs)) != len(pairs):
            message = "give each process of a particle only once"
            raise ValueError(message)
        self._call("", "set_collision_biasing", entries)
        return self

    def set_cross_sections(self, *tables: dict) -> Application:
        """Use your own cross sections for nuclear reactions.

        Each argument is a dictionary with ``particle``, ``process``, such as
        ``"neutronInelastic"``, ``"nCapture"``, ``"protonInelastic"``, ``"hadElastic"`` or
        ``"photonNuclear"``, and either

        - ``target``, an isotope (``"Co59"``) or a natural element (``"Co"``), with
          ``energies`` in keV and ``values`` in barn, and optionally ``interpolation``,
          ``"linear"`` (the default) or ``"log-log"``. Outside of these energies the cross
          section stays that of the physics list. Or
        - ``factor``, to multiply the cross section for all targets.

        Energies are in keV (ENDF files and ``endf`` have eV), and values are used as
        given, without Doppler broadening. A table for one isotope needs tables for all
        other isotopes of that element in the geometry, over the same energies. Ions
        heavier than alpha share their processes: tables are for the ion that they name,
        but ``factor`` only works for ``"GenericIon"``, which is all of them. For charged
        particles with tables, steps are limited to about 1 % of their range, which
        costs time and still blurs structures narrower than about 1 % of the energy.

        This changes how often a reaction happens. What comes out of it is still up to the
        models of the physics list, and so is the share of the single channels, such as
        (n,p) and (n,2n), of an inelastic cross section.

        Call this once, after ``setup_physics`` and before the first run. Check the result
        with ``cross_sections``.
        """
        from geant4_python_application.cross_sections import parse_target

        entries = []
        for item in tables:
            if (
                item.get("particle") == "neutron"
                and "energies" in item
                and np.max(item["energies"]) > 1e6
            ):
                warnings.warn(
                    "this neutron cross section goes beyond 1 GeV; energies are in "
                    "keV here, and ENDF and endf.read_endf give eV",
                    stacklevel=2,
                )
            allowed = {"particle", "process", "target", "energies", "values"}
            needed = {"particle", "process"} | (
                {"factor"} if "factor" in item else allowed
            )
            unknown = set(item) - needed
            if "factor" not in item:
                unknown -= {"interpolation"}
            if unknown or not needed <= set(item):
                message = (
                    "each cross section needs particle and process, and either factor or "
                    "target, energies and values"
                )
                raise ValueError(message)
            if "factor" in item:
                factor = float(item["factor"])
                if not 0 <= factor < float("inf"):
                    message = f"the factor must not be negative, but is {factor}"
                    raise ValueError(message)
                entries.append(
                    (item["particle"], item["process"], 0, 0, [], [], False, factor)
                )
                continue
            z, a = parse_target(item["target"])
            energies = np.asarray(item["energies"], dtype=float)
            values = np.asarray(item["values"], dtype=float)
            if (
                energies.ndim != 1
                or energies.shape != values.shape
                or len(energies) < 2
                or not np.all(np.diff(energies) > 0)
                or not np.all(np.isfinite(energies))
                or energies[0] < 0
            ):
                message = "energies must be ascending, with one value for each"
                raise ValueError(message)
            if not np.all(np.isfinite(values) & (values >= 0)):
                message = "cross sections must not be negative"
                raise ValueError(message)
            interpolation = item.get("interpolation", "linear")
            if interpolation not in {"linear", "log-log"}:
                message = "interpolation must be 'linear' or 'log-log'"
                raise ValueError(message)
            entries.append(
                (
                    item["particle"],
                    item["process"],
                    z,
                    a,
                    (1e-3 * energies).tolist(),
                    values.tolist(),
                    interpolation == "log-log",
                    1.0,
                )
            )
        self._call("", "set_user_cross_sections", entries)
        return self

    def cross_sections(
        self, particle: str, material: str, energies, *, per_atom: bool = False
    ) -> dict[str, np.ndarray]:
        """Cross sections by process, in 1/cm, for a material of the geometry.

        ``energies`` are in keV. ``per_atom`` gives barn per average atom instead. Includes
        what ``set_cross_sections`` changed. See ``cross_sections.table`` for materials
        that are not in the geometry, and for remarks.
        """
        energies = np.atleast_1d(np.asarray(energies, dtype=float))
        if energies.ndim != 1 or not np.all(energies > 0):
            message = "energies must be positive"
            raise ValueError(message)
        result = self._call(
            "", "get_cross_sections", particle, material, (1e-3 * energies).tolist()
        )
        scale = 1.0
        if per_atom:
            atoms, _ = self._call("", "get_material_densities", material)
            scale = 1e24 / atoms
        return {name: scale * np.array(values) for name, values in result.items()}

    def stopping_powers(
        self, particle: str, material: str, energies
    ) -> dict[str, np.ndarray]:
        """Electronic, nuclear and total stopping power in MeV cm2/g at energies in keV.

        The total includes bremsstrahlung.
        """
        energies = np.atleast_1d(np.asarray(energies, dtype=float))
        if energies.ndim != 1 or not np.all(energies > 0):
            message = "energies must be positive"
            raise ValueError(message)
        result = self._call(
            "", "get_stopping_powers", particle, material, (1e-3 * energies).tolist()
        )
        _, density = self._call("", "get_material_densities", material)
        return {name: np.array(values) / density for name, values in result.items()}

    def reactions(
        self,
        particle: str,
        material: str,
        energy: float,
        *,
        samples: int = 10_000,
        per_atom: bool = False,
    ) -> list:
        """Cross sections of single reaction channels, by sampling; energy in keV.

        In 1/cm, or barn per atom with ``per_atom``. See ``cross_sections.reactions``.
        """
        from geant4_python_application.cross_sections import Channel

        if not energy > 0 or samples < 1:
            message = "energy and samples must be positive"
            raise ValueError(message)
        totals = self.cross_sections(particle, material, [energy], per_atom=per_atom)
        channels = []
        for process, (total,) in totals.items():
            electromagnetic = process in {"phot", "compt", "conv", "Rayl"}
            if electromagnetic or process == "hadElastic" or not total > 0:
                continue
            counts = self._call(
                "",
                "sample_reactions",
                particle,
                process,
                material,
                1e-3 * float(energy),
                int(samples),
            )
            for products, n in counts:
                p = n / samples
                error = total * np.sqrt(p * (1 - p) / samples)
                channels.append(
                    Channel(products, float(total * p), float(error), process)
                )
        return sorted(channels, key=lambda c: -c.cross_section)

    def decay_data(self, nuclides, *, shortest_half_life: float = 1.0) -> dict:
        """Half-lives and decay products of nuclides and all of their descendants.

        Returns ``{nuclide: (half-life in s, {daughter: probability})}`` from the data of
        the installed Geant4, as the functions in ``activation`` want it. Stable nuclides
        have an infinite half-life. Excited levels that live shorter than
        ``shortest_half_life`` (s) are passed through. Emitted alpha particles and nucleons
        are not listed as daughters. Needs a physics list with radioactive decay, such as
        the default one.
        """
        waiting = [nuclides] if isinstance(nuclides, str) else list(nuclides)
        result = {}
        while waiting:
            nuclide = waiting.pop()
            if nuclide in result or nuclide == "fission":
                continue
            half_life, daughters = self._call(
                "", "get_decay", nuclide, float(shortest_half_life)
            )
            result[nuclide] = (half_life, dict(daughters))
            waiting += [daughter for daughter, _ in daughters]
        return result

    def stop_decay_chains(self, longest_half_life: float | None = 1.0) -> Application:
        """Let radioactive nuclei decay once instead of through their whole chain.

        Removes the products of decays that live longer than ``longest_half_life`` (s)
        themselves. Use it when the source already contains all nuclides of a chain with
        their activities, such as that of ``activation.source``, with the same limit there.
        Also lifts the time limit for decays, see ``set_decay_time_limit``. ``None``
        switches it off, which is the default of Geant4.
        """
        if longest_half_life is not None and not longest_half_life > 0:
            message = "longest_half_life must be positive"
            raise ValueError(message)
        self._call(
            "stacking", "set_longest_daughter_half_life", longest_half_life or 0.0
        )
        return self if longest_half_life is None else self.set_decay_time_limit(None)

    def set_decay_time_limit(self, years: float | None) -> Application:
        """Let nuclei decay up to this time after the start of the event.

        By default Geant4 removes nuclei that would decay later than after a year, so a
        source of Co60 or Cs137 emits nearly nothing. ``None`` lifts the limit. Then also
        the products of reactions decay, however long that takes. Times of particles after
        years are only precise to about a microsecond.
        """
        if years is not None and not years > 0:
            message = "years must be positive"
            raise ValueError(message)
        limit = 1e60 if years is None else float(years)
        self.command(f"/process/had/rdm/thresholdForVeryLongDecayTime {limit!r} year")
        self._decay_limit = limit
        return self

    def initialize(self) -> Application:
        self._send_and_recv(Message("", "initialize", (), {}))
        return self

    def _warn_about_ions(self, primaries) -> None:
        """Ions that would silently do nothing."""
        if self._decay_limit is not None or not isinstance(primaries, ak.Array):
            return
        records = (
            primaries["primaries"] if "primaries" in primaries.fields else primaries
        )
        ions = set()
        if "pdg" in records.fields:
            codes = np.unique(ak.to_numpy(ak.flatten(records["pdg"], axis=None)))
            ions = {int(code) for code in codes if code > 1000000000}
        elif "particle" in records.fields:
            names = set(ak.to_list(ak.flatten(records["particle"], axis=None)))
            ions = {name for name in names if re.match(r"[A-Z][a-z]?\d", name)}
        if "energy" in records.fields:
            # moving ions are a beam, not a source
            at_rest = records["energy"] == 0
            if not ak.any(at_rest, axis=None):
                return
        if not ions:
            return
        self._call("", "prepare")
        decays, lazy = self._call("", "get_long_lived", sorted(map(str, ions)))
        if lazy and not decays:
            message = (
                f"{', '.join(lazy)} do not decay, because the physics list has no "
                "radioactive decay; add_physics('G4RadioactiveDecayPhysics')"
            )
            warnings.warn(message, stacklevel=3)
        elif lazy:
            message = (
                f"{', '.join(lazy)} live longer than a year, and Geant4 lets hardly any of "
                "them decay. Call set_decay_time_limit(None) if they should, or "
                "set_decay_time_limit(1) to keep it that way without this warning"
            )
            warnings.warn(message, stacklevel=3)

    def run(self, primaries: int | ak.Array):
        """Simulate a number of events, or one event for each entry of an array.

        The array has records with any of ``particle`` (the name in Geant4, for ions such as
        ``"Co60"``) or ``pdg`` (the code), ``energy`` (keV), ``position`` (cm, with x, y and
        z), ``direction``, ``time`` (us) and ``weight``. What is missing comes from
        ``generator``. Several particles per event go into a field ``primaries`` with a list
        of such records. See ``sources`` to read them from files. Arrays are fired by the
        particle gun, not by the General Particle Source.
        """
        if not isinstance(primaries, ak.Array):
            try:
                primaries = operator.index(primaries)  # also numpy's integers
            except TypeError:
                message = "primaries must be an integer or an awkward array"
                raise TypeError(message) from None
        else:
            records = (
                primaries["primaries"] if "primaries" in primaries.fields else primaries
            )
            unknown = set(records.fields) - _primary_fields
            if unknown:
                message = (
                    f"unknown field(s) of primaries: {', '.join(sorted(unknown))}; "
                    f"known are {', '.join(sorted(_primary_fields))}"
                )
                raise ValueError(message)
        self._warn_about_ions(primaries)
        # "run" returns a list of arrays, one for each thread
        events = self._send_and_recv(Message("", "run", (primaries,), {}))
        self._tallies._stale.clear()
        concatenated_dict = {
            key: ak.concatenate([d[key] for d in events], axis=0)
            for key in events[0].keys()
        }
        # make sure they all have the same length
        for key in concatenated_dict:
            if len(concatenated_dict[key]) != len(
                concatenated_dict[list(concatenated_dict.keys())[0]]
            ):
                raise ValueError(f"Length mismatch for key {key}")

        keys_to_remove = set()
        step_array_dict = {}
        for key in concatenated_dict:
            prefix = "step_"
            if key.startswith(prefix):
                new_key = key[len(prefix) :]
                step_array_dict[new_key] = concatenated_dict[key]
                keys_to_remove.add(key)

        track_array_dict = {}
        for key in concatenated_dict:
            prefix = "track_"
            if key.startswith(prefix):
                new_key = key[len(prefix) :]
                track_array_dict[new_key] = concatenated_dict[key]
                keys_to_remove.add(key)

        events = ak.Array(
            {
                **{
                    key: concatenated_dict[key]
                    for key in [
                        key for key in concatenated_dict if key not in keys_to_remove
                    ]
                },
                **(
                    {
                        "track": ak.Array(
                            {
                                **{
                                    key: track_array_dict[key]
                                    for key in track_array_dict
                                },
                                **(
                                    {
                                        "step": ak.Array(
                                            {
                                                **{
                                                    key: step_array_dict[key]
                                                    for key in step_array_dict
                                                }
                                            },
                                            with_name="Geant4Step",
                                        )
                                    }
                                    if len(step_array_dict) > 0
                                    else {}
                                ),
                            },
                            with_name="Geant4Track",
                        )
                    }
                    if len(track_array_dict) > 0 or len(step_array_dict) > 0
                    else {}
                ),
            },
            with_name="Geant4Event",
        )

        # events = ak.str.to_categorical(events)
        if "id" in events.fields:
            events = events[ak.argsort(events.id)]
        return events

    def run_with_callbacks(
        self,
        primaries: int | ak.Array,
        *,
        on_run=None,
        on_event=None,
        on_track=None,
        on_step=None,
    ):
        """Run then invoke Python callbacks over run/event/track/step records.

        Offline (post-run) layer over the awkward event model:
        on_run(events), on_event(event) per event, on_track(track, event)
        per track, on_step(step, track, event) per step. Returns events.

        Note: events.track is a struct-of-lists per event (see DataModel),
        so tracks/steps are reconstructed via ak.zip per event/track.
        """
        events = self.run(primaries)
        if on_run is not None:
            on_run(events)
        if on_event is None and on_track is None and on_step is None:
            return events
        for ei in range(len(events)):
            event = events[ei]
            if on_event is not None:
                on_event(event)
            if on_track is None and on_step is None:
                continue
            if "track" not in event.fields:
                continue
            track_struct = event.track
            if "id" not in track_struct.fields:
                continue
            n_tracks = len(track_struct.id)
            track_only_fields = [f for f in track_struct.fields if f != "step"]
            has_steps = "step" in track_struct.fields
            for ti in range(n_tracks):
                # Lightweight dict view (scalars/vectors); steps as awkward array.
                track_view = {f: track_struct[f][ti] for f in track_only_fields}
                steps_view = None
                if has_steps:
                    step_struct = track_struct.step
                    steps_view = ak.zip(
                        {f: step_struct[f][ti] for f in step_struct.fields}
                    )
                    track_view = dict(track_view)
                    track_view["step"] = steps_view
                if on_track is not None:
                    on_track(track_view, event)
                if on_step is None or steps_view is None:
                    continue
                for step in steps_view:
                    on_step(step, track_view, event)
        return events

    @property
    def seed(self):
        return self._send_and_recv(Message("", "get_seed", (), {}))

    @seed.setter
    def seed(self, seed: int):
        self._send_and_recv(Message("", "set_seed", (seed,), {}))

    def command(self, command: str) -> Application:
        self._send_and_recv(Message("", "command", (command,), {}))
        return self

    def commands(self, commands: list[str]) -> Application:
        for command in commands:
            self.command(command)
        return self

    def list_commands(self, directory="/") -> str:
        return self._send_and_recv(Message("", "list_commands", (directory,), {}))

    @staticmethod
    def visualization_available() -> bool:
        """Whether the Qt viewer can be opened. Does not load Qt."""
        return _visualization_problem() is None

    @staticmethod
    def multithreading_available() -> bool:
        """Whether the linked Geant4 runtime supports multithreaded run managers."""
        return Geant4Application.multithreading_available()

    def visualize(self, commands: list[str] | None = None) -> Application:
        """Open the interactive Geant4 Qt viewer.

        The call returns after the viewer is closed. Geant4 commands can be
        entered in the Qt session's command panel while it is open.
        """
        if commands is None:
            commands = [
                "/vis/open OGL",
                "/vis/drawVolume",
                "/vis/viewer/set/autoRefresh true",
                "/vis/scene/add/trajectories smooth",
                "/vis/scene/endOfEventAction accumulate",
            ]
        self._send_and_recv(Message("", "visualize", (commands,), {}))
        return self

    @property
    def tallies(self) -> geant4_python_application.Tallies:
        """Results that are added up during a run, without storing events."""
        return self._tallies

    @property
    def detector(self) -> geant4_python_application.Detector:
        return self._detector

    @property
    def generator(self) -> geant4_python_application.Generator:
        return self._generator
