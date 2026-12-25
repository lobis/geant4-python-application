from __future__ import annotations

import importlib.util
import multiprocessing
import os
import secrets
import threading
from collections import namedtuple
from pathlib import Path

import awkward as ak

import geant4_python_application
import geant4_python_application.events
from geant4_python_application import _transfer
from geant4_python_application._geant4_application import (
    Application as Geant4Application,
)

Message = namedtuple("Message", ["target", "method", "args", "kwargs"])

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


def _start_application(pipe: multiprocessing.Pipe, block_prefix: str):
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
            # Large awkward results go through shared memory, not the pipe.
            result = _transfer.pack(result, _transfer.block_name(block_prefix, counter))
            try:
                pipe.send((counter, result))
            except BaseException:
                _transfer.discard(result)
                raise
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
        # Names this application's shared-memory blocks, so a block left by a
        # child that died mid-transfer can be found and unlinked.
        self._block_prefix = "g4" + secrets.token_hex(5)
        self._process = multiprocessing.Process(
            target=_start_application,
            args=(child_pipe, self._block_prefix),
            daemon=True,
        )
        self._message_counter = 0
        self._lock = threading.Lock()

        self._seed = seed
        self._detector = geant4_python_application.Detector(self)
        self._generator = geant4_python_application.Generator(self)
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
            block = _transfer.block_name(self._block_prefix, self._message_counter)
            try:
                self._send(self._message_counter, message)
                counter, response = self._recv()
                if counter != self._message_counter:
                    _transfer.discard(response)
                    raise RuntimeError("Message counter mismatch")
                self._message_counter += 1
                response = _transfer.unpack(response)
            except (EOFError, BrokenPipeError):
                raise RuntimeError("Application process died. Recreate the application")
            finally:
                # unpack has normally unlinked it already. This covers a child
                # that died mid-transfer and an interrupted receive.
                _transfer.destroy(block)
            if isinstance(response, Exception):
                raise response
            return response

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
        dictionary of them by ``particle``, which is ``"gamma"`` or ``"neutron"``. By
        default they are for the particle that they were made with. ``None`` switches
        them off. Set them for the first time before the first run.

        Every step and track then has a ``weight``, which ``Scoring`` and
        ``energy_in_volume`` include. Averages over events are meaningful, but spectra
        of the energy per event are not: the copies of a particle, which stand for
        different events, pile up in one.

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
            if None not in (name, made_for) and name != made_for:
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

    def initialize(self) -> Application:
        self._send_and_recv(Message("", "initialize", (), {}))
        return self

    def run(self, primaries: int | ak.Array):
        # "run" returns a list of arrays, one for each thread
        events = self._send_and_recv(Message("", "run", (primaries,), {}))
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
    def detector(self) -> geant4_python_application.Detector:
        return self._detector

    @property
    def generator(self) -> geant4_python_application.Generator:
        return self._generator
