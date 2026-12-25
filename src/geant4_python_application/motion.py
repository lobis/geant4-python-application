"""Volumes and sources that move, as a series of short runs.

>>> def rotate(app, t):  # t in seconds
...     app.detector.move("gantry", rotation=motion.rotation("z", 6 * t))
>>> result = motion.run(app, rotate, duration=60, frames=120, events=1_000_000)
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Callable, NamedTuple

import awkward as ak
import numpy as np

if TYPE_CHECKING:
    from geant4_python_application.application import Application
    from geant4_python_application.tallies import TallyResult


def rotation(axis, degrees: float) -> np.ndarray:
    """Matrix of a counter-clockwise rotation around ``"x"``, ``"y"``, ``"z"`` or a vector."""
    vector = np.asarray(
        (
            {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}.get(axis, axis)
            if isinstance(axis, str)
            else axis
        ),
        dtype=float,
    )
    if vector.shape != (3,) or not np.linalg.norm(vector) > 0:
        message = "axis must be 'x', 'y', 'z' or a vector"
        raise ValueError(message)
    x, y, z = vector / np.linalg.norm(vector)
    angle = np.radians(degrees)
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * cross @ cross


class MotionResult(NamedTuple):
    times: np.ndarray  # s, the middle of each frame
    frames: list[dict[str, TallyResult]]  # tallies of each frame
    total: dict[str, TallyResult]  # tallies of the whole motion
    values: list  # what analyse returned for each frame


def run(
    app: Application,
    move: Callable[[Application, float], object],
    *,
    duration: float,
    frames: int,
    events: int,
    analyse: Callable | None = None,
) -> MotionResult:
    """Simulate a motion that takes ``duration`` seconds.

    The motion is cut into frames of equal length, in which everything stands still at its
    place in the middle of the frame. ``move(app, t)`` puts everything there: volumes with
    ``app.detector.move``, and the source with ``app.generator`` or by returning primaries
    for ``app.run``. Otherwise the ``events`` are spread evenly over the frames, as for a
    source of constant strength. Choose enough frames that nothing moves further between
    two of them than the resolution that matters.

    Tallies of the application are kept by frame and added up. ``analyse(events, t)`` gets
    the recorded events of each frame; they are not kept.
    """
    if not duration > 0 or int(frames) != frames or frames < 1 or events < frames:
        message = (
            "duration must be positive, and there must be at least one event for each "
            "of at least one frame"
        )
        raise ValueError(message)
    times = (np.arange(frames) + 0.5) * duration / frames
    counts = np.diff(np.round(np.linspace(0, events, frames + 1))).astype(int)
    results, values = [], []
    for t, n in zip(times, counts):
        primaries = move(app, float(t))
        if not (primaries is None or isinstance(primaries, ak.Array)):
            # methods of app.generator and app.detector return their object
            if type(primaries).__module__.split(".")[0] != "geant4_python_application":
                message = "move must return primaries, as an awkward array, or nothing"
                raise TypeError(message)
            primaries = None
        recorded = app.run(int(n) if primaries is None else primaries)
        results.append({name: app.tallies[name] for name in app.tallies})
        if analyse is not None:
            values.append(analyse(recorded, float(t)))
    total = {name: sum(frame[name] for frame in results) for name in results[0]}
    return MotionResult(times, results, total, values)
