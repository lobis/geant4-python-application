"""Particle sources from files, from earlier runs and with start times.

Everything here makes or takes *primaries*, the awkward arrays that ``Application.run``
fires: kinetic ``energy`` in keV, ``position`` in cm, ``direction``, ``time`` in
microseconds, ``weight`` and either ``particle`` (a Geant4 name) or ``pdg`` (a code).
A field that is missing keeps the value that was set in ``app.generator``. Particles
that belong to one event are together in ``primaries``, next to the number ``event``.

``read`` and ``write`` know text files, ROOT trees, MCPL files and, for reading, phase
spaces of the IAEA. Dividing results by the number of particles in such a file is
seldom right: divide by the histories that made it, which ``header`` tells if the file
does.
"""

from __future__ import annotations

import gzip
import re
import warnings
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import awkward as ak
import numpy as np

from geant4_python_application import _arrays, _random
from geant4_python_application.transport._isotopes import SYMBOLS

# Size of each unit in those of the package: keV, cm and us.
_UNITS = {
    "energy": {"eV": 1e-3, "keV": 1.0, "MeV": 1e3, "GeV": 1e6, "TeV": 1e9},
    "length": {"nm": 1e-7, "um": 1e-4, "mm": 0.1, "cm": 1.0, "m": 100.0},
    "time": {"ps": 1e-6, "ns": 1e-3, "us": 1.0, "ms": 1e3, "s": 1e6},
}
_KINDS = {
    "energy": "energy",
    "x": "length",
    "y": "length",
    "z": "length",
    "time": "time",
}
_VECTORS = {
    "position": ("x", "y", "z"),
    "direction": ("dx", "dy", "dz"),
    "polarization": ("polx", "poly", "polz"),
}
_INTEGERS = ("pdg", "event", "userflags")
_EVENT_FLAGS = "user flags are the number of the event"
_DIRECTIONS = ("d", "u", "p", "dir", "cos", "mom", "momentum", "direction")
# Names of columns, in lower case and without anything but letters and digits.
_ALIASES = {
    "energy": ("energy", "e", "ekin", "ke", "kineticenergy", "kinenergy"),
    **{a: (a, f"{a}pos", f"pos{a}", f"position{a}", f"{a}position") for a in "xyz"},
    **{
        f"d{a}": (c, *(f"{name}{a}" for name in _DIRECTIONS), f"{a}dir")
        for a, c in zip("xyz", "uvw")
    },
    **{f"pol{a}": (f"pol{a}", f"polarization{a}", f"polarisation{a}") for a in "xyz"},
    "time": ("time", "t", "globaltime"),
    "weight": ("weight", "w", "wt", "wgt", "statisticalweight"),
    "particle": ("particle", "particlename"),
    "pdg": ("pdg", "pdgcode", "pdgid", "pdgencoding"),
    "event": ("event", "eventid", "eventnumber", "evt", "evtid"),
    "userflags": ("userflags",),
}
_PARTICLES = {
    "gamma": 22,
    "e-": 11,
    "e+": -11,
    "neutron": 2112,
    "anti_neutron": -2112,
    "proton": 2212,
    "anti_proton": -2212,
    "mu-": 13,
    "mu+": -13,
    "tau-": 15,
    "tau+": -15,
    "nu_e": 12,
    "anti_nu_e": -12,
    "nu_mu": 14,
    "anti_nu_mu": -14,
    "nu_tau": 16,
    "anti_nu_tau": -16,
    "pi+": 211,
    "pi-": -211,
    "pi0": 111,
    "kaon+": 321,
    "kaon-": -321,
    "kaon0L": 130,
    "kaon0S": 310,
    "lambda": 3122,
    "deuteron": 1000010020,
    "triton": 1000010030,
    "He3": 1000020030,
    "alpha": 1000020040,
}
_IAEA_PARTICLES = (0, 22, 11, -11, 2112, 2212)

#: The event fields that ``crossing`` needs: ``app.set_event_fields(CROSSING_FIELDS)``.
#: Weights are recorded as well, by themselves, in runs that have any.
CROSSING_FIELDS = frozenset(
    {
        "id",
        "track_particle",
        "step_volume",
        "step_volume_post",
        "step_position",
        "step_momentum",
        "step_track_kinetic_energy",
        "step_time",
    }
)


def read(
    path: str | Path,
    format: str | None = None,
    *,
    columns: Sequence[str | None] | Mapping[str, Any] | None = None,
    units: Mapping[str, str] | None = None,
    delimiter: str | None = None,
    tree: str | None = None,
    start: int = 0,
    stop: int | None = None,
) -> ak.Array:
    """Primaries for ``Application.run`` from a file.

    ``format`` is one of these, by default the one that the name of the file ends in:

    - ``"text"`` (.csv, .tsv, .txt, .dat, also with .gz): one particle per line, columns
      separated by commas, semicolons, tabs or spaces (or by ``delimiter``), comments
      after ``#``. Names of the columns are in the first line or in a comment just
      before the data; otherwise list them in ``columns``, with None for those to leave
      out. Such a list replaces the names in the file, and the units in them.
    - ``"root"`` (.root): one particle per entry of the ``tree`` (or RNTuple), which
      can be left out if there is only one. Needs the package ``uproot``.
    - ``"mcpl"`` (.mcpl, .mcpl.gz): Monte Carlo Particle Lists, version 3.
    - ``"iaea"`` (.IAEAheader, .IAEAphsp): a phase space for radiotherapy.

    Text files and trees are read by the names of their columns; see ``from_columns``
    for the names, ``columns`` and ``units``. ``columns`` works with the other formats
    too. MCPL files have no events, but files of ``write`` keep the number of the event
    in the user flags, which are used for that; for other files whose flags are event
    numbers, ``columns={"event": "userflags"}`` puts the particles together.
    Without numbers of events each particle is an event. Those of IAEA files come from
    the marks at the start of each history, if the file has any.

    ``start`` and ``stop`` select particles by their place in the file. All formats but
    text load only these, for files that do not fit into memory. An event at the edge of
    the selection can lose particles.
    """
    path = Path(path)
    kind = _format(path, format)
    if kind != "text" and delimiter is not None:
        msg = "'delimiter' is for text files"
        raise ValueError(msg)
    if kind != "root" and tree is not None:
        msg = "'tree' is for ROOT files"
        raise ValueError(msg)
    if kind == "text":
        data = _read_text(path, columns, delimiter)
        if not isinstance(columns, Mapping):
            columns = None
        data = {name: values[start:stop] for name, values in data.items()}
    elif kind == "root":
        return _read_root(path, tree, columns, units, start, stop)
    else:
        reader = _read_mcpl if kind == "mcpl" else _read_iaea
        data = reader(path, start, stop)
    if (
        kind == "mcpl"
        and "userflags" in data
        and (columns is None or isinstance(columns, Mapping))
        and "event" not in (columns or {})
        and "userflags" not in (columns or {})
        and _EVENT_FLAGS in header(path, format)["comments"]
    ):
        columns = {**(columns or {}), "event": "userflags"}
    return from_columns(data, columns, units)


def write(
    path: str | Path,
    primaries: ak.Array,
    format: str | None = None,
    *,
    histories: float | None = None,
    single_precision: bool = False,
    tree: str = "primaries",
) -> Path:
    """Write primaries, such as those of ``crossing``, to a file that ``read`` takes.

    ``format`` is as in ``read``, but not ``"iaea"``. ``histories`` is the number of
    source particles that were simulated to get these primaries; MCPL and text files
    keep it, and ``header`` gives it back.

    Numbers of events go to a column ``event`` or to the user flags of MCPL files. If
    several events have the same number, as after joining runs, all get new ones. Events
    without particles leave no trace in a file.

    MCPL and ROOT files store particles as PDG codes. There is none for ions in an
    excited state, which only fit into text files. MCPL files need the energy, position,
    direction and kind of each particle. ``single_precision`` halves their size, but
    moves particles by up to 1e-7 of their coordinates, maybe across a surface.
    """
    path = Path(path)
    kind = _format(path, format)
    if single_precision and kind != "mcpl":
        msg = "'single_precision' is for MCPL files"
        raise ValueError(msg)
    if histories is not None:
        histories = float(histories)
        if not (np.isfinite(histories) and histories > 0):
            msg = f"histories must be a positive number, not {histories}"
            raise ValueError(msg)
        if kind not in ("mcpl", "text"):
            msg = f"files in the format '{kind}' cannot keep the number of histories"
            raise ValueError(msg)
    columns = _flat_columns(primaries)
    if kind == "text":
        _write_text(path, columns, histories)
    elif kind == "root":
        _write_root(path, columns, tree)
    elif kind == "mcpl":
        _write_mcpl(path, columns, histories, single_precision)
    else:
        msg = "IAEA phase spaces can only be read; write an MCPL file"
        raise ValueError(msg)
    return path


def header(path: str | Path, format: str | None = None) -> dict[str, Any]:
    """What a text, MCPL or IAEA file tells about itself, without its particles.

    ``histories`` is the number of source particles that were simulated to make the
    file, or None if it does not say so. Results of a run with these primaries are per
    source particle once their sum is divided by it. The rest depends on the format:
    ``particles`` (their number) and ``comments``; ``sums`` for MCPL, with the totals
    that other programs left there; ``title`` for IAEA.
    """
    path = Path(path)
    kind = _format(path, format)
    if kind == "mcpl":
        with _open(path) as file:
            info = _mcpl_header(file, path)
        return {
            "histories": info["sums"].get("histories"),
            "particles": info["particles"],
            "comments": info["comments"],
            "sums": info["sums"],
        }
    if kind == "iaea":
        info = _iaea_header(path)
        return {
            "histories": info["histories"],
            "particles": info["particles"],
            "comments": info["blocks"].get("ADDITIONAL_NOTES", []),
            "title": " ".join(info["blocks"].get("TITLE", [])),
        }
    if kind == "root":
        msg = "ROOT files have no header"
        raise ValueError(msg)
    comments, histories = [], None
    with _open(path, "text") as file:
        for line in file:
            if line.strip() and not line.lstrip().startswith("#"):
                break
            if line.strip():
                comments.append(line.strip().lstrip("#").strip())
    for comment in comments:
        match = re.fullmatch(r"histories:\s*(\S+)", comment)
        if match:
            histories = float(match[1])
    return {"histories": histories, "comments": comments}


def from_columns(
    data: Any,
    columns: Mapping[str, Any] | None = None,
    units: Mapping[str, str] | None = None,
) -> ak.Array:
    """Primaries from columns: a dictionary of arrays, a NumPy structured array, ...

    The fields are ``energy`` (kinetic), ``x``, ``y``, ``z``, the direction ``dx``,
    ``dy``, ``dz``, ``time``, ``weight``, ``particle`` or ``pdg``, and ``event``. Their
    usual other names are known as well, in upper or lower case: ``Ekin``, ``pos_x``,
    ``ux``, ``px``, ``u``, ``PDGCode``, ``EventID``, ... The direction gets unit length.
    (``w`` is a direction next to ``u`` and ``v``, and the weight otherwise.)

    ``columns`` finds columns with other names, ``{"energy": "Edep1"}``, gives a value
    to all particles, ``{"z": 5.0}``, or leaves a column out, ``{"weight": None}``.
    Without ``columns`` there is a warning about columns that are not used.

    Energies are in keV, lengths in cm and times in microseconds, unless a name has a
    unit, as in ``energy_MeV`` or ``x [mm]``, or ``units`` tells, for example
    ``{"energy": "MeV", "length": "mm", "time": "ns"}``.

    Particles with the same ``event`` are fired in one event. They need not be next to
    each other, so numbers must not repeat, as they do after joining files of several
    runs. Files with one line per particle have no lines for events without particles.

    ``userflags`` and the polarization (``polx``, ...) are kept, but not simulated.
    """
    if getattr(getattr(data, "dtype", None), "names", None):
        names = list(data.dtype.names)
    elif isinstance(data, ak.Array):
        names = list(data.fields)
    else:
        names = [str(name) for name in data.keys()]  # noqa: SIM118
    return _convert(names, lambda name: data[name], columns, units)


def crossing(events: ak.Array, volume: str) -> ak.Array:
    """The particles that entered a physical volume, as primaries for a second run.

    Record the events with ``app.set_event_fields(sources.CROSSING_FIELDS)``, or more
    fields. The result has one entry per event with any such particle: ``event``, its
    position in ``events``, and ``primaries``, where they were on the surface of the
    volume. Results of the second run are per source particle of the first one if their
    sum is divided by ``len(events)``.

    A thin volume without material is good as a surface. Every entry counts, from any
    side, also from a daughter volume and also if the particle was there before. So the
    second run should leave out what is before the surface: with it, particles that go
    back and are scattered again would count twice. If only one side matters, select::

        p = entered.primaries
        entered["primaries"] = p[p.direction.z > 0]

    Particles that start in the volume, that go straight into one of its daughters, or
    from one copy to another with the same name, do not enter it. Optical photons are
    left out, because steps do not tell if a surface reflected them.

    The weight is that of the particle before the surface, so that nothing is lost or
    counted twice if weight windows split or kill it there.
    """
    track = events.track if "track" in events.fields else None
    step = track.step if track is not None and "step" in track.fields else None
    missing = [
        name
        for name in sorted(CROSSING_FIELDS - {"id"})
        for kind, field in [name.split("_", 1)]
        if (parent := {"track": track, "step": step}[kind]) is None
        or field not in parent.fields
    ]
    if missing:
        msg = (
            f"the events lack {', '.join(missing)}: before the run, call "
            "app.set_event_fields(sources.CROSSING_FIELDS)"
        )
        raise ValueError(msg)

    enters = (step.volume != volume) & (step.volume_post == volume)
    enters = enters & (track.particle != "opticalphoton")
    if not ak.any(enters, axis=None):
        seen = {*_unique(step.volume), *_unique(step.volume_post)}
        if seen and volume not in seen:
            msg = f"no particle came to '{volume}', only to {sorted(seen)}"
            warnings.warn(msg, stacklevel=2)

    def flat(values):
        return ak.to_numpy(ak.flatten(values[enters], axis=None)).astype(float)

    per_track = ak.to_numpy(ak.flatten(ak.sum(enters, axis=2), axis=None))
    per_event = ak.to_numpy(ak.sum(ak.sum(enters, axis=2), axis=1))
    fields = {
        "particle": _strings(ak.flatten(track.particle, axis=1)[per_track > 0]).repeat(
            per_track[per_track > 0]
        ),
        "energy": flat(step.track_kinetic_energy),
        **{a: flat(step.position[a]) / 10 for a in "xyz"},  # mm to cm
        **{f"d{a}": flat(step.momentum[f"p{a}"]) for a in "xyz"},
        "time": flat(step.time),
        "event": np.arange(len(events)).repeat(per_event),
    }
    if "weight" in step.fields:
        fields["weight"] = flat(step.weight)
    return _assemble(fields)


def repeat(primaries, n: int) -> ak.Array:
    """The same primaries ``n`` times, with new random numbers in the simulation.

    This helps if the particles of a file are too few. But the result then hangs on the
    particles that happen to be in the file: its error stops falling at the one of the
    first run, and the spread of the events does not show that. To see it, compare
    results from separate parts of the file. Take ``n`` times the histories, too.
    """
    if int(n) != n or n < 1:
        msg = f"primaries can be repeated 1, 2, 3, ... times, not {n}"
        raise ValueError(msg)
    return ak.concatenate([primaries] * int(n))


def add_times(
    primaries: ak.Array,
    width: float,
    *,
    shape: str = "uniform",
    start: float = 0.0,
    period: float | None = None,
    pulses: int = 1,
    seed: int | None = None,
) -> ak.Array:
    """Add random start times to primaries, the same for all particles of an event.

    All times are in microseconds. The shape is ``"uniform"``, from ``start`` until
    ``start + width``, or ``"gaussian"`` around ``start`` with ``width`` as its full
    width at half maximum, so that some times are before ``start``. A source with a
    constant activity is uniform over the time of the measurement.

    With ``pulses`` this repeats after each ``period``, and every event belongs to one
    pulse at random: ``add_times(p, 0.01, period=20, pulses=1000)`` has pulses of 10 ns
    at 50 kHz.

    Geant4 simulates each event on its own, so the particles of different events never
    meet. Mind the neutrons: most physics lists, but not those with ``HP`` and
    ``Shielding``, remove them 10 us after time zero, however late they started. Lift
    the limit after ``initialize``: ``command("/physics_engine/neutron/timeLimit 1 s")``.
    """
    if not (np.isfinite(width) and width >= 0 and np.isfinite(start)):
        msg = f"cannot make times with a width of {width} us and a start at {start} us"
        raise ValueError(msg)
    if int(pulses) != pulses or pulses < 1:
        msg = f"the number of pulses must be 1, 2, 3, ..., not {pulses}"
        raise ValueError(msg)
    if (period is None) != (pulses == 1) or (
        period is not None and not (np.isfinite(period) and period > 0)
    ):
        msg = "several pulses need a period, in us, and one pulse has none"
        raise ValueError(msg)
    rng = _random.generator(seed, _random.ADD_TIMES)
    n = len(primaries)
    if shape == "uniform":
        times = start + width * rng.random(n)
    elif shape == "gaussian":
        times = rng.normal(start, width / np.sqrt(8 * np.log(2)), n)
    else:
        msg = f"the shape must be 'uniform' or 'gaussian', not '{shape}'"
        raise ValueError(msg)
    if period is not None:
        times = times + period * rng.integers(int(pulses), size=n)

    nested = "primaries" in primaries.fields
    particles = primaries.primaries if nested else primaries
    if nested:
        counts = ak.to_numpy(ak.num(particles, axis=1))
        times = ak.unflatten(times.repeat(counts), counts)
    if "time" in particles.fields:
        times = particles.time + times
    particles = ak.with_field(particles, times, "time")
    return ak.with_field(primaries, particles, "primaries") if nested else particles


def isotropic_towards(
    n: int,
    position: Sequence[float] | np.ndarray,
    target_center: Sequence[float],
    target_radius: float,
    fraction: float = 0.9,
    seed: int | None = None,
) -> tuple[ak.Array, np.ndarray]:
    """Directions of an isotropic source that mostly aim at a sphere, and their weights.

    For small or distant detectors: ``fraction`` of the directions are spread over the
    cone from ``position`` (one point or ``n`` of them) to the sphere around
    ``target_center``, all lengths in the same unit. The others go everywhere, also into
    the cone. The weights make up for that, so weighted results are those of an
    isotropic source, whatever the particles do on their way::

        direction, weight = isotropic_towards(1000, (0, 0, 0), (0, 0, 100), 3)
        app.run(ak.zip({"direction": direction, "weight": weight}, depth_limit=1))

    No weight exceeds ``1 / (1 - fraction)``. Such heavy particles are the ones that do
    not start towards the sphere. If much of the signal comes from them, scattered by
    the surroundings, a smaller ``fraction`` is better. Points inside of the sphere emit
    evenly, with weight 1.
    """
    if not 0 <= fraction < 1:
        msg = (
            f"fraction must be at least 0 and less than 1, not {fraction}: without "
            "particles that miss the target, results would be wrong"
        )
        raise ValueError(msg)
    if not (np.isfinite(target_radius) and target_radius > 0):
        msg = f"the radius of the target must be positive, not {target_radius}"
        raise ValueError(msg)
    points = np.asarray(position, dtype=float)
    center = np.asarray(target_center, dtype=float)
    if points.shape not in ((3,), (n, 3)) or center.shape != (3,):
        msg = f"the position must be a point (x, y, z) or an array of {n} points"
        raise ValueError(msg)
    offset = center - points
    if not np.all(np.isfinite(offset)):
        msg = "the position and the center of the target must be finite"
        raise ValueError(msg)
    offset = np.broadcast_to(offset, (n, 3))
    distance = np.linalg.norm(offset, axis=1)
    outside = distance > target_radius
    axis = np.zeros((n, 3))
    axis[:, 2] = 1.0
    axis[outside] = offset[outside] / distance[outside, None]
    # 1 - cos of the half angle of the cone, without cancellation if it is small
    sin2 = (target_radius / np.where(outside, distance, np.inf)) ** 2
    opening = np.where(outside, sin2 / (1 + np.sqrt(1 - sin2)), 2.0)

    rng = _random.generator(seed, _random.ISOTROPIC)
    aimed = rng.random(n) < fraction
    # 1 - cos of the angle to the axis
    t = rng.random(n) * np.where(aimed, opening, 2.0)
    phi = 2 * np.pi * rng.random(n)
    # two directions across the axis, from the coordinate that it is farthest from
    helper = np.eye(3)[np.argmin(np.abs(axis), axis=1)]
    across = np.cross(axis, helper)
    across /= np.linalg.norm(across, axis=1, keepdims=True)
    sine = np.sqrt(t * (2 - t))
    d = (
        (1 - t)[:, None] * axis
        + (sine * np.cos(phi))[:, None] * across
        + (sine * np.sin(phi))[:, None] * np.cross(axis, across)
    )
    inside_cone = aimed | (t <= opening)
    # density of the mixture, in units of the one of an isotropic source
    density = (1 - fraction) + inside_cone * fraction / (opening / 2)
    return ak.zip(dict(zip("xyz", d.T))), 1 / density


# --- columns


def _normalized(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", name.rsplit("/", 1)[-1].lower())


def _split_unit(name: str, kind: str | None = None) -> tuple[str, str | None]:
    """'x [mm]' or 'x_mm' -> ('x', 'mm'). ``kind`` is that of the field, if known."""
    match = re.fullmatch(r"\s*(.+?)\s*[\[(]([^\])]*)[\])]\s*", name)
    if match:
        return match[1], match[2].strip()
    head, _, tail = name.strip().rpartition("_")
    if head and kind is None:
        kind = next(
            (_KINDS.get(f) for f, a in _ALIASES.items() if _normalized(head) in a), None
        )
    if head and kind is not None and tail in _UNITS[kind]:
        return head, tail
    return name, None


def _resolve(
    names: Sequence[str],
    columns: Mapping[str, Any] | None,
    units: Mapping[str, str] | None,
) -> dict[str, tuple[Any, float]]:
    """The column (or the constant) and the factor to the package's unit, by field."""
    units = dict(units or {})
    for kind, unit in units.items():
        if kind not in _UNITS or unit not in _UNITS[kind]:
            msg = f"unknown unit '{unit}' of '{kind}'; possible are " + "; ".join(
                f"{k}: {', '.join(u)}" for k, u in _UNITS.items()
            )
            raise ValueError(msg)
    if columns is not None and not isinstance(columns, Mapping):
        msg = "columns must be a dictionary here, such as {'energy': 'E1'}"
        raise TypeError(msg)
    chosen = dict(columns or {})
    for field, source in chosen.items():
        if field not in _ALIASES:
            msg = f"unknown field '{field}' in columns; known are {', '.join(_ALIASES)}"
            raise ValueError(msg)
        if isinstance(source, str) and source not in names:
            msg = f"there is no column '{source}', only {', '.join(names)}"
            raise ValueError(msg)

    used = {source for source in chosen.values() if isinstance(source, str)}
    # "T" is often the kinetic energy and sometimes the time
    unclear = [n for n in names if _split_unit(n)[0].strip() == "T" and n not in used]
    if unclear and columns is None:
        msg = (
            "a column 'T' can be the kinetic energy or the time and is not used; say "
            "with columns={'energy': 'T'} or columns={'time': 'T'}"
        )
        warnings.warn(msg, stacklevel=5)
    names = [n for n in names if n not in unclear]
    plain = {name: _normalized(_split_unit(name)[0]) for name in names}
    has_uv = {"u", "v"} <= set(plain.values())
    ignored = []
    for name in names:
        if name in used:
            continue
        fields = [f for f, aliases in _ALIASES.items() if plain[name] in aliases]
        if len(fields) > 1:  # only 'w'
            fields = ["dz" if has_uv else "weight"]
        if not fields:
            ignored.append(name)
        elif fields[0] not in chosen:
            chosen[fields[0]] = name
        elif columns is None or fields[0] not in columns:
            msg = (
                f"both '{chosen[fields[0]]}' and '{name}' could be '{fields[0]}'; "
                f"choose with columns={{'{fields[0]}': ...}}"
            )
            raise ValueError(msg)
    chosen = {field: source for field, source in chosen.items() if source is not None}
    if not any(isinstance(source, str) for source in chosen.values()):
        msg = (
            f"found no known column among {', '.join(names)}; tell with columns={{...}}"
        )
        raise ValueError(msg)
    if ignored and columns is None:
        msg = (
            f"columns {', '.join(ignored)} are not used; assign them with "
            "columns={...}, or pass columns={} if that is right"
        )
        warnings.warn(msg, stacklevel=5)

    resolved = {}
    for field, source in chosen.items():
        kind, factor = _KINDS.get(field), 1.0
        if kind is not None:
            unit = _split_unit(source, kind)[1] if isinstance(source, str) else None
            if unit is not None and unit not in _UNITS[kind]:
                msg = f"unknown unit in '{source}'; use {', '.join(_UNITS[kind])}"
                raise ValueError(msg)
            if unit is not None and units.get(kind, unit) != unit:
                msg = f"units says that '{source}' is in {units[kind]}"
                raise ValueError(msg)
            unit = unit or units.get(kind)
            factor = 1.0 if unit is None else _UNITS[kind][unit]
        resolved[field] = (source, factor)
    return resolved


def _strings(values) -> np.ndarray:
    if isinstance(values, ak.Array):
        values = ak.to_list(values)
    values = np.asarray(values)
    if values.dtype.kind == "O":
        values = np.asarray(
            [v.decode() if isinstance(v, bytes) else str(v) for v in values], dtype=str
        )
    if values.size == 0:
        return np.empty(0, dtype="U1")
    return np.char.strip(values.astype(str))


def _unique(names: ak.Array) -> list[str]:
    return np.unique(_strings(ak.flatten(names, axis=None))).tolist()


def _convert(
    names: Sequence[str],
    get: Callable[[str], Any],
    columns: Mapping[str, Any] | None,
    units: Mapping[str, str] | None,
) -> ak.Array:
    arrays: dict[str, np.ndarray] = {}
    constants = {}
    for field, (source, factor) in _resolve(names, columns, units).items():
        values = get(source) if isinstance(source, str) else source
        if field == "particle":
            try:  # also numbers that are written as text
                values = np.asarray(values, dtype=float)
            except (TypeError, ValueError):
                values = _strings(values)
        else:
            try:
                values = np.asarray(values)
                if field in _INTEGERS and values.dtype.kind in "iu":
                    values = values.astype(np.int64)
                else:
                    values = values.astype(float) * factor
            except (TypeError, ValueError) as error:
                msg = f"column '{source}' for '{field}' is not all numbers: {error}"
                raise ValueError(msg) from error
        if not isinstance(source, str) and values.ndim == 0:
            constants[field] = values
        elif values.ndim != 1:
            msg = f"column '{source}' for '{field}' must have one value per particle"
            raise ValueError(msg)
        else:
            arrays[field] = values
    lengths = {len(values) for values in arrays.values()}
    if len(lengths) != 1:
        msg = "the columns do not have the same length: " + ", ".join(
            f"{field} {len(values)}" for field, values in arrays.items()
        )
        raise ValueError(msg)
    n = lengths.pop()
    arrays.update({field: np.full(n, value) for field, value in constants.items()})
    if "particle" in arrays and arrays["particle"].dtype.kind == "f":
        if "pdg" not in arrays:
            arrays["pdg"] = arrays["particle"]
        del arrays["particle"]
    if "particle" in arrays:
        arrays.pop("pdg", None)  # says the same, but not for ions in excited states
    _check_momenta(arrays, _resolve_quietly(names, columns, units))
    return _assemble(arrays)


def _resolve_quietly(names, columns, units):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return _resolve(names, columns, units)


def _check_momenta(arrays: dict[str, np.ndarray], resolved: dict) -> None:
    """Warn about momenta that are taken for directions."""
    sources = [resolved.get(f"d{a}", (None, 1.0))[0] for a in "xyz"]
    if not all(
        isinstance(s, str) and _normalized(_split_unit(s)[0]).startswith(("p", "mom"))
        for s in sources
    ):
        return
    length = np.sqrt(sum(arrays[f"d{a}"] ** 2 for a in "xyz"))
    energy = resolved.get("energy", (None, 1.0))[0]
    kinetic = isinstance(energy, str) and _normalized(_split_unit(energy)[0]) in (
        "ekin",
        "ke",
        "kineticenergy",
        "kinenergy",
    )
    if kinetic or np.all(np.abs(length - 1) < 1e-3):
        return
    msg = f"of the momenta {', '.join(sources)} only the direction is used; " + (
        "'energy' has to be the kinetic energy, not the total one"
        if "energy" in arrays
        else "there is no kinetic energy, so it comes from the generator"
    )
    warnings.warn(msg, stacklevel=5)


def _assemble(fields: dict[str, np.ndarray]) -> ak.Array:
    """Primaries from checked columns in the units of the package."""
    fields = dict(fields)
    for field, values in fields.items():
        if field == "particle":
            continue
        if not np.all(np.isfinite(values)):
            msg = (
                f"'{field}' of particle {np.argmin(np.isfinite(values))} is not finite"
            )
            raise ValueError(msg)
        if field in _INTEGERS and values.dtype.kind == "f":
            if np.any(values != np.round(values)) or np.any(np.abs(values) > 2**53):
                msg = f"'{field}' must be whole numbers"
                raise ValueError(msg)
            fields[field] = values.astype(np.int64)
    if "energy" in fields and np.any(fields["energy"] < 0):
        msg = "energies must not be negative"
        raise ValueError(msg)
    if "pdg" in fields:
        codes = np.abs(fields["pdg"])
        wrong = (codes <= 10) | (codes >= 2**31)
        if np.any(wrong):
            msg = (
                f"{fields['pdg'][wrong][0]} is not the PDG code of a particle that can "
                "be fired; if the file has its own numbers for particles, translate "
                "them (photon 22, electron 11, positron -11, neutron 2112, proton 2212)"
            )
            raise ValueError(msg)

    record = {
        name: _arrays.from_numpy(fields[name])
        for name in ("particle", "pdg", "energy", "time", "weight", "userflags")
        if name in fields
    }
    for name, parts in _VECTORS.items():
        missing = [part for part in parts if part not in fields]
        if len(missing) == 3:
            continue
        if missing:
            msg = (
                f"the {name} lacks {', '.join(missing)}; a value for all particles can "
                f"be given with columns={{'{missing[0]}': ...}}"
            )
            raise ValueError(msg)
        vector = [fields[part] for part in parts]
        if name == "direction":
            vector = _unit(vector)
        record[name] = ak.zip(dict(zip("xyz", vector)))
    if not record:
        msg = "there is nothing but numbers of events"
        raise ValueError(msg)
    primaries = ak.zip(record, depth_limit=1)
    if "event" not in fields:
        return primaries
    order = np.argsort(fields["event"], kind="stable")
    event, counts = np.unique(fields["event"], return_counts=True)
    nested = ak.unflatten(primaries[order], counts)
    return ak.zip({"event": event, "primaries": nested}, depth_limit=1)


def _unit(vector: Sequence[np.ndarray]) -> list[np.ndarray]:
    # divided by the largest component first, whose square may not be representable
    largest = np.max(np.abs(vector), axis=0)
    if np.any(largest == 0):
        msg = f"the direction of particle {np.argmin(largest)} is zero"
        raise ValueError(msg)
    scaled = [v / largest for v in vector]
    norm = np.sqrt(sum(v * v for v in scaled))
    return [v / norm for v in scaled]


def _numbers(values: ak.Array) -> np.ndarray:
    return ak.to_numpy(values, allow_missing=False)


def _flat_columns(primaries: ak.Array) -> dict[str, np.ndarray]:
    """The columns of primaries, one row per particle: the reverse of ``_assemble``."""
    if not isinstance(primaries, ak.Array) or not primaries.fields:
        msg = "primaries must be an awkward array of records, as for Application.run"
        raise TypeError(msg)
    columns: dict[str, np.ndarray] = {}
    if "primaries" in primaries.fields:
        counts = _numbers(ak.num(primaries.primaries, axis=1))
        event = np.arange(len(primaries))
        if "event" in primaries.fields:
            given = _numbers(primaries.event)
            if len(np.unique(given)) == len(given):
                event = given
        columns["event"] = event.repeat(counts)
        primaries = ak.flatten(primaries.primaries, axis=1)
    elif "event" in primaries.fields:
        columns["event"] = _numbers(primaries.event)
    for field in ("particle", "pdg", "energy"):
        if field in primaries.fields:
            values = primaries[field]
            columns[field] = (
                _strings(values) if field == "particle" else _numbers(values)
            )
    for name, parts in _VECTORS.items():
        if name in primaries.fields:
            vector = [_numbers(primaries[name][a]).astype(float) for a in "xyz"]
            if name == "direction" and len(vector[0]):
                vector = _unit(vector)
            columns.update(zip(parts, vector))
    for field in ("time", "weight", "userflags"):
        if field in primaries.fields:
            columns[field] = _numbers(primaries[field])
    if not set(columns) - {"event"}:
        msg = f"no known field of primaries among {', '.join(primaries.fields)}"
        raise ValueError(msg)
    for field, values in columns.items():
        if field != "particle" and not np.all(np.isfinite(values)):
            msg = f"'{field}' has values that are not finite"
            raise ValueError(msg)
    return columns


def _pdg_codes(columns: Mapping[str, np.ndarray]) -> np.ndarray | None:
    """PDG codes of the particles, from their names if need be."""
    if "pdg" in columns:
        return columns["pdg"].astype(np.int64)
    if "particle" not in columns:
        return None
    names, inverse = np.unique(columns["particle"], return_inverse=True)
    codes = np.array([_pdg_code(name) for name in names.tolist()], dtype=np.int64)
    return codes[inverse]


def _pdg_code(name: str) -> int:
    if name in _PARTICLES:
        return _PARTICLES[name]
    ion = re.fullmatch(r"([A-Z][a-z]?)(\d{1,3})(\[.*\])?", name)
    if ion is None or ion[1] not in SYMBOLS or int(ion[2]) == 0:
        msg = f"the PDG code of '{name}' is not known; give 'pdg' instead of 'particle'"
        raise ValueError(msg)
    if ion[3]:
        msg = (
            f"'{name}' is in an excited state, which PDG codes do not tell by its "
            "energy; only text files can store it"
        )
        raise ValueError(msg)
    return 1000000000 + (SYMBOLS.index(ion[1]) + 1) * 10000 + int(ion[2]) * 10


# --- files


def _format(path: Path, format: str | None) -> str:
    known = {
        "text": (".csv", ".tsv", ".txt", ".dat"),
        "root": (".root",),
        "mcpl": (".mcpl",),
        "iaea": (".iaeaheader", ".iaeaphsp"),
    }
    if format is not None:
        if format not in known:
            msg = f"unknown format '{format}'; use one of {', '.join(known)}"
            raise ValueError(msg)
        return format
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    for kind, suffixes in known.items():
        if name.endswith(suffixes):
            return kind
    msg = f"cannot tell the format of {path.name}; give format= {', '.join(known)}"
    raise ValueError(msg)


def _open(path: Path, mode: str = "rb"):
    """Open a file, also with gzip. ``mode`` "text" is for reading, with any BOM."""
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    if mode == "text":
        return opener(path, "rt", encoding="utf-8-sig")
    return opener(path, mode)


def _is_number(token: str) -> bool:
    try:
        float(token)
    except ValueError:
        return False
    return True


def _read_text(
    path: Path, columns: Any, delimiter: str | None
) -> dict[str, np.ndarray]:
    def split(line: str) -> list[str]:
        if delimiter is None:  # spaces; a unit in brackets belongs to the name before
            line = re.sub(r"\s+([\[(])", r"\1", line)
        return [token.strip().strip("\"'") for token in line.split(delimiter)]

    lines, comment, first = 0, None, None
    with _open(path, "text") as file:
        for line in file:
            content = line.split("#", 1)[0].strip()
            if content:
                first = content
                break
            lines += 1
            if line.strip():
                comment = line.strip().lstrip("#").strip()
    if first is None:
        msg = f"{path} has neither data nor names of columns"
        raise ValueError(msg)
    if delimiter is None:
        delimiter = next((d for d in ";\t," if d in first), None)
    names = split(first)
    if not any(map(_is_number, names)) and not (
        isinstance(columns, Sequence) and len(columns) == len(names) == 1
    ):
        lines += 1
        sample = None
        with _open(path, "text") as file:
            for i, line in enumerate(file):
                content = line.split("#", 1)[0].strip()
                if i >= lines and content:
                    sample = split(content)
                    break
    else:
        sample = names
        names = None if comment is None else split(comment)
        if names is not None and len(names) != len(sample):
            names = None
        if names is not None and not any(
            _normalized(_split_unit(n)[0]) in aliases
            for n in names
            for aliases in _ALIASES.values()
        ):
            names = None
    unused: set[str] = set()
    if columns is not None and not isinstance(columns, Mapping):
        if isinstance(columns, str):
            msg = "columns must be a list of names or a dictionary"
            raise TypeError(msg)
        wanted = len(sample or names)
        if len(columns) != wanted:
            msg = f"columns has {len(columns)} names, but {path} has {wanted} columns"
            raise ValueError(msg)
        names = [f"-{i}" if n is None else str(n) for i, n in enumerate(columns)]
        unused = {name for name, n in zip(names, columns) if n is None}
    if names is None:
        msg = (
            f"{path} does not name its {len(sample)} columns; list them, for example "
            "columns=['energy', 'x', 'y', 'z']"
        )
        raise ValueError(msg)
    if len(set(names)) != len(names):
        msg = f"names of columns repeat: {', '.join(names)}"
        raise ValueError(msg)
    if sample is None:
        return {name: np.empty(0) for name in names if name not in unused}
    if len(sample) != len(names):
        msg = f"{path} names {len(names)} columns, but its data have {len(sample)}"
        raise ValueError(msg)

    # Texts are cut at 32 characters, more than any name of a particle in Geant4 has.
    # Columns that are not needed are read as well, so that no line can lack one.
    dtype = [
        (f"f{i}", "f8" if _is_number(token) else "U32")
        for i, token in enumerate(sample)
    ]
    with _open(path, "text") as file:
        table = np.loadtxt(
            file, dtype=dtype, delimiter=delimiter, skiprows=lines, ndmin=1
        )
    data = {}
    for i, name in enumerate(names):
        if name in unused:
            continue
        values = table[f"f{i}"]
        if values.dtype.kind == "U":
            values = np.char.strip(values, " \t\"'")
        data[name] = values
    return data


_WRITTEN_UNITS = {"energy": "energy_keV", "time": "time_us"}
_WRITTEN_UNITS.update({a: f"{a}_cm" for a in "xyz"})


def _write_text(
    path: Path, columns: Mapping[str, np.ndarray], histories: float | None
) -> None:
    delimiter = "\t" if ".tsv" in path.name.lower() else ","
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "wt", encoding="utf-8", newline="\n") as file:
        if histories is not None:
            file.write(f"# histories: {histories!r}\n")
        names = [_WRITTEN_UNITS.get(name, name) for name in columns]
        file.write(delimiter.join(names) + "\n")
        # Python's floats print all of their digits, but not more
        cells = [map(str, values.tolist()) for values in columns.values()]
        file.writelines(delimiter.join(row) + "\n" for row in zip(*cells))


def _import_uproot():
    try:
        import uproot
    except ImportError as error:
        msg = "ROOT files need the package uproot: pip install uproot"
        raise ImportError(msg) from error
    return uproot


def _read_root(
    path: Path,
    tree: str | None,
    columns: Any,
    units: Mapping[str, str] | None,
    start: int,
    stop: int | None,
) -> ak.Array:
    uproot = _import_uproot()
    with uproot.open(path) as file:
        if tree is None:
            kinds = ["TTree", "ROOT::RNTuple"]
            trees = sorted(set(file.keys(filter_classname=kinds, cycle=False)))
            if len(trees) != 1:
                msg = f"{path} has the trees {trees}; choose one with tree="
                raise ValueError(msg)
            tree = trees[0]
        data = file[tree]

        def get(name: str):
            values = data[name].array(entry_start=start, entry_stop=stop, library="ak")
            if values.ndim != 1:
                msg = (
                    f"branch '{name}' has lists of values; write one entry per "
                    "particle, with the number of the event"
                )
                raise ValueError(msg)
            return values

        return _convert(data.keys(), get, columns, units)


def _write_root(path: Path, columns: dict[str, np.ndarray], tree: str) -> None:
    uproot = _import_uproot()
    codes = _pdg_codes(columns)
    branches = {
        _WRITTEN_UNITS.get(name, name): values
        for name, values in columns.items()
        if name not in ("particle", "pdg")
    }
    if codes is not None:
        branches["pdg"] = codes
    with uproot.recreate(path) as file:
        out = file.mktree(tree, {name: v.dtype for name, v in branches.items()})
        if len(next(iter(branches.values()))):
            out.extend(branches)


# --- MCPL: T. Kittelmann et al., Computer Physics Communications 218 (2017) 17,
# appendices A, B


def _mcpl_header(file, path: Path) -> dict[str, Any]:
    def take(size: int) -> bytes:
        data = file.read(size)
        if len(data) != size:
            msg = f"{path} ends within its header"
            raise ValueError(msg)
        return data

    magic = file.read(8)
    if magic[:4] != b"MCPL" or magic[7:] not in (b"L", b"B"):
        msg = f"{path} is not an MCPL file"
        raise ValueError(msg)
    if magic[4:7] != b"003":
        msg = (
            f"{path} has version {magic[4:7].decode('ascii', 'replace')} of the MCPL "
            "format, not 003"
        )
        raise ValueError(msg)
    order = "<" if magic[7:] == b"L" else ">"

    def number(kind: str):
        dtype = np.dtype(order + kind)
        return np.frombuffer(take(dtype.itemsize), dtype)[0].item()

    def array() -> bytes:
        return take(number("u4"))

    info: dict[str, Any] = {"particles": number("u8")}
    n_comments, n_blobs = number("u4"), number("u4")
    has_flags, has_polarization, single = (bool(number("u4")) for _ in range(3))
    info["pdg"] = number("i4")
    size = number("u4")
    info["weight"] = number("f8") if number("u4") else None
    array()  # name of the program
    info["comments"] = [array().decode("utf-8", "replace") for _ in range(n_comments)]
    for _ in range(2 * n_blobs):
        array()
    info["sums"] = {}
    for comment in info["comments"]:
        match = re.fullmatch(r"stat:sum:(\w+):\s*(\S+)\s*", comment)
        if match:
            value = float(match[2])
            info["sums"][match[1]] = None if value == -1 else value

    real = f"{order}f{4 if single else 8}"
    names = ["polx", "poly", "polz"] if has_polarization else []
    names += ["x", "y", "z", "p1", "p2", "ekin", "time"]
    names += ["weight"] if info["weight"] is None else []
    layout = [(name, real) for name in names]
    if not info["pdg"]:
        layout.append(("pdg", f"{order}i4"))
    if has_flags:
        layout.append(("userflags", f"{order}u4"))
    info["dtype"] = np.dtype(layout)
    if info["dtype"].itemsize != size:
        msg = f"{path} is damaged: its particles have {size} bytes"
        raise ValueError(msg)
    return info


def _read_mcpl(path: Path, start: int, stop: int | None) -> dict[str, np.ndarray]:
    with _open(path) as file:
        info = _mcpl_header(file, path)
        if info["particles"] == 0 and file.read(1):
            msg = (
                f"{path} has particles, but its header has none: the program that "
                "wrote it stopped early. Try mcpltool --repair"
            )
            raise ValueError(msg)
        table = _read_records(file, path, info["dtype"], info["particles"], start, stop)
    data = {name: table[name].astype(float) for name in table.dtype.names}
    for name in ("pdg", "userflags"):
        if name in data:
            data[name] = table[name].astype(np.int64)
    if info["pdg"]:
        data["pdg"] = np.full(len(table), info["pdg"])
    if info["weight"] is not None:
        data["weight"] = np.full(len(table), info["weight"])
    ekin = data.pop("ekin")
    direction = _unpack(data.pop("p1"), data.pop("p2"), np.signbit(ekin))
    return {
        "energy [MeV]": np.abs(ekin),
        **{f"{a} [cm]": data.pop(a) for a in "xyz"},
        **dict(zip(("dx", "dy", "dz"), direction)),
        "time [ms]": data.pop("time"),
        **data,
    }


def _read_records(
    file, path: Path, dtype: np.dtype, total: int, start: int, stop: int | None
) -> np.ndarray:
    first, last, _ = slice(start, stop).indices(total)
    count = max(last - first, 0)
    file.seek(first * dtype.itemsize, 1)
    data = file.read(count * dtype.itemsize)
    if len(data) != count * dtype.itemsize:
        msg = f"{path} ends before the last of its {total} particles"
        raise ValueError(msg)
    return np.frombuffer(data, dtype)


def _pack(d: Sequence[np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Two numbers and a sign for a unit vector: its two smaller components.

    The inverse of z marks the place of x or y when that is the largest one instead.
    """
    x, y, z = d
    ax, ay, az = np.abs(d)
    x_largest = (ax > ay) & (ax > az)
    y_largest = ~x_largest & (ay > az)
    with np.errstate(divide="ignore", over="ignore"):
        inverse = 1 / z
    first = np.where(x_largest, inverse, x)
    second = np.where(y_largest, inverse, y)
    largest = np.where(x_largest, x, np.where(y_largest, y, z))
    return first, second, largest < 0


def _unpack(first: np.ndarray, second: np.ndarray, negative: np.ndarray) -> list:
    x_largest = np.abs(first) > 1
    y_largest = ~x_largest & (np.abs(second) > 1)
    with np.errstate(divide="ignore", over="ignore"):
        x = np.where(x_largest, 1 / first, first)  # here z, if it is not the largest
        y = np.where(y_largest, 1 / second, second)
    largest = np.sqrt(np.clip(1 - x * x - y * y, 0, 1)) * np.where(negative, -1, 1)
    return [
        np.where(x_largest, largest, x),
        np.where(y_largest, largest, y),
        np.where(x_largest, x, np.where(y_largest, y, largest)),
    ]


def _write_mcpl(
    path: Path,
    columns: dict[str, np.ndarray],
    histories: float | None,
    single_precision: bool,
) -> None:
    codes = _pdg_codes(columns)
    missing = [name for name in ("energy", "x", "dx") if name not in columns]
    if missing or codes is None:
        names = {"energy": "energy", "x": "position", "dx": "direction"}
        lacks = [names[name] for name in missing] + (
            ["particle"] if codes is None else []
        )
        msg = (
            f"MCPL files need the {', '.join(lacks)} of each particle; add it, for "
            "example with ak.with_field(primaries, 'gamma', 'particle')"
        )
        raise ValueError(msg)
    n = len(codes)
    if np.any(columns["energy"] < 0):
        msg = "energies must not be negative"
        raise ValueError(msg)
    if np.any(codes == 0) or np.any(np.abs(codes) >= 2**31):
        msg = "MCPL files cannot store a PDG code of 0 or one of more than 32 bits"
        raise ValueError(msg)
    flags = columns.get("userflags")
    if "event" in columns:
        if flags is not None:
            msg = (
                "MCPL files have one place for both 'userflags' and the number of the "
                "event; leave one of them out"
            )
            raise ValueError(msg)
        flags = columns["event"]
    if flags is not None and n and (flags.min() < 0 or flags.max() >= 2**32):
        msg = (
            "numbers of events and user flags must be from 0 to 2^32 - 1 in MCPL files"
        )
        raise ValueError(msg)

    weights = np.asarray(columns.get("weight", np.ones(n)), dtype=float)
    same_weight = n > 0 and weights[0] != 0 and np.all(weights == weights[0])
    same_code = n > 0 and np.all(codes == codes[0])
    first, second, negative = _pack([columns[a] for a in ("dx", "dy", "dz")])
    energy = columns["energy"] / 1e3  # keV to MeV
    parts = [columns[a] for a in ("polx", "poly", "polz") if a in columns]
    polarized = bool(parts)
    parts += [columns[a] for a in "xyz"]
    parts += [first, second, np.where(negative, -1.0, 1.0) * energy]
    parts += [np.asarray(columns.get("time", np.zeros(n))) / 1e3]  # us to ms
    parts += [] if same_weight else [weights]
    real = "<f4" if single_precision else "<f8"
    layout = [(f"f{i}", real) for i in range(len(parts))]
    layout += [] if same_code else [("pdg", "<i4")]
    layout += [] if flags is None else [("userflags", "<u4")]
    table = np.zeros(n, layout)
    with np.errstate(over="ignore"):  # the inverse of a tiny z is infinite
        for i, part in enumerate(parts):
            table[f"f{i}"] = part
    if not same_code:
        table["pdg"] = codes
    if flags is not None:
        table["userflags"] = flags

    def array(text: str) -> bytes:
        data = text.encode()
        return np.array(len(data), "<u4").tobytes() + data

    comments = []
    if flags is not None and "event" in columns:
        comments.append(_EVENT_FLAGS)
    if histories is not None:
        # the program mcpltool adds up such numbers when it joins files
        value = f"{histories:24.15g}"
        value = value if float(value) == histories else f"{histories:24.17g}"
        comments.append(f"stat:sum:histories:{value}")
    head = [len(comments), 0, flags is not None, polarized, single_precision]
    with _open(path, "wb") as file:
        file.write(b"MCPL003L" + np.array(n, "<u8").tobytes())
        file.write(np.array(head, "<u4").tobytes())
        file.write(np.array(codes[0] if same_code else 0, "<i4").tobytes())
        file.write(np.array([table.dtype.itemsize, same_weight], "<u4").tobytes())
        if same_weight:
            file.write(np.array(weights[0], "<f8").tobytes())
        file.write(array("geant4_python_application"))
        file.write(b"".join(map(array, comments)))
        file.write(table.tobytes())


# --- IAEA phase spaces: report INDC(NDS)-0484 (2006) and the library that comes with it


def _partner(path: Path, suffix: str) -> Path:
    """The file of a pair with this ending, however its letters are written."""
    if path.suffix.lower() == suffix.lower():
        return path
    for other in sorted(path.parent.glob(f"{path.stem}.*")):
        if other.stem == path.stem and other.suffix.lower() == suffix.lower():
            return other
    return path.with_suffix(suffix)


def _iaea_header(path: Path) -> dict[str, Any]:
    if path.suffix.lower() not in (".iaeaheader", ".iaeaphsp"):
        msg = f"{path} must be an .IAEAheader or .IAEAphsp file"
        raise ValueError(msg)
    header_path = _partner(path, ".IAEAheader")
    text = header_path.read_text(encoding="utf-8", errors="replace")
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL)
    blocks: dict[str, list[str]] = {}
    lines: list[str] = []
    for raw in text.splitlines():
        line = raw.split("//", 1)[0].strip()
        if line.startswith("$"):
            lines = blocks.setdefault(line[1:].split(":", 1)[0].strip(), [])
        elif line:
            lines.append(line)

    def numbers(name: str) -> list[float]:
        try:
            return [float(line.split()[0]) for line in blocks[name]]
        except (KeyError, ValueError) as error:
            msg = f"{header_path} has no proper ${name}"
            raise ValueError(msg) from error

    def number(name: str) -> int:
        values = numbers(name)
        if not values:
            msg = f"{header_path} has an empty ${name}"
            raise ValueError(msg)
        return int(values[0])

    if number("FILE_TYPE") != 0:
        msg = f"{header_path} describes an event generator, not a list of particles"
        raise ValueError(msg)
    order = {1234: "<", 4321: ">"}.get(number("BYTE_ORDER"))
    contents = [int(value) for value in numbers("RECORD_CONTENTS")]
    if order is None or len(contents) < 9:
        msg = f"{header_path} has an unknown $BYTE_ORDER or $RECORD_CONTENTS"
        raise ValueError(msg)
    fields = ["x", "y", "z", "dx", "dy", "dz", "weight"]
    absent = [name for name, stored in zip(fields, contents) if not stored]
    values = numbers("RECORD_CONSTANT") if absent else []
    if len(values) < len(absent):
        msg = f"{header_path} lacks the $RECORD_CONSTANT of {', '.join(absent)}"
        raise ValueError(msg)
    layout = [("kind", "i1"), ("energy", f"{order}f4")]
    # dz is not in the record, but follows from the others and the sign of the kind
    layout += [(name, f"{order}f4") for name in fields if name not in (*absent, "dz")]
    layout += [(f"float{i}", f"{order}f4") for i in range(contents[7])]
    # whole numbers of kind 1 count the histories since the last one with a particle
    kinds = contents[9 + contents[7] :]
    layout += [
        ("histories" if kinds[i : i + 1] == [1] else f"long{i}", f"{order}i4")
        for i in range(contents[8])
    ]
    dtype = np.dtype(layout)
    # the library of the IAEA writes 4 bytes too few if dz is constant; the size of the
    # file is compared as well
    lengths = (dtype.itemsize, dtype.itemsize - 4 * ("dz" in absent))
    if number("RECORD_LENGTH") not in lengths:
        msg = (
            f"{header_path} is damaged: the $RECORD_LENGTH does not fit to the "
            f"$RECORD_CONTENTS, which make {dtype.itemsize} bytes"
        )
        raise ValueError(msg)
    return {
        "blocks": blocks,
        "histories": float(number("ORIG_HISTORIES")) or None,
        "particles": number("PARTICLES"),
        "constants": dict(zip(absent, values)),
        "dtype": dtype,
        "data": _partner(path, ".IAEAphsp"),
    }


def _read_iaea(path: Path, start: int, stop: int | None) -> dict[str, np.ndarray]:
    info = _iaea_header(path)
    size = info["data"].stat().st_size
    if size != info["particles"] * info["dtype"].itemsize:
        msg = (
            f"{info['data']} has {size} bytes, but its header tells of "
            f"{info['particles']} particles of {info['dtype'].itemsize} bytes"
        )
        raise ValueError(msg)
    with info["data"].open("rb") as file:
        table = _read_records(
            file, info["data"], info["dtype"], info["particles"], start, stop
        )
    kind = np.abs(table["kind"].astype(int))
    if np.any((kind < 1) | (kind > 5)):
        msg = f"{info['data']} has particles of an unknown kind"
        raise ValueError(msg)
    n = len(table)
    data = {
        name: (
            np.full(n, info["constants"][name])
            if name in info["constants"]
            else table[name].astype(float)
        )
        for name in ("x", "y", "z", "dx", "dy", "weight")
    }
    if "dz" in info["constants"]:
        dz = np.full(n, info["constants"]["dz"])
    else:
        dz = np.sqrt(np.clip(1 - data["dx"] ** 2 - data["dy"] ** 2, 0, 1))
        dz = np.where(table["kind"] < 0, -dz, dz)
    if "histories" in table.dtype.names:
        starts = table["histories"] > 0
    else:  # the sign marks the first particle of a history
        starts = table["energy"] < 0
    columns = {
        "energy [MeV]": np.abs(table["energy"].astype(float)),
        **{f"{a} [cm]": data[a] for a in "xyz"},
        "dx": data["dx"],
        "dy": data["dy"],
        "dz": dz,
        "weight": data["weight"],
        "pdg": np.array(_IAEA_PARTICLES)[kind],
    }
    if np.any(starts):
        columns["event"] = np.cumsum(starts)
    return columns
