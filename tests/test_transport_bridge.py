from __future__ import annotations

import math
import os
import warnings

import numpy as np
import pytest

from geant4_python_application import transport as mc
from geant4_python_application.transport.gdml import read_gdml
from geant4_python_application.transport.handoff import (
    Handoff,
    entering,
    from_events,
    to_primaries,
)
from geant4_python_application.transport.materials import atomic_mass


def _geant4():
    """The Geant4 side of the package, unless it is missing or needs a download."""
    g4 = pytest.importorskip("geant4_python_application")
    if not hasattr(g4, "Application"):
        pytest.skip("built without Geant4")
    datasets = pytest.importorskip("geant4_python_application.files.datasets")
    if not datasets.check_datasets():
        pytest.skip("the Geant4 datasets are not installed")
    return g4


needs_data = pytest.mark.skipif(
    not os.environ.get("OPENMC_CROSS_SECTIONS"),
    reason="OPENMC_CROSS_SECTIONS is not set",
)


def _document(solids, structure, define="", materials=""):
    return f"""<?xml version="1.0" encoding="utf-8"?>
<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
<define>{define}</define><materials>{materials}</materials>
<solids>{solids}</solids><structure>{structure}</structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""


def _volume(name, solid, material, *children):
    return (
        f'<volume name="{name}"><materialref ref="{material}"/>'
        f'<solidref ref="{solid}"/>{"".join(children)}</volume>'
    )


def _place(name, volume, position=(0, 0, 0), rotation=(0, 0, 0)):
    x, y, z = position
    a, b, c = rotation
    return (
        f'<physvol name="{name}"><volumeref ref="{volume}"/>'
        f'<position unit="mm" x="{x}" y="{y}" z="{z}"/>'
        f'<rotation unit="deg" x="{a}" y="{b}" z="{c}"/></physvol>'
    )


WORLD = '<box name="W" x="600" y="600" z="600"/>'
_FULL = 'deltaphi="360" aunit="deg"'
_SHAPES = {
    "box": '<box name="box" x="80" y="50" z="120"/>',
    "tube": '<tube name="tube" rmin="1" rmax="4" z="9" startphi="30" deltaphi="100" '
    'aunit="deg" lunit="cm"/>',
    "wide": '<tube name="wide" rmax="40" z="90" startphi="-50" deltaphi="250" '
    'aunit="deg"/>',
    "cone": '<cone name="cone" rmin1="5" rmax1="45" rmin2="15" rmax2="20" z="100" '
    'deltaphi="2*pi" aunit="rad"/>',
    "sphere": '<sphere name="sphere" rmin="20" rmax="50" startphi="10" '
    'deltaphi="300" starttheta="35" deltatheta="110" aunit="deg"/>',
    "orb": '<orb name="orb" r="4.5" lunit="cm"/>',
    "trd": '<trd name="trd" x1="40" x2="90" y1="70" y2="20" z="80"/>',
}
_TURNS = [(30, 40, 50), (-20, 75, 10), (90, 0, 0), (0, 33, -64), (45, 45, 45)]
_SPOTS = [(x, y, z) for z in (-110, 110) for x in (-110, 110) for y in (-110, 110)]

SHAPES = _document(
    WORLD + '<box name="M" x="420" y="420" z="440"/>' + "".join(_SHAPES.values()),
    "".join(_volume(f"v_{k}", k, "G4_WATER") for k in _SHAPES)
    + _volume(
        "Mother",
        "M",
        "G4_Al",
        *(_place(k, f"v_{k}", _SPOTS[i], _TURNS[i % 5]) for i, k in enumerate(_SHAPES)),
    )
    + _volume(
        "World", "W", "G4_AIR", _place("mother", "Mother", (12, -7, 20), (3, -5, 8))
    ),
)

BOOLEANS = _document(
    WORLD
    + f"""<box name="b" x="a" y="2*a" z="len"/><orb name="o" r="50"/>
<tube name="t" rmin="a/10" rmax="a/3" z="3*a" {_FULL}/>
<cone name="c" rmax1="a" rmax2="0" z="tall" {_FULL}/>
<box name="h" x="280" y="260" z="260"/>
<subtraction name="sub"><first ref="b"/><second ref="t"/>
 <positionref ref="shift"/><rotationref ref="turn"/></subtraction>
<union name="uni"><first ref="b"/><second ref="c"/>
 <position unit="mm" x="25" y="10" z="20"/>
 <rotation unit="deg" x="70" y="20" z="-40"/></union>
<intersection name="int"><first ref="o"/><second ref="b"/>
 <position x="20" y="10" z="5"/><rotation x="0.3" y="0.2" z="-pi/7"/></intersection>
<subtraction name="nest"><first ref="uni"/><second ref="sub"/>
 <position x="15" y="-25" z="30"/><rotation unit="deg" x="10" y="100" z="35"/>
 <firstposition x="5" y="6" z="7"/>
 <firstrotation unit="deg" x="15" y="25" z="35"/></subtraction>""",
    _volume("vsub", "sub", "G4_WATER")
    + _volume("vint", "int", "G4_Pb")
    + _volume("vnest", "nest", "G4_WATER")
    + _volume(
        "holder", "h", "G4_Al", _place("nest", "vnest", (20, 10, 0), (33, -12, 71))
    )
    + _volume(
        "World",
        "W",
        "G4_AIR",
        _place("sub", "vsub", (-200, -190, 100), (10, 20, 30)),
        _place("int", "vint", (-190, 200, -190), (0, 45, 90)),
        _place("holder", "holder", (60, 20, -10), (12, 34, 56)),
        _place("", "vint", (0, -230, -230)),
    ),
    """<constant name="a" value="60"/>
<quantity name="len" type="length" value="12" unit="cm"/>
<expression name="tall">2*a+(3-1)^2</expression>
<position name="shift" unit="cm" x="1" y="a/40" z="-2"/>
<rotation name="turn" unit="deg" x="25" y="-35" z="60"/>""",
)

# faces of neighbours, mothers and the world coincide, also after rotations
TOUCHING = _document(
    f"""<tube name="W" rmax="300" z="600" {_FULL}/><box name="s" x="100" y="100" z="100"/>
<box name="r" x="300" y="100" z="100"/><tube name="rod" rmax="50" z="100" {_FULL}/>
<tube name="lid" rmax="300" z="100" {_FULL}/>""",
    _volume("rodv", "rod", "G4_Fe")
    + _volume("cube", "s", "G4_WATER", _place("rod", "rodv"))
    + _volume(
        "row",
        "r",
        "G4_Pb",
        _place("left", "cube", (-100, 0, 0)),
        _place("middle", "cube", (0, 0, 0), (90, 0, 0)),
        _place("right", "cube", (100, 0, 0), (0, 90, 0)),
    )
    + _volume("lidv", "lid", "G4_Al")
    + _volume(
        "World",
        "W",
        "G4_AIR",
        _place("lid", "lidv", (0, 0, 250)),
        *(
            _place(f"row{i}", "row", (0, 100 * i - 100, -250), (0, 0, 180 * (i % 2)))
            for i in range(3)
        ),
        _place("tilted", "row", (0, 0, 0), (0, 30, 15)),
    ),
)


def _void(geometry):
    """The geometry without materials, in which particles fly straight."""
    for cell in geometry.cells:
        cell.fill = None
    return geometry


def _fly(geometry, positions, directions, **kwargs):
    simulation = mc.Simulation(
        geometry.cells,
        mc.Source.particles(positions, directions, energy=0),
        particle="multigroup",
        **kwargs,
    )
    return simulation, simulation.run(len(positions))


def _isotropic(rng, n):
    u = rng.normal(size=(n, 3))
    return u / np.linalg.norm(u, axis=1)[:, None]


def test_basic_gdml():
    geometry = read_gdml(
        _document(
            '<box name="W" x="1000" y="1000" z="1000"/>'
            '<box name="b" x="50" y="50" z="50" lunit="cm"/>',
            _volume("inner", "b", "G4_WATER")
            + _volume("World", "W", "G4_AIR", _place("box", "inner")),
        )
    )
    assert [c.name for c in geometry.cells] == ["World_PV", "box"]
    assert [c.volume for c in geometry.cells] == pytest.approx([875000, 125000])
    water = geometry.materials["G4_WATER"]
    assert geometry.cell("box").fill is water
    assert water.density == 1.0
    assert water.atom_densities["H"] == pytest.approx(0.066855, rel=1e-3)
    with pytest.raises(KeyError, match="World_PV, box"):
        geometry.cell("nothing")


@pytest.mark.parametrize(
    "text", [SHAPES, BOOLEANS, TOUCHING], ids=["shapes", "booleans", "touching"]
)
def test_no_gaps_or_overlaps(text):
    rng = np.random.default_rng(1)
    geometry = _void(read_gdml(text))
    n = 20000
    positions = (rng.random((n, 3)) - 0.5) * (42, 42, 59.9)  # cm
    tally = mc.Tally.cell(geometry.cells)
    simulation, result = _fly(geometry, positions, _isotropic(rng, n), tallies=[tally])
    assert result.counters["lost"] == 0
    for r in positions[:3000].tolist():
        assert len(simulation.engine.containing_cells(r)) == 1


def test_volumes_from_chords():
    """In a uniform isotropic flux the mean chord is proportional to the volume."""
    rng = np.random.default_rng(2)
    geometry = _void(read_gdml(SHAPES))
    cells = geometry.cells[1:]
    volumes = np.array([c.volume for c in cells])
    for c in cells:
        c.volume = None
    n, r = 400_000, 29.9
    a = _isotropic(rng, n)  # cosine distribution on a sphere around the shapes
    mu = np.sqrt(rng.random(n))[:, None]
    b = np.cross(a, _isotropic(rng, n))
    b /= np.linalg.norm(b, axis=1)[:, None]
    tally = mc.Tally.cell(cells[1:])
    _, result = _fly(geometry, r * a, -a * mu + b * np.sqrt(1 - mu**2), tallies=[tally])
    found = result[tally]
    z = (found.mean * math.pi * r**2 - volumes[1:]) / (found.std_dev * math.pi * r**2)
    assert np.abs(z).max() < 4


@pytest.mark.parametrize(
    "text", [SHAPES, BOOLEANS, TOUCHING], ids=["shapes", "booleans", "touching"]
)
def test_geometry_matches_geant4(text):
    """Geantinos: every step in Geant4 lies in the native cell of the same name."""
    g4 = _geant4()
    ak = pytest.importorskip("awkward")

    n, rng = 500, np.random.default_rng(3)
    r, u = (rng.random((n, 3)) - 0.5) * (42, 42, 59.9), _isotropic(rng, n)
    primaries = ak.Array(
        [
            {
                "particle": "geantino",
                "energy": 1000.0,
                "position": dict(zip("xyz", a)),
                "direction": dict(zip("xyz", b)),
            }
            for a, b in zip(r.tolist(), u.tolist())
        ]
    )
    with g4.Application(gdml=text, seed=1) as app:
        steps = app.run(primaries).track.step
    geometry = _void(read_gdml(text))
    names = [c.name for c in geometry.cells]
    tally = mc.Tally.cell(geometry.cells)
    simulation, result = _fly(geometry, r, u, tallies=[tally])

    chords = dict.fromkeys(names, 0.0)
    checked = 0
    for event in range(n):
        volumes = ak.to_list(steps.volume[event][0])
        points = np.stack(
            [ak.to_numpy(steps.position[x][event][0]) for x in "xyz"], axis=1
        )
        for name, a, b in zip(volumes[1:], points[:-1] / 10, points[1:] / 10):
            length = float(np.linalg.norm(b - a))
            chords[name] += length
            if length > 1e-6:
                found = simulation.engine.containing_cells(tuple((a + b) / 2))
                assert [names[i] for i in found] == [name]
                checked += 1
    assert checked > n
    native = dict.fromkeys(names, 0.0)
    for name, volume, mean in zip(
        names, (c.volume or 1.0 for c in geometry.cells), result[tally].mean
    ):
        native[name] += mean * volume * n
    for name, chord in chords.items():
        assert native[name] == pytest.approx(chord, abs=1e-4)


def test_materials():
    text = _document(
        '<box name="W" x="100" y="100" z="100"/><box name="b" x="5" y="5" z="5"/>',
        "".join(
            _volume(f"v{i}", "b", name)
            for i, name in enumerate(("fuel", "wet", "blend", "G4_CONCRETE"))
        )
        + _volume(
            "World",
            "W",
            "G4_Galactic",
            *(_place(f"p{i}", f"v{i}", (10 * i, 0, 0)) for i in range(4)),
        ),
        materials="""<isotope name="u5" Z="92" N="235"><atom value="235.04"/></isotope>
<isotope name="u8" Z="92" N="238"><atom value="238.05"/></isotope>
<element name="U20" Z="92"><fraction n="0.2" ref="u5"/><fraction n="0.8" ref="u8"/></element>
<element name="Ox" Z="8"><atom value="15.999"/></element>
<element name="Hy" Z="1"><atom value="1.008" unit="g/mole"/></element>
<material name="fuel"><D value="10.4"/><composite n="1" ref="U20"/>
 <composite n="2" ref="Ox"/></material>
<material name="wet"><T value="350" unit="K"/><D value="980" unit="kg/m3"/>
 <fraction n="0.112" ref="Hy"/><fraction n="0.888" ref="Ox"/></material>
<material name="blend"><D value="3"/><fraction n="0.4" ref="wet"/>
 <fraction n="0.6" ref="G4_Pb"/></material>""",
    )
    geometry = read_gdml(text)
    assert geometry.cell("World_PV").fill is None
    fuel, wet, blend, concrete = (geometry.cell(f"p{i}").fill for i in range(4))
    atoms = fuel.atom_densities
    assert atoms["U235"] / (atoms["U235"] + atoms["U238"]) == pytest.approx(0.2)
    assert atoms["O"] / (atoms["U235"] + atoms["U238"]) == pytest.approx(2)
    assert (wet.density, wet.temperature) == (pytest.approx(0.98), 350)

    def weights(material):
        grams = {k: n * atomic_mass(k) for k, n in material.atom_densities.items()}
        return {k: x / sum(grams.values()) for k, x in grams.items()}

    assert weights(blend) == pytest.approx(
        {"H": 0.4 * 0.112, "O": 0.4 * 0.888, "Pb": 0.6}, rel=1e-3
    )
    assert weights(concrete)["Fe"] == pytest.approx(0.014)


@pytest.mark.parametrize(
    ("text", "error", "match"),
    [
        (
            '<!DOCTYPE g [<!ENTITY x SYSTEM "file:///etc/passwd">]><gdml>&x;</gdml>',
            ValueError,
            "DOCTYPE",
        ),
        ("<gdml/>", ValueError, "<setup>"),
        ("<html/>", ValueError, "expected a <gdml>"),
        ("<gdml>", ValueError, "neither GDML text"),
        (
            _document(
                WORLD + '<polycone name="p"/>',
                _volume("v", "p", "G4_WATER")
                + _volume("World", "W", "G4_AIR", _place("x", "v")),
            ),
            NotImplementedError,
            "polycone.*'p'",
        ),
        (
            _document(
                WORLD + f'<tube name="t" rmin="1" rmax="2" z="1" {_FULL}/>'
                '<subtraction name="S"><first ref="W"/><second ref="t"/></subtraction>',
                _volume("World", "S", "G4_AIR"),
            ),
            NotImplementedError,
            "world volume",
        ),
        (
            _document(WORLD, _volume("World", "W", "G4_KEVLAR")),
            ValueError,
            "G4_KEVLAR",
        ),
    ],
)
def test_unsupported_gdml(text, error, match):
    with pytest.raises(error, match=match):
        read_gdml(text)


@pytest.mark.parametrize(
    "expression", ["__import__('os').getcwd()", "(1).real", "9^9^9^9", "x", "1/0"]
)
def test_expressions_are_not_executed(expression):
    text = _document(
        f'<box name="W" x="{expression}" y="1" z="1"/>',
        _volume("World", "W", "G4_AIR"),
    )
    with pytest.raises(ValueError, match="cannot evaluate"):
        read_gdml(text)


def test_exponential_geometry_is_refused():
    solids = WORLD + "".join(
        f'<union name="u{i + 1}"><first ref="{f"u{i}" if i else "W"}"/>'
        f'<second ref="{f"u{i}" if i else "W"}"/></union>'
        for i in range(40)
    )
    with pytest.raises(ValueError, match="more than"):
        read_gdml(_document(solids, _volume("World", "W", "G4_AIR")))


# Handing particles over ------------------------------------------------------


def _crossings(rng, histories):
    """Up to four weighted crossings per history, and their exact total score."""
    history = np.repeat(np.arange(histories), rng.integers(0, 5, histories))
    n = len(history)
    out = np.zeros(
        n,
        dtype=[
            ("position", float, 3),
            ("direction", float, 3),
            ("energy", float),
            ("weight", float),
            ("surface", int),
            ("history", np.int64),
        ],
    )
    out["position"], out["direction"] = rng.random((n, 3)), _isotropic(rng, n)
    out["energy"] = 1e6 * rng.random(n)
    out["weight"], out["history"] = 10 ** rng.uniform(-3, 0, n), history
    return out


@pytest.mark.parametrize("group", [False, True])
def test_comb_is_unbiased(group):
    pytest.importorskip("awkward")
    rng = np.random.default_rng(5)
    crossings = _crossings(rng, 300)
    exact = float(crossings["weight"] @ crossings["energy"]) / 300
    found = []
    for seed in range(400):
        h = to_primaries(crossings, 100, seed, histories=300, group=group)
        scores = np.bincount(
            np.searchsorted(h.history, crossings["history"][h.crossing])
            if group
            else np.arange(100),
            crossings["energy"][h.crossing],
        )
        mean = float(h.per_source_particle(scores).mean)
        assert mean == pytest.approx(scores.mean() / h.source_particles_per_event)
        found.append(mean)
    error = np.std(found, ddof=1) / math.sqrt(len(found))
    assert abs(np.mean(found) - exact) < 4 * error


def test_handoff_errors_are_honest():
    """The estimated error equals the spread of independent repetitions."""
    pytest.importorskip("awkward")
    rng = np.random.default_rng(6)
    means, errors = [], []
    for _ in range(300):
        crossings = _crossings(rng, 400)
        h = to_primaries(crossings, 300, rng, histories=400)
        x = h.per_source_particle(crossings["energy"][h.crossing])
        means.append(float(x.mean))
        errors.append(float(x.std_dev))
    assert np.std(means, ddof=1) == pytest.approx(np.mean(errors), rel=0.2)


def test_primaries_layout():
    ak = pytest.importorskip("awkward")
    crossings = _crossings(np.random.default_rng(7), 50)
    crossings["weight"] = 1.0
    h = to_primaries(crossings, histories=50, particle="neutron", group=True)
    # unit weights pass through unchanged
    assert np.array_equal(h.crossing, np.arange(len(crossings)))
    assert np.array_equal(h.history, np.unique(crossings["history"]))
    assert h.source_particles_per_event == pytest.approx(50 / len(h))
    flat = ak.flatten(h.primaries.primaries, axis=1)
    assert set(ak.to_list(flat.particle)) == {"neutron"}
    assert np.allclose(ak.to_numpy(flat.energy), crossings["energy"] / 1e3)
    assert np.allclose(ak.to_numpy(flat.position.y), crossings["position"][:, 1])
    assert np.allclose(ak.to_numpy(flat.direction.z), crossings["direction"][:, 2])
    assert len(to_primaries(crossings, 7, histories=50)) == 7


def _absorber(record, **kwargs):
    material = mc.MultigroupMaterial("m", 1.0, [[0.5]])
    ball, wall = mc.Sphere(1.0), mc.Sphere(3.0, boundary="vacuum")
    inner, outer = mc.Cell(-ball, material), mc.Cell(+ball & -wall, material)
    simulation = mc.Simulation(
        [inner, outer],
        mc.Source.point((2.0, 0, 0), energy=0),
        particle="multigroup",
        record=[ball] if record else [],
        **kwargs,
    )
    return simulation, inner


def test_entering_and_refusals():
    simulation, inner = _absorber(record=True)
    simulation.run(4000)
    crossings = simulation.crossings()
    chosen = entering(simulation, inner)
    inwards = (crossings["position"] * crossings["direction"]).sum(axis=1) < 0
    assert 0 < len(chosen) < len(crossings)
    assert np.array_equal(chosen, crossings[inwards])
    with pytest.raises(ValueError, match="multigroup"):
        to_primaries(simulation)
    with pytest.raises(ValueError, match="histories"):
        to_primaries(chosen)
    with pytest.raises(ValueError, match="no crossings"):
        to_primaries(chosen[:0], histories=10)

    full, inner = _absorber(record=True, max_records=10)
    full.run(4000)
    with pytest.raises(ValueError, match="max_records"):
        to_primaries(full)
    with pytest.raises(ValueError, match="max_records"):
        entering(full, inner)
    with pytest.raises(ValueError, match="not recorded"):
        entering(*_absorber(record=False))


SHIELD = _document(
    '<box name="W" x="1000" y="1000" z="600"/><box name="s" x="400" y="400" z="60"/>'
    f'<tube name="c" rmax="60" z="100" {_FULL}/>',
    _volume("sv", "s", "G4_Fe")
    + _volume("cv", "c", "G4_SODIUM_IODIDE")
    + _volume(
        "World",
        "W",
        "G4_Galactic",
        _place("shield", "sv", (0, 0, 30)),
        _place("crystal", "cv", (0, 0, 130)),
    ),
)


def _deposit(events):
    ak = pytest.importorskip("awkward")
    steps = events.track.step
    inside = steps.energy[steps.volume == "crystal"]
    return ak.to_numpy(ak.sum(ak.sum(inside, axis=2), axis=1))


@needs_data
def test_hybrid_matches_geant4():
    """Shield by the native engine and detector by Geant4, against Geant4 alone."""
    g4 = _geant4()
    geometry = read_gdml(SHIELD)
    back = next(
        s
        for s in geometry.cell("shield").region.surfaces
        if isinstance(s, mc.Plane) and abs(s.offset - 6) < 1e-9
    )
    back.boundary = "vacuum"  # the native geometry ends here
    whole = {id(c): (c.region, c.volume) for c in geometry.cells}
    for cell in geometry.cells:
        cell.region, cell.volume = cell.region & -back, None
    simulation = mc.Simulation(
        geometry.cells,
        mc.Source.point((0, 0, -1), direction=(0, 0, 1), energy=1e6),
        record=[back],
        survival_biasing=True,
    )
    simulation.run(40000)
    handoff = to_primaries(simulation, 6000, 1)
    assert isinstance(handoff, Handoff)

    fields = {
        "id",
        "track_id",
        "track_parent_id",
        "track_particle",
        "track_initial_time",
        "step_time",
        "step_volume",
        "step_volume_post",
        "step_energy",
        "step_position",
        "step_momentum",
        "step_track_kinetic_energy",
    }
    with g4.Application(gdml=SHIELD, seed=1) as app:
        app.set_event_fields(fields)
        hybrid = handoff.per_source_particle(_deposit(app.run(handoff.primaries)))
        app.generator.particle("gamma").energy(1, "MeV")
        app.generator.position(0, 0, -1, "cm").direction(0, 0, 1)
        events = app.run(8000)
    analog = _deposit(events)
    error = math.hypot(float(hybrid.std_dev), analog.std() / math.sqrt(len(analog)))
    # the photon data of both codes differ by up to 3% behind iron
    allowed = 4 * error + 0.03 * analog.mean()
    assert abs(float(hybrid.mean) - analog.mean()) < allowed

    # and back: what enters the crystal in Geant4, deposited by the native engine
    back.boundary = "transmission"
    for cell in geometry.cells:
        cell.region, cell.volume = whole[id(cell)]
    source = from_events(events, "crystal")
    with pytest.raises(ValueError, match="no photon enters"):
        from_events(events, "nowhere")
    crystal = geometry.cell("crystal")
    crystal.volume = None
    heating = mc.Tally.cell(crystal, "heating")
    native = mc.Simulation(geometry.cells, source, tallies=[heating])
    deposit = native.run(100_000)[heating].total
    spread = 4 * analog.std() / math.sqrt(len(analog))
    assert abs(float(deposit.mean) / 1e3 - analog.mean()) < spread


def test_from_events_needs_fields():
    ak = pytest.importorskip("awkward")
    events = ak.Array({"track": {"particle": [["gamma"]]}})
    with pytest.raises(ValueError, match="step_volume"):
        from_events(events, "x")


def test_atomic_mass_warning():
    text = _document(
        WORLD,
        _volume("World", "W", "heavy"),
        materials='<material name="heavy" Z="3"><D value="0.5"/><atom value="6.02"/>'
        "</material>",
    )
    with pytest.warns(UserWarning, match="list the isotopes"):
        read_gdml(text)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        read_gdml(text.replace("6.02", "6.94"))


def _stack(*sizes):
    """A mother that is exactly filled by slabs (mm)."""
    solids = [f'<box name="m" x="1.7" y="1.3" z="{sum(sizes)!r}"/>']
    solids += [
        f'<box name="s{i}" x="1.7" y="1.3" z="{z}"/>' for i, z in enumerate(sizes)
    ]
    volumes, placed, bottom = [], [], -sum(sizes) / 2
    for i, z in enumerate(sizes):
        volumes.append(_volume(f"v{i}", f"s{i}", "G4_Fe"))
        placed.append(_place(f"p{i}", f"v{i}", (0, 0, bottom + z / 2)))
        bottom += z
    return _document(
        "".join(solids), "".join(volumes) + _volume("World", "m", "G4_AIR", *placed)
    )


@pytest.mark.parametrize(
    "sizes", [(1, 2, 3), (0.1, 0.2, 0.3), (1.5, 3.3, 2.7), (2.2, 4.2, 2.1, 2.8, 0.2)]
)
def test_mother_filled_by_its_daughters(sizes):
    cells = read_gdml(_stack(*sizes)).cells
    assert cells[0].volume is None
    volumes = [c.volume for c in cells[1:]]
    assert volumes == pytest.approx([1.7 * 1.3 * z / 1e3 for z in sizes])


def _mean_chord(solid, r):
    """Ratio of the volume from the mean chord to the one the reader states."""
    text = _document(
        WORLD + solid,
        _volume("v", "s", "G4_Fe")
        + _volume("World", "W", "G4_AIR", _place("p", "v", rotation=(0.3, 0.7, 0.2))),
    )
    geometry = read_gdml(text)
    cell = geometry.cell("p")
    for c in geometry.cells:
        c.fill = None
    volume, cell.volume = cell.volume, None
    n, rng = 20_000, np.random.default_rng(5)
    x = rng.normal(size=(n, 3))
    x /= np.linalg.norm(x, axis=1)[:, None]
    a = np.cross(x, np.where(np.abs(x[:, :1]) < 0.9, [[1.0, 0, 0]], [[0, 1.0, 0]]))
    a /= np.linalg.norm(a, axis=1)[:, None]
    phi, mu = 2 * np.pi * rng.random(n), np.sqrt(rng.random(n))
    side = a * np.cos(phi)[:, None] + np.cross(x, a) * np.sin(phi)[:, None]
    u = -x * mu[:, None] + side * np.sqrt(1 - mu**2)[:, None]
    flux = mc.Tally.cell(cell)
    result = mc.Simulation(
        geometry.cells,
        mc.Source.particles(r * x, u),
        particle="multigroup",
        tallies=[flux],
    ).run(n)
    assert result.counters["lost"] == 0
    return result[flux].mean.item() * math.pi * r**2 / volume


@pytest.mark.parametrize(
    "theta", ["1.57079632679", "1.5707963268", "1.5707963", "pi/2"]
)
def test_hemisphere_with_a_rounded_angle(theta):
    solid = f'<sphere name="s" rmax="20" deltaphi="2*pi" deltatheta="{theta}"/>'
    assert _mean_chord(solid, 2.5) == pytest.approx(1, abs=0.05)


@pytest.mark.parametrize("taper", [0, 1e-7, 1e-5, 1e-3, 1])
def test_nearly_cylindrical_cone(taper):
    solid = f'<cone name="s" rmax1="10" rmax2="{10 + taper}" z="30" {_FULL}/>'
    assert _mean_chord(solid, 2.5) == pytest.approx(1, abs=0.05)


@pytest.mark.parametrize("sizes", [(1, 2), (1, 4), (3, 5), (10, 11)])
def test_touching_cones_share_a_surface(sizes):
    """Rounding puts the slope of 45 degree cones on either side of 1."""
    a, b = sizes
    solids = "".join(
        f'<cone name="{n}" rmax1="{r1}" rmax2="{r2}" z="{r2 - r1}" {_FULL}/>'
        for n, r1, r2 in (("a", 10, 10 + a), ("b", 10 + a, 10 + a + b))
    )
    placed = _place("a", "va", (0, 0, a / 2)), _place("b", "vb", (0, 0, a + b / 2))
    structure = (
        _volume("va", "a", "G4_Fe")
        + _volume("vb", "b", "G4_Fe")
        + _volume("World", "W", "G4_AIR", *placed)
    )
    cells = read_gdml(_document(WORLD + solids, structure)).cells
    cones = {id(s) for c in cells for s in c.region.surfaces if isinstance(s, mc.Cone)}
    assert len(cones) == 1


def test_names_and_setups_like_geant4():
    box = '<box name="b" x="10" y="10" z="10"/>'
    iron = (
        '<element name="Iron" Z="26"><atom value="55.845"/></element>'
        '<element name="C" Z="6"><atom value="12.011"/></element>'
        '<material name="Iron"><D value="7"/><fraction n="0.9" ref="Iron"/>'
        '<fraction n="0.1" ref="C"/></material>'
        '<material name="mix"><D value="5"/><fraction n="1" ref="Iron"/></material>'
    )
    structure = (
        _volume("a", "b", "Iron")
        + _volume("c", "b", "mix")
        + _volume(
            "World", "W", "G4_AIR", _place("pa", "a"), _place("pc", "c", (30, 0, 0))
        )
    )
    text = _document(WORLD + box, structure, materials=iron)
    materials = read_gdml(text).materials
    assert set(materials["Iron"].atom_densities) == {"Fe", "C"}
    assert set(materials["mix"].atom_densities) == {"Fe"}

    steel = "".join(
        f'<material name="Steel0x{i}" Z="{z}"><D value="{z}"/><atom value="{m}"/></material>'
        for i, (z, m) in enumerate(((26, 55.845), (13, 26.982)))
    )
    clash = structure.replace("Iron", "Steel0x0").replace("mix", "Steel0x1")
    with pytest.raises(ValueError, match="two different materials are called 'Steel'"):
        read_gdml(_document(WORLD + box, clash, materials=steel))

    setup = '<setup name="{}" version="1.0"><world ref="{}"/></setup>'
    head, _, _ = text.partition("<setup")
    two = (
        head + setup.format("Test", "a") + setup.format("Default", "World") + "</gdml>"
    )
    assert len(read_gdml(two).cells) == 3
    with pytest.raises(ValueError, match="several setups"):
        read_gdml(two.replace("Default", "Other"))
    with pytest.raises(ValueError, match="chained powers"):
        read_gdml(text.replace('x="10"', 'x="2^3^2"'))


def test_from_events_counts_first_entries():
    """A photon that comes back, or comes from a hole inside, is not a new one."""
    ak = pytest.importorskip("awkward")

    def track(i, parent, volumes, particle="gamma", born=0.0):
        n = len(volumes) - 1
        x = [{"x": 10.0 * k + i, "y": 0.0, "z": 0.0} for k in range(n)]
        steps = [
            {
                "volume": volumes[k],
                "volume_post": volumes[k + 1],
                "position": x[k],
                "momentum": {"px": 1.0, "py": 0.0, "pz": 0.0},
                "track_kinetic_energy": 100.0 + i,
                "time": born + k + 1.0,
            }
            for k in range(n)
        ]
        return {
            "id": i,
            "parent_id": parent,
            "particle": particle,
            "initial_time": born,
            "step": steps,
        }

    events = ak.Array(
        {
            "track": [
                [
                    track(1, 0, ["W", "crystal", "hole", "crystal", "W", "crystal"]),
                    track(2, 1, ["W", "crystal"], born=2.0),
                    track(3, 0, ["W", "hole", "crystal"]),
                    track(4, 0, ["W", "crystal"], "e-"),
                ],
                # born before its parent enters
                [
                    track(1, 0, ["W", "W", "crystal"]),
                    track(2, 1, ["W", "crystal"], born=1.0),
                ],
            ]
        }
    )
    whole = from_events(events, ["crystal", "hole"])._arrays
    assert whole[2].tolist() == [101e3, 103e3, 101e3, 102e3]
    assert whole[0][:, 0].tolist() == [0.1, 0.3, 1.1, 0.2]
    assert whole[3].tolist() == [2.0] * 4
    only = from_events(events, "crystal")._arrays
    assert only[0][:, 0].tolist() == [0.1, 1.3, 1.1, 0.2]


def test_from_events_with_copies_made_at_the_entry():
    """A split at the very face of the volume: the parent stood for all of them."""
    ak = pytest.importorskip("awkward")

    def track(i, parent, born, volumes, times, weights):
        n = len(times)
        steps = [
            {
                "volume": volumes[k],
                "volume_post": volumes[k + 1],
                "position": {"x": 1.0 * i, "y": 0.0, "z": 0.0},
                "momentum": {"px": 1.0, "py": 0.0, "pz": 0.0},
                "track_kinetic_energy": 100.0,
                "time": times[k],
                "weight": weights[k],
            }
            for k in range(n)
        ]
        return {
            "id": i,
            "parent_id": parent,
            "particle": "gamma",
            "initial_time": born,
            "step": steps,
        }

    back = ["crystal", "W", "crystal"]
    events = ak.Array(
        {
            "track": [
                [
                    track(1, 0, 0.0, ["W", *back], [1.0, 2.0, 3.0], [0.8, 0.4, 0.4]),
                    track(2, 1, 1.0, back, [2.0, 3.0], [0.4, 0.4]),
                ]
            ]
        }
    )
    source = from_events(events, "crystal")
    positions, _, _, weights = source._arrays
    assert positions[:, 0].tolist() == [0.1]
    assert weights.tolist() == [0.8]


def test_handoff_after_a_checkpoint(tmp_path):
    pytest.importorskip("awkward")
    first, _ = _absorber(record=True)
    first.run(4000)
    first.save(tmp_path / "checkpoint")
    second, _ = _absorber(record=True)
    second.load(tmp_path / "checkpoint")
    second.run(1000)
    handoffs = [to_primaries(s, 500, 1, particle="photon") for s in (first, second)]
    per_event = [h.source_particles_per_event for h in handoffs]
    assert handoffs[1].histories == 5000
    assert per_event[0] == pytest.approx(per_event[1], rel=0.1)
