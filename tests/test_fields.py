"""Field maps, moving volumes, user cross sections and decay data."""

from __future__ import annotations

import awkward as ak
import numpy as np
import pytest

import geant4_python_application as g4
from geant4_python_application import fields, motion

VACUUM = """<gdml><define/><materials/><solids>
<box name="W" x="2000" y="2000" z="2000"/></solids><structure>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/></volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""


def primaries(n=1, **values):
    record = {
        "particle": "proton",
        "energy": 1e4,
        "position": {"x": 0.0, "y": 0.0, "z": 0.0},
        "direction": {"x": 1.0, "y": 0.0, "z": 0.0},
        **values,
    }
    return ak.Array([record] * n)


def exits(app, source):
    """Position (cm), direction and energy (keV) of primaries where they leave the world."""
    app.set_event_fields(
        {
            "id",
            "step_position",
            "step_momentum",
            "step_track_kinetic_energy",
            "track_id",
        }
    )
    step = app.run(source).track.step
    p, d = step.position[:, 0, -1], step.momentum[:, 0, -1]
    return (
        0.1 * np.stack([ak.to_numpy(p[c]) for c in "xyz"], axis=-1),
        np.stack([ak.to_numpy(d[c]) for c in ("px", "py", "pz")], axis=-1),
        ak.to_numpy(step.track_kinetic_energy[:, 0, -1]),
    )


def cube(n=5, size=30.0):
    return np.linspace(-size, size, n)


def test_magnetic_map_bends_like_theory():
    """A proton through 40 cm of 1 T along z, and nothing outside."""
    x, y = cube(9, 20.0), cube(9, 60.0)
    field = np.zeros((9, 9, 9, 3))
    field[..., 2] = 1.0
    with g4.Application(gdml=VACUUM, seed=1) as app:
        app.detector.set_field_maps(fields.FieldMap(x, y, x, magnetic=field))
        source = primaries(position={"x": -60.0, "y": 0.0, "z": 0.0})
        position, direction, energy = exits(app, source)
    mass = 938.272  # MeV
    momentum = np.sqrt(10.0**2 + 2 * 10.0 * mass)  # MeV/c
    radius = momentum / 299.792458 * 100  # cm, at 1 T
    angle = -np.arcsin(40.0 / radius)
    # the abrupt edges are only found to some 0.1 mm
    assert direction[0, :2] == pytest.approx([np.cos(angle), np.sin(angle)], abs=2e-3)
    # straight on from the end of the map to the lower side of the world
    drop = 100.0 - (radius - np.sqrt(radius**2 - 40.0**2))
    assert position[0, 1] == pytest.approx(-100)
    assert position[0, 0] == pytest.approx(20 - drop / np.tan(angle), abs=0.3)
    assert energy[0] == pytest.approx(1e4, rel=1e-6)


def test_electric_map_accelerates():
    """20 kV/cm over 10 cm give a proton 200 keV."""
    x, z = cube(3, 10.0), np.linspace(0.0, 10.0, 11)
    field = np.zeros((3, 3, 11, 3))
    field[..., 2] = 20.0
    with g4.Application(gdml=VACUUM, seed=1) as app:
        app.detector.set_field_maps(fields.FieldMap(x, x, z, electric=field))
        source = primaries(
            energy=100.0,
            position={"x": 0.0, "y": 0.0, "z": -5.0},
            direction={"x": 0.0, "y": 0.0, "z": 1.0},
        )
        _, _, energy = exits(app, source)
    assert energy[0] == pytest.approx(300.0, rel=2e-3)


def test_interpolation_rotation_and_sums():
    """A linear field is exact. Turned maps act like turned protons."""
    x = cube(4, 30.0)
    xx, yy, zz = np.meshgrid(x, x, x, indexing="ij")
    field = np.stack([0.01 * yy, 0.01 * zz, 0.01 * xx + 0.2], axis=-1)
    turn = motion.rotation((1, 2, 3), 77.0)
    shift = np.array([5.0, -8.0, 3.0])
    start = np.array([[-2.0, 1.0, 3.0], [4.0, 5.0, -6.0]])
    heading = np.array([[0.6, 0.0, 0.8], [0.0, -1.0, 0.0]])

    def source(positions, directions):
        return ak.Array(
            [
                {
                    "particle": "proton",
                    "energy": 3000.0,
                    "position": dict(zip("xyz", map(float, p))),
                    "direction": dict(zip("xyz", map(float, d))),
                }
                for p, d in zip(positions, directions)
            ]
        )

    results = []
    for turned in (False, True):
        with g4.Application(gdml=VACUUM, seed=1) as app:
            half = fields.FieldMap(
                x,
                x,
                x,
                magnetic=field / 2,
                rotation=turn if turned else None,
                position=shift if turned else (0, 0, 0),
            )
            app.detector.set_field_maps(half, half)
            p, d = (start, heading)
            if turned:
                p, d = start @ turn.T + shift, heading @ turn.T
            _, direction, _ = exits(app, source(p, d))
            results.append(direction)
    assert np.abs(results[0] - heading).max() > 0.1
    assert results[1] == pytest.approx(results[0] @ turn.T, abs=1e-3)


def test_uniform_field_adds_to_maps_with_threads():
    if not g4.Application.multithreading_available():
        pytest.skip("no multithreading")
    x = cube(3, 90.0)
    field = np.zeros((3, 3, 3, 3))
    field[..., 2] = 0.3
    directions = []
    for uniform, n_threads in ((0.0, 0), (-0.3, 2)):
        with g4.Application(gdml=VACUUM, seed=1, n_threads=n_threads) as app:
            app.detector.magnetic_field = (0.0, 0.0, uniform)
            app.detector.set_field_maps(fields.FieldMap(x, x, x, magnetic=field))
            _, direction, _ = exits(
                app, primaries(4, position=dict(x=0.0, y=0.0, z=0.0))
            )
            directions.append(direction)
    assert np.abs(directions[0][:, 1]).min() > 0.1
    # only the rim outside of the map feels the uniform field alone
    assert np.abs(directions[1][:, 1]).max() < 0.1


def test_wrong_maps():
    x = cube(3)
    field = np.zeros((3, 3, 3, 3))
    with pytest.raises(ValueError, match="equal steps"):
        fields.FieldMap([0, 1, 3], x, x, magnetic=field)
    with pytest.raises(ValueError, match="shape"):
        fields.FieldMap(x, x, x, magnetic=field[..., 0])
    with pytest.raises(ValueError, match="without a value"):
        fields.FieldMap(x, x, x, magnetic=field * np.nan)
    with pytest.raises(ValueError, match="needs a magnetic or an electric"):
        fields.FieldMap(x, x, x)
    with pytest.raises(ValueError, match="rotation matrix"):
        fields.FieldMap(x, x, x, magnetic=field, rotation=np.diag([1, 1, -1]))
    with g4.Application(gdml=VACUUM, seed=1) as app:
        app.set_event_fields({"id"})
        app.run(1)
        with pytest.raises(RuntimeError, match="before|after initialization"):
            app.detector.set_field_maps(fields.FieldMap(x, x, x, magnetic=field))


def test_read_files(tmp_path):
    x, y, z = np.arange(-2.0, 3), np.arange(0.0, 4), np.arange(1.0, 4)
    grid = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1)
    field = grid @ np.array([[1, 2, 3], [4, 5, 6], [7, 8, 10.0]])
    order = np.random.default_rng(1).permutation(60)
    points, values = grid.reshape(-1, 3)[order], field.reshape(-1, 3)[order]

    comsol = tmp_path / "comsol.txt"
    header = (
        "% Model: magnet.mph\n% Dimension: 3\n% Length unit: mm\n"
        "% x y z mf.Bx (mT) mf.By (mT) mf.Bz (mT)\n"
    )
    rows = "\n".join(
        " ".join(f"{v:.9e}" for v in [*(10 * p), *(1000 * b)])
        for p, b in zip(points, values)
    )
    comsol.write_text(header + rows + "\n")
    result = fields.read_map(comsol)
    assert result.electric is None
    for axis, expected in zip(result.axes, (x, y, z)):
        assert axis == pytest.approx(expected)
    assert result.magnetic == pytest.approx(field)

    opera = tmp_path / "opera.table"
    opera.write_text(
        "5 4 3 1\n1 X [CM]\n2 Y [CM]\n0\n"
        + "\n".join(
            ",".join(f"{v:.9e}" for v in [*p, *b]) for p, b in zip(points, values)
        )
    )
    result = fields.read_map(opera, length_unit="cm", field_unit="V/m")
    assert result.electric == pytest.approx(1e-5 * field)
    with pytest.raises(ValueError, match="field_unit"):
        fields.read_map(opera, length_unit="cm")
    with pytest.raises(ValueError, match="not magnetic"):
        fields.read_map(opera, length_unit="cm", field_unit="V/m", kind="magnetic")
    opera.write_text("1 2 3 4 5 6\n1 2 4 4 5 6\n2 2 3 4 5 6\n2 5 4 4 5 6\n")
    with pytest.raises(ValueError, match="do not fill a grid"):
        fields.read_map(opera, length_unit="cm", field_unit="T")


def test_scattered_points():
    pytest.importorskip("scipy")
    points = np.random.default_rng(3).uniform(-5, 5, (3000, 3))
    corners = np.array(np.meshgrid([-5, 5], [-5, 5], [-5, 5])).reshape(3, -1).T
    points = np.concatenate([points, corners])
    matrix = np.array([[1, 2, 3], [4, 5, 6], [7, 8, 10.0]])
    result = fields.FieldMap.from_points(points, magnetic=points @ matrix, spacing=2.5)
    grid = np.stack(np.meshgrid(*result.axes, indexing="ij"), axis=-1)
    assert grid.shape == (5, 5, 5, 3)
    assert result.magnetic == pytest.approx(grid @ matrix, abs=1e-6)


def test_cylindrical_map():
    r, z = np.linspace(0, 4, 5), np.linspace(-3, 3, 4)
    field = np.stack(np.broadcast_arrays(2 * r[:, None], 5 + z[None]), axis=-1)
    result = fields.FieldMap.cylindrical(r, z, magnetic=field)
    xx, yy, zz = np.meshgrid(*result.axes, indexing="ij")
    inside = np.hypot(xx, yy) <= 4 + 1e-9
    expected = np.stack([2 * xx, 2 * yy, 5 + zz], axis=-1) * inside[..., None]
    assert result.magnetic == pytest.approx(expected)


BLOCK = """<gdml><define/><materials/><solids>
<box name="W" x="1000" y="1000" z="1000"/><box name="b" x="20" y="100" z="100"/>
<box name="i" x="10" y="10" z="10"/></solids><structure>
<volume name="inner_lv"><materialref ref="G4_Galactic"/><solidref ref="i"/></volume>
<volume name="block_lv"><materialref ref="G4_Galactic"/><solidref ref="b"/>
<physvol name="inner"><volumeref ref="inner_lv"/></physvol></volume>
<volume name="wall_lv"><materialref ref="G4_Galactic"/><solidref ref="b"/></volume>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/>
<physvol name="block"><volumeref ref="block_lv"/></physvol>
<physvol name="wall"><volumeref ref="wall_lv"/><position x="300"/></physvol>
</volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""


@pytest.mark.parametrize("n_threads", [0, 2])
def test_moving_volumes(n_threads):
    if n_threads and not g4.Application.multithreading_available():
        pytest.skip("no multithreading")
    with g4.Application(gdml=BLOCK, seed=1, n_threads=n_threads) as app:
        app.set_event_fields({"id"})
        app.tallies.fluence("block", "block", volume_cm3=1, daughters=True)
        source = primaries(
            4,
            particle="geantino",
            position={"x": 0.0, "y": 0.0, "z": -40.0},
            direction={"x": 0.0, "y": 0.0, "z": 1.0},
        )

        def length():
            app.run(source)
            return app.tallies["block"].mean

        assert length() == pytest.approx(10)
        app.detector.move("block", (5, 0, 0))
        assert length() == 0
        app.detector.move("block", (0, 0, 20), motion.rotation("y", 90))
        assert length() == pytest.approx(2)
        app.detector.move("block", rotation=motion.rotation("y", 60))
        assert length() == pytest.approx(2 / np.sin(np.radians(60)))
        position, rotation = app.detector.placement("block")
        assert position == pytest.approx([0, 0, 20])
        assert rotation == pytest.approx(motion.rotation("y", 60))
        # a point off the axis tells the direction of the turn
        app.detector.move("block", (0, 0, 0), motion.rotation("z", 30))
        position = {
            "x": -np.sin(np.pi / 6) * 4.5,
            "y": np.cos(np.pi / 6) * 4.5,
            "z": -40.0,
        }
        source = primaries(
            particle="geantino",
            position=position,
            direction={"x": 0.0, "y": 0.0, "z": 1.0},
        )
        assert length() == pytest.approx(10)
        with pytest.raises(RuntimeError, match="overlaps"):
            app.detector.move("block", (29, 0, 0))
        with pytest.raises(ValueError, match="no physical volume"):
            app.detector.move("nothing", (0, 0, 0))


def test_motion_run():
    """A block that crosses a beam is in it for a third of the time."""
    with g4.Application(gdml=BLOCK, seed=1) as app:
        app.set_event_fields({"id"})
        app.tallies.fluence("block", "block", volume_cm3=1, daughters=True)
        app.generator.particle("geantino").position(0, 0, -40).direction(0, 0, 1)
        result = motion.run(
            app,
            lambda app, t: app.detector.move("block", (t - 3, 0, 0)),
            duration=6,
            frames=30,
            events=300,
            analyse=lambda events, t: (len(events), t),
        )
        assert result.times[[0, -1]] == pytest.approx([0.1, 5.9])
        assert [n for n, _ in result.values] == [10] * 30
        lengths = [frame["block"].mean for frame in result.frames]
        assert lengths == pytest.approx([10.0 * (abs(t - 3) < 1) for t in result.times])
        assert result.total["block"].mean == pytest.approx(10 / 3)
        assert result.total["block"].events == 300
        with pytest.raises(ValueError, match="at least one event"):
            motion.run(app, lambda *_: None, duration=1, frames=5, events=4)


def test_rotation_matrix():
    assert motion.rotation("z", 90) @ [1, 0, 0] == pytest.approx([0, 1, 0])
    assert motion.rotation((0, 0, 2), 90) == pytest.approx(motion.rotation("z", 90))
    with pytest.raises(ValueError, match="axis"):
        motion.rotation((0, 0, 0), 90)
