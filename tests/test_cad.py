from __future__ import annotations

import struct
import sys
import types

import awkward as ak
import numpy as np
import pytest

import geant4_python_application as g4
from geant4_python_application import cad


def sphere(radius=20.0, rings=24, sectors=48):
    """Vertices, faces and exact volume of a polyhedron inscribed in a sphere."""
    theta = np.linspace(0, np.pi, rings + 1)[1:-1]
    phi = np.arange(sectors) * 2 * np.pi / sectors
    t, p = (a.ravel() for a in np.meshgrid(theta, phi, indexing="ij"))
    ring = np.column_stack([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
    vertices = radius * np.vstack([ring, [[0, 0, 1], [0, 0, -1]]])
    top, bottom = len(vertices) - 2, len(vertices) - 1
    faces = []
    for s in range(sectors):
        n = (s + 1) % sectors
        faces.append((top, s, n))
        last = (rings - 2) * sectors
        faces.append((bottom, last + n, last + s))
        for r in range(rings - 2):
            a, b = r * sectors + s, r * sectors + n
            c, d = a + sectors, b + sectors
            faces += [(a, c, d), (a, d, b)]
    # Each belt is a prismatoid between two regular polygons with the same directions.
    z = radius * np.cos(np.linspace(0, np.pi, rings + 1))
    rho = radius * np.sin(np.linspace(0, np.pi, rings + 1))
    belts = (z[:-1] - z[1:]) * (rho[:-1] ** 2 + rho[:-1] * rho[1:] + rho[1:] ** 2) / 3
    volume = sectors / 2 * np.sin(2 * np.pi / sectors) * belts.sum()
    return vertices, np.array(faces), volume


def cube(size=10.0, shift=(0.0, 0.0, 0.0)):
    vertices, faces = cad.cube_mesh(size)
    return np.array(vertices) + shift, np.array(faces)


def joined(*meshes):
    vertices, faces, n = [], [], 0
    for v, f in meshes:
        vertices.append(v)
        faces.append(np.asarray(f) + n)
        n += len(v)
    return cad.Part("part", np.vstack(vertices), np.vstack(faces))


def binary_stl(vertices, faces, header=b""):
    facet = np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("x", "<u2")])
    rows = np.zeros(len(faces), facet)
    rows["v"] = np.asarray(vertices)[faces]
    return header.ljust(80, b" ") + struct.pack("<I", len(faces)) + rows.tobytes()


def ascii_stl(name, vertices, faces):
    lines = [f"solid {name}"]
    for face in faces:
        lines += ["facet normal 0 0 0", " outer loop"]
        lines += ["  vertex {:.6e} {:.6e} {:.6e}".format(*vertices[i]) for i in face]
        lines += [" endloop", "endfacet"]
    return "\n".join([*lines, f"endsolid {name}", ""])


def check(part, volume, facets=None):
    report = cad.check_mesh(part)
    assert report.problems == ()
    assert report.watertight
    assert report.volume == pytest.approx(volume, rel=1e-5)
    if facets is not None:
        assert len(cad.repair_mesh(part).faces) == facets


# Files


@pytest.mark.parametrize("header", [b"", b"solid made by a CAD program"])
def test_binary_stl(tmp_path, header):
    vertices, faces, volume = sphere()
    path = tmp_path / "ball.stl"
    path.write_bytes(binary_stl(vertices, faces, header))
    (part,) = cad.read_mesh(path)
    assert part.name == "ball"
    assert len(part.vertices) == len(vertices)
    check(part, volume, len(faces))
    np.testing.assert_allclose(part.bounds[1], [20, 20, 20], rtol=1e-6)
    (large,) = cad.read_mesh(path, unit="cm")
    assert large.volume == pytest.approx(1000 * volume, rel=1e-5)

    path.write_bytes(path.read_bytes()[:-60])
    with pytest.raises(ValueError, match="complete binary STL"):
        cad.read_mesh(path)


def test_ascii_stl_with_several_solids(tmp_path):
    vertices, faces, volume = sphere()
    path = tmp_path / "two.stl"
    text = ascii_stl("a ball", vertices, faces) + ascii_stl("box[1]", *cube())
    path.write_text(text)
    ball, box = cad.read_mesh(path)
    assert (ball.name, box.name) == ("a ball", "box(1)")
    check(ball, volume)
    check(box, 1000)
    # One solid per side of a cube: open pieces, a closed whole.
    corners, sides = cube()
    path.write_text(
        "".join(ascii_stl("side", corners, sides[i : i + 2]) for i in range(0, 12, 2))
    )
    pieces = cad.read_mesh(path)
    assert [piece.name for piece in pieces][:3] == ["side", "side_2", "side_3"]
    with pytest.raises(ValueError, match="holes"):
        cad.repair_mesh(pieces[0])
    (whole,) = cad.read_mesh(path, split=False)
    assert whole.name == "two"
    check(whole, 1000)


def test_obj(tmp_path):
    path = tmp_path / "scene.obj"
    path.write_text(
        """
        # an L-shaped prism as polygons, a cube of quads with negative indices
        mtllib scene.mtl
        o bracket
        usemtl steel
        v 0 0 0
        v 4 0 0
        v 4 1 0
        v 1 1 0
        v 1 3 0
        v 0 3 0
        v 0 0 2 1.0
        v 4 0 2 1.0
        v 4 1 2 1.0
        v 1 1 2 1.0
        v 1 3 2 1.0
        v 0 3 2 1.0
        vt 0 0
        vn 0 0 1
        g ends
        f 6//1 5//1 4//1 3//1 2//1 1//1
        f 7/1/1 8/1/1 9/1/1 \\
          10/1/1 11/1/1 12/1/1
        g sides
        f 1/1 2/1 8/1 7/1
        f 2 3 9 8
        f 3 4 10 9
        f 4 5 11 10
        f 5 6 12 11
        f 6 1 7 12
        o box
        v 10 0 0
        v 11 0 0
        v 11 1 0
        v 10 1 0
        v 10 0 1
        v 11 0 1
        v 11 1 1
        v 10 1 1
        usemtl a
        f -5 -6 -7 -8
        f -4 -3 -2 -1
        f -8 -7 -3 -4
        usemtl b
        f -7 -6 -2 -3
        f -6 -5 -1 -2
        f -5 -8 -4 -1
        """
    )
    bracket, box = cad.read_mesh(path)
    assert (bracket.name, bracket.material) == ("bracket", "steel")
    assert (box.name, box.material) == ("box", None)
    check(bracket, 2 * (4 + 2), 20)
    check(box, 1, 12)
    # The caps are not convex: no triangle may lie outside the outline.
    area = np.cross(
        *(
            bracket.vertices[bracket.faces[:, i]]
            - bracket.vertices[bracket.faces[:, 0]]
            for i in (1, 2)
        )
    )
    assert np.linalg.norm(area, axis=1).sum() / 2 == pytest.approx(2 * 6 + 14 * 2)
    path.write_text("v 0 0 0\nv 1 0 0\nv 0 1 0\ng one\nf 1 2 4\n")
    with pytest.raises(ValueError, match="does not exist"):
        cad.read_mesh(path)


@pytest.mark.parametrize("encoding", ["ascii", "little", "big"])
@pytest.mark.parametrize("mixed", [False, True])
def test_ply(tmp_path, encoding, mixed):
    """A prism over a regular hexagon, with extra properties and an extra element."""
    angle = np.arange(6) * np.pi / 3
    ring = np.column_stack([2 * np.cos(angle), 2 * np.sin(angle)])
    points = [(*xy, z) for z in (0.0, 5.0) for xy in ring]
    sides = [(i, (i + 1) % 6, (i + 1) % 6 + 6, i + 6) for i in range(6)]
    if mixed:
        faces = [tuple(range(5, -1, -1)), tuple(range(6, 12)), *sides]
    else:
        faces = [t for a, b, c, d in sides for t in [(a, b, c), (a, c, d)]]
        faces += [(0, i + 1, i) for i in range(1, 5)]
        faces += [(6, i + 6, i + 7) for i in range(1, 5)]
    order = {"ascii": "", "little": "<", "big": ">"}[encoding]
    name = {"ascii": "ascii"}.get(encoding, f"binary_{encoding}_endian")
    header = (
        f"ply\nformat {name} 1.0\ncomment made by hand\nelement camera 1\n"
        f"property int id\nelement vertex {len(points)}\nproperty uchar red\n"
        "property float x\nproperty double y\nproperty float32 z\n"
        f"element face {len(faces)}\nproperty list uchar int vertex_indices\n"
        "property uchar quality\nend_header\n"
    )
    rows = ["i"], ["B", "f", "d", "f"]
    values = [(rows[0], [7])]
    values += [(rows[1], [255, *point]) for point in points]
    values += [(["B", f"{len(f)}i", "B"], [len(f), *f, 9]) for f in faces]
    if encoding == "ascii":
        body = "\n".join(" ".join(map(repr, map(float, row))) for _, row in values)
        body = body.encode()
    else:
        body = b"".join(struct.pack(order + "".join(k), *row) for k, row in values)
    path = tmp_path / "prism.ply"
    path.write_bytes(header.encode() + body)
    (part,) = cad.read_mesh(path)
    assert part.name == "prism"
    check(part, 6 * np.sqrt(3) * 5, 20)
    path.write_bytes((header.encode() + body)[:-12])
    with pytest.raises(ValueError, match="too early"):
        cad.read_mesh(path)


def test_unusable_files(tmp_path):
    for name, content, message in [
        ("a.step", b"", "read_step"),
        ("a.txt", b"", r"\.stl, \.obj or \.ply"),
        ("a.stl", b"", "binary STL"),
        ("b.stl", b"solid x\nendsolid x\n", "no facets"),
        ("c.stl", b"solid x\nfacet\nvertex 0 0 0\nvertex 1 0 0\n", "middle"),
        ("d.stl", b"solid x\nfacet\nvertex 0 zero 0\n", "line 3"),
        ("a.obj", b"v 0 0 0\n", "no facets"),
        ("b.obj", b"v 0 0 0\nf 0 1 1\n", "line 2"),
        ("a.ply", b"ply\nformat ascii 1.0\n", "header"),
        (
            "b.ply",
            b"ply\nformat ascii 1.0\nelement vertex 1\nproperty float x\n"
            b"property float y\nproperty float z\nend_header\n0 0 0\n",
            "point cloud",
        ),
    ]:
        path = tmp_path / name
        path.write_bytes(content)
        with pytest.raises(ValueError, match=message):
            cad.read_mesh(path)
    with pytest.raises(ValueError, match="unit"):
        cad.read_mesh(tmp_path / "b.stl", unit="inch")


# Checks and repair


def test_orientation_is_repaired():
    vertices, faces, volume = sphere()
    inside_out = cad.Part("ball", vertices, faces[:, ::-1])
    assert inside_out.volume == pytest.approx(-volume)
    report = cad.check_mesh(inside_out)
    assert report.flipped_facets == len(faces)
    assert report.volume == pytest.approx(volume)
    assert cad.repair_mesh(inside_out).volume == pytest.approx(volume)

    mixed = faces.copy()
    chosen = np.random.default_rng(1).random(len(faces)) < 0.3
    mixed[chosen] = mixed[chosen][:, ::-1]
    part = cad.Part("ball", vertices, mixed)
    assert cad.check_mesh(part).flipped_facets == chosen.sum()
    assert cad.repair_mesh(part).volume == pytest.approx(volume)


def test_cavities_and_separate_shells():
    v, f = cube(10)
    small, _ = cube(4)
    tiny, _ = cube(2)
    inward = f[:, ::-1]
    hollow = 1000 - 64
    check(joined((v, f), (small, inward)), hollow)
    check(joined((v, inward), (small, f)), hollow)
    check(joined((v, f), (small, inward), (tiny, f)), hollow + 8)
    # Separate, or touching along an edge: every shell is a solid of its own.
    check(joined((v, f), (v + 20, inward)), 2000)
    check(joined((v, f), (v + [10, 10, 0], f)), 2000)
    with pytest.raises(ValueError, match="cavity"):
        cad.repair_mesh(joined((v, f), (small, f)))
    ball, faces, _ = sphere(5)
    with pytest.raises(ValueError, match="cut through"):
        cad.repair_mesh(joined((ball, faces), (ball + [3, 0, 0], faces)))


def test_defects():
    v, f = cube(10)
    report = cad.check_mesh(cad.Part("open", v, f[1:]))
    assert report.open_edges == 3
    assert not report.watertight
    with pytest.raises(ValueError, match="'open'.*3 edges"):
        cad.repair_mesh(cad.Part("open", v, f[1:]))
    with pytest.warns(UserWarning, match="3 edges"):
        assert (
            len(cad.repair_mesh(cad.Part("o", v, f[1:]), allow_defects=True).faces)
            == 11
        )
    with pytest.raises(ValueError, match="no volume"):
        cad.repair_mesh(cad.Part("sheet", v, [f[0], f[0][::-1]]))

    # Facets without area, repeated facets, and corners that differ by rounding.
    corners = v[f].reshape(-1, 3)
    corners += np.random.default_rng(2).uniform(-1e-6, 1e-6, corners.shape)
    faces = np.arange(36).reshape(-1, 3)
    extra = np.vstack([faces, faces[3:4], [[0, 0, 1]]])
    report = cad.check_mesh(cad.Part("rough", corners, extra))
    assert report.problems == ()
    assert (report.degenerate_facets, report.duplicate_facets) == (1, 1)
    assert report.volume == pytest.approx(1000, rel=1e-6)

    # A Moebius strip.
    angle = np.arange(10) * 2 * np.pi / 10
    rows = [
        np.column_stack(
            [
                (3 + s * np.cos(angle / 2)) * np.cos(angle),
                (3 + s * np.cos(angle / 2)) * np.sin(angle),
                s * np.sin(angle / 2),
            ]
        )
        for s in (-1, 1)
    ]
    strip = []
    for i in range(10):
        a, b = i, i + 10
        c, d = (i + 1, i + 11) if i < 9 else (10, 0)
        strip += [(a, c, b), (b, c, d)]
    report = cad.check_mesh(cad.Part("strip", np.vstack(rows), strip))
    assert any("one side" in problem for problem in report.problems)

    for bad in ([[0, 1, 9]], [[0, 1, -1]], np.zeros((0, 3), int), [[0.0, 1.0, 2.0]]):
        with pytest.raises(ValueError, match="face"):
            cad.Part("bad", v, bad)
    with pytest.raises(ValueError, match="finite"):
        cad.Part("bad", np.full((3, 3), np.nan), [[0, 1, 2]])


def test_moved():
    part = cad.Part("p", [[1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 1, 2]])
    moved = part.moved((10, 0, 0), (90, 0, 90), scale=2, name="q")
    # x -> x -> y, y -> z -> z, z -> -y -> x
    np.testing.assert_allclose(
        moved.vertices, [[10, 2, 0], [10, 0, 2], [12, 0, 0]], atol=1e-12
    )
    assert (part.name, moved.name) == ("p", "q")
    with pytest.raises(ValueError, match="scale"):
        part.moved(scale=-1)


# Assemblies


def test_assembly_arguments():
    box = cad.Part("box", *cube(), material="steel")
    other = box.moved((20, 0, 0), name="other")
    with pytest.raises(ValueError, match="at least one"):
        cad.assembly_gdml([])
    with pytest.raises(ValueError, match="two parts"):
        cad.assembly_gdml([box, box], default_material="G4_Al")
    with pytest.raises(ValueError, match="'other' has no material"):
        cad.assembly_gdml([box, replace_material(other)], {"steel": "G4_Fe"})
    with pytest.raises(ValueError, match="no part.*bxo"):
        cad.assembly_gdml([box], {"bxo": "G4_Fe"}, default_material="G4_Al")
    with pytest.raises(ValueError, match="unknown material 'aluminium'"):
        cad.assembly_gdml([box], {"box": "aluminium"})
    with pytest.raises(ValueError, match="world larger"):
        cad.assembly_gdml([other], default_material="G4_Al", world_size_mm=50)
    with pytest.raises(ValueError, match="world volume"):
        cad.assembly_gdml([box.moved(name="World")], default_material="G4_Al")
    for formula in ("nai", "Na1.5I", "Xx", "Ca(OH", "", "H0"):
        with pytest.raises(ValueError, match="formula"):
            cad.assembly_gdml([box], {"box": {"formula": formula, "density": 1}})
    text = cad.assembly_gdml(
        [box, other], {"steel": {"formula": "Ca(OH)2", "density": 2.2}}
    )
    assert text.count("<material ") == 1
    for atoms in ('n="1" ref="Ca"', 'n="2" ref="O"', 'n="2" ref="H"'):
        assert atoms in text


def replace_material(part):
    return cad.Part(part.name, part.vertices, part.faces)


def beam(position, direction, count, particle="geantino", energy=1000.0):
    row = ak.Array(
        [
            {
                "energy": energy,
                "particle": particle,
                "position": dict(zip("xyz", (float(x) / 10 for x in position))),
                "direction": dict(zip("xyz", map(float, direction))),
            }
        ]
    )
    return ak.concatenate([row] * count)


def test_geant4_tracks_an_imported_assembly(tmp_path):
    """Path lengths of geantinos in a sphere, a tilted box and a hollow cube."""
    vertices, faces, _ = sphere(20, 60, 120)
    (tmp_path / "ball.stl").write_bytes(binary_stl(vertices, faces[:, ::-1]))
    parts = cad.read_mesh(tmp_path / "ball.stl")
    # A cube turned by 30 degrees about z: the axis through its centre along y
    # crosses 20 / cos(30 deg).
    parts.append(cad.Part("tilted", *cube(20)).moved((60, 0, 0), (0, 0, 30)))
    hollow = joined(cube(20), (cube(10)[0], cube(10)[1][:, ::-1]))
    parts.append(hollow.moved((-60, 0, 0), name="höhle & <1>"))
    text = cad.assembly_gdml(
        parts,
        {"tilted": {"formula": "NaI", "density": 3.67}},
        default_material="G4_Al",
    )
    lines = {}
    for impact in (0.3, 8.1, 15.2):
        lines[impact, -90, 0.7] = {"ball": 2 * np.sqrt(400 - impact**2 - 0.49)}
    lines[60.01, -90, 0.2] = {"tilted": 20 / np.cos(np.radians(30))}
    lines[-60.7, -90, 0.2] = {"höhle & <1>": 10.0}
    lines[-52.7, -90, 0.2] = {"höhle & <1>": 20.0}
    lines[35.0, -90, 0.0] = {}
    primaries = ak.concatenate([beam(position, (0, 1, 0), 1) for position in lines])
    with g4.Application(gdml=text, seed=1) as app:
        app.initialize()
        assert {part.name for part in parts} <= app.detector.physical_volumes
        assert app.detector.material_from_volume("tilted") == "NaI_3.67"
        tracks = app.run(primaries).track
        for i, (start, expected) in enumerate(lines.items()):
            names = np.array(ak.to_list(tracks.step.volume[i, 0]))
            ends = ak.to_numpy(tracks.step.position.y[i, 0])
            lengths = np.diff(ends, prepend=start[1])
            for part in parts:
                found = lengths[names == part.name].sum()
                assert found == pytest.approx(expected.get(part.name, 0), rel=2e-3)


def test_two_parts_score_in_their_own_volume():
    """Photons stopped in the first of two slabs never deposit energy in the second."""
    slab = cad.Part("lead", *cube(20))
    parts = [slab.moved((0, 0, 0)), slab.moved((40, 0, 0), name="water")]
    text = cad.assembly_gdml(
        parts, {"lead": "G4_Pb", "water": "G4_WATER"}, world_material="G4_Galactic"
    )
    count = 300
    primaries = ak.concatenate(
        [
            beam((-30, 1, 2), (1, 0, 0), count, "gamma", 60.0),
            beam((40, 1, -30), (0, 0, 1), count, "gamma", 60.0),
        ]
    )
    with g4.Application(gdml=text, seed=3) as app:
        events = app.run(primaries)
    lead = ak.to_numpy(g4.Scoring.energy_deposit(events, "lead"))
    water = ak.to_numpy(g4.Scoring.energy_deposit(events, "water"))
    # 20 mm of lead transmit exp(-114) of 60 keV photons.
    assert (lead[:count] > 0).mean() > 0.9
    assert (water[:count] == 0).all()
    assert (lead[count:] == 0).mean() > 0.9
    # NIST XCOM: 0.2059 cm2/g in water at 60 keV, so 1 - exp(-0.4118) interact.
    fraction = 1 - np.exp(-0.2059 * 2)
    error = np.sqrt(fraction * (1 - fraction) / count)
    assert (water[count:] > 0).mean() == pytest.approx(fraction, abs=4 * error)


# STEP, with a stand-in for gmsh


def fake_gmsh(calls):
    """Just enough of the gmsh API for two unit cubes that touch at x = 1."""
    gmsh = types.ModuleType("gmsh")

    def record(name, result=None):
        def function(*args, **kwargs):
            calls.append((name, args, kwargs))
            return result(*args, **kwargs) if callable(result) else result

        return function

    corners, faces = cube(1)
    box = corners + [0.5, 0.5, 0.5]
    # Node tags are neither sorted nor contiguous.
    tags = np.array(
        [70, 3, 12, 41, 5, 66, 28, 9, 100, 107, 101, 103, 106, 102, 105, 104]
    )
    nodes = np.vstack([box, box + [1, 0, 0]]).ravel()

    def elements(kind, surface):
        assert kind == 2
        solid, side = divmod(surface - 1, 6)
        triangles = faces[2 * side : 2 * side + 2] + 8 * solid
        return np.array([1, 2]), tags[triangles].ravel()

    def boundary(dim_tags, combined, oriented):
        assert combined
        assert not oriented
        ((dimension, tag),) = dim_tags
        assert dimension == 3
        return [(2, 6 * (tag - 1) + i) for i in range(1, 7)]

    gmsh.isInitialized = record("isInitialized", 0)
    gmsh.initialize = record("initialize")
    gmsh.finalize = record("finalize")
    gmsh.option = types.SimpleNamespace(
        setNumber=record("setNumber"), setString=record("setString")
    )
    gmsh.model = types.SimpleNamespace(
        add=record("add"),
        getEntities=record("getEntities", [(3, 1), (3, 2)]),
        getBoundingBox=record("getBoundingBox", (0.0, 0.0, 0.0, 2.0, 1.0, 1.0)),
        getEntityName=record(
            "getEntityName", lambda _, tag: "Shapes/tool/plate" if tag == 1 else ""
        ),
        getBoundary=record("getBoundary", boundary),
        occ=types.SimpleNamespace(
            importShapes=record("importShapes", [(3, 1), (3, 2)]),
            synchronize=record("synchronize"),
        ),
        mesh=types.SimpleNamespace(
            generate=record("generate"),
            getNodes=record("getNodes", (tags, nodes, np.array([]))),
            getElementsByType=record("getElementsByType", elements),
        ),
    )
    return gmsh


def test_step_calls_gmsh_in_the_right_order(tmp_path, monkeypatch):
    calls = []
    gmsh = fake_gmsh(calls)
    monkeypatch.setitem(sys.modules, "gmsh", gmsh)
    path = tmp_path / "tool.step"
    path.write_text("")
    plate, other = cad.read_step(path, tolerance=0.1)
    assert (plate.name, other.name) == ("plate", "tool")
    check(plate, 1, 12)
    check(other, 1, 12)
    np.testing.assert_allclose(other.bounds, [[1, 0, 0], [2, 1, 1]])

    names = [name for name, _, _ in calls]
    sequence = ["initialize", "setString", "importShapes", "synchronize"]
    sequence += ["getEntities", "generate", "getNodes", "getElementsByType", "finalize"]
    positions = [names.index(name) for name in sequence]
    assert positions == sorted(positions)
    assert ("setString", ("Geometry.OCCTargetUnit", "MM"), {}) in calls

    # A circle as large as the box must be followed within the tolerance.
    numbers = dict(args for name, args, _ in calls if name == "setNumber")
    radius = np.sqrt(6) / 2
    turn = numbers["Mesh.MeshSizeFromCurvature"]
    assert radius * (1 - np.cos(np.pi / turn)) <= 0.1

    calls.clear()
    gmsh.model.getEntities = lambda _: []
    with pytest.raises(ValueError, match="no solids"):
        cad.read_step(path)
    assert calls[-1][0] == "finalize"

    monkeypatch.setitem(sys.modules, "gmsh", None)
    with pytest.raises(ImportError, match="pip install gmsh"):
        cad.read_step(path)
