"""Particle sources from files and from earlier runs."""

from __future__ import annotations

import gzip
import math
import struct

import numpy as np
import pytest

g4 = pytest.importorskip("geant4_python_application")
ak = pytest.importorskip("awkward")

from geant4_python_application import sources  # noqa: E402

needs_geant4 = pytest.mark.skipif(
    not hasattr(g4, "Application"), reason="built without Geant4"
)


def vectors(array):
    return np.stack([ak.to_numpy(array[a]) for a in "xyz"], axis=1)


def records(array):
    return ak.zip(dict(zip("xyz", np.asarray(array, float).T)))


def sample(n=200, seed=1):
    """Primaries over many orders of magnitude, with directions that are hard to pack."""
    rng = np.random.default_rng(seed)
    d = rng.normal(size=(n, 3))
    d[:12] = [
        *np.eye(3),
        *-np.eye(3),
        (1, 1, 0),
        (1, 0, -1),
        (-1, 1, 1),
        (1, 1e-30, 1e-12),
        (1e-20, -1, 1e-310),
        (1e-9, 1e-200, -1),
    ]
    energy = 10 ** rng.uniform(-6, 7, n)
    energy[3] = 0
    return ak.zip(
        {
            "pdg": rng.choice([22, 11, -11, 2112, 1000260560], n),
            "energy": energy,
            "position": records(rng.normal(size=(n, 3)) * 100),
            "direction": records(d / np.linalg.norm(d, axis=1)[:, None]),
            "time": 10 ** rng.uniform(-6, 6, n),
            "weight": rng.random(n) + 0.01,
        },
        depth_limit=1,
    )


def assert_same(found, expected, rtol=1e-15):
    for name in ("energy", "time", "weight"):
        a, b = np.asarray(found[name]), np.asarray(expected[name])
        assert np.allclose(a, b, rtol=rtol, atol=0)
    assert found.pdg.to_list() == expected.pdg.to_list()
    a, b = vectors(found.position), vectors(expected.position)
    assert np.allclose(a, b, rtol=rtol, atol=0)
    a, b = vectors(found.direction), vectors(expected.direction)
    assert np.allclose(a, b, rtol=0, atol=rtol)


# --- text


@pytest.mark.parametrize(
    "text",
    [
        "energy,x,y,z\n1,2,3,4\n5,6,7,8\n",
        "Ekin [MeV]; x (mm); y (mm); z (mm)\n0.001; 20; 30; 40\n.005; 60; 70; 80\n",
        "\ufeffE_eV\tpos_x_m\tposY\tposition.z\n1e3\t0.02\t3\t4\n5000\t.06\t7\t8\n",
        "# made by hand\n#  energy x   y z \n\n1 2 3 4 # first\n  5 6 7 8\n",
        '"Energy [MeV]"  X   Y Z\n1e-3 2 3 4\n5e-3 6 7 8',
    ],
)
def test_text(tmp_path, text):
    path = tmp_path / "list.txt"
    path.write_text(text, encoding="utf-8")
    p = sources.read(path)
    assert sorted(p.fields) == ["energy", "position"]
    assert np.asarray(p.energy) == pytest.approx([1, 5], rel=1e-14)
    assert vectors(p.position) == pytest.approx(np.array([[2, 3, 4], [6, 7, 8]]))


def test_text_without_names(tmp_path):
    path = tmp_path / "list.dat"
    path.write_text("gamma 0.5 0 0 3 junk\ne- 1.5 0 0 -2 junk\nCo60 2 1 0 0 junk\n")
    with pytest.raises(ValueError, match="does not name its 6 columns"):
        sources.read(path)
    columns = ["particle", "energy", "px", "py", "pz", None]
    with pytest.warns(UserWarning, match="only the direction is used"):
        p = sources.read(path, columns=columns, units={"energy": "MeV"})
    assert p.particle.to_list() == ["gamma", "e-", "Co60"]
    assert p.energy.to_list() == [500, 1500, 2000]
    assert vectors(p.direction).tolist() == [[0, 0, 1], [0, 0, -1], [1, 0, 0]]
    with pytest.warns(UserWarning, match="only the direction is used"):
        rest = sources.read(path, columns=columns, units={"energy": "MeV"}, start=1)
    assert p[1:].to_list() == rest.to_list()
    with pytest.raises(ValueError, match="columns has 5 names"):
        sources.read(path, columns=columns[:5])


def test_events_are_put_together(tmp_path):
    path = tmp_path / "list.csv"
    path.write_text(
        "EventID,energy,PDG,time_ns\n7,10,22,1\n3,20,11,2\n7,30,-11,3\n9,40,2112,4\n"
    )
    p = sources.read(path)
    assert p.event.to_list() == [3, 7, 9]
    assert p.primaries.energy.to_list() == [[20], [10, 30], [40]]
    assert p.primaries.pdg.to_list() == [[11], [22, -11], [2112]]
    assert ak.flatten(p.primaries.time).to_list() == pytest.approx(
        [2e-3, 1e-3, 3e-3, 4e-3]
    )


def test_wrong_text(tmp_path):
    path = tmp_path / "list.csv"

    def read(text, **kwargs):
        path.write_text(text)
        return sources.read(path, **kwargs)

    with pytest.warns(UserWarning, match="columns foo are not used"):
        read("energy,foo\n1,2\n")
    assert read("energy,foo\n1,2\n", columns={}).fields == ["energy"]
    for text, message in {
        "": "neither data nor names",
        "a,b\n1,2\n": "no known column",
        "energy,E\n1,2\n": "both 'energy' and 'E'",
        "energy [J]\n1\n": "unknown unit",
        "x_keV,y,z\n1,2,3\n": "lacks x",
        "energy,x,y\n1,2,3\n": "lacks z",
        "energy\n-1\n": "negative",
        "energy\nnan\n": "not finite",
        "dx,dy,dz\n0,0,0\n": "is zero",
        "event\n1\n": "nothing but numbers of events",
        "event,energy\n1.5,1\n": "whole numbers",
        "pdg,energy\n2,1\n": "not the PDG code",
        "energy,x,y,z\n1,2\n": "names 4 columns",
    }.items():
        columns = {} if text.startswith("x_keV") else None
        with pytest.raises(ValueError, match=message):
            read(text, columns=columns)
    with pytest.raises(ValueError, match=r"column|row"):
        read("energy,x,y,z\n1,2,3,4\n1,2,3\n")
    with pytest.raises(ValueError, match="units says"):
        read("energy_MeV\n1\n", units={"energy": "keV"})
    with pytest.raises(ValueError, match="unknown unit 'mev'"):
        read("energy\n1\n", units={"energy": "mev"})
    with pytest.raises(ValueError, match="no column 'E2'"):
        read("energy\n1\n", columns={"energy": "E2"})
    with pytest.raises(ValueError, match="cannot tell the format"):
        sources.read(tmp_path / "list.xyz")


def test_weight_or_direction():
    base = {"u": [0.0], "v": [0.6], "w": [0.8]}
    p = sources.from_columns(base)
    assert p.fields == ["direction"]
    assert vectors(p.direction) == pytest.approx(np.array([[0, 0.6, 0.8]]))
    p = sources.from_columns({"dx": [0.0], "dy": [0.0], "dz": [2.0], "w": [0.5]})
    assert p.weight.to_list() == [0.5]
    assert p.direction.z.to_list() == [1]


def test_columns_from_numpy():
    table = np.array(
        [(1.0, 2.0, "gamma"), (3.0, 4.0, "e-")],
        dtype=[("KE", "f4"), ("r", "f8"), ("particle", "U8")],
    )
    p = sources.from_columns(
        table, {"x": "r", "y": 0, "z": 50, "weight": 2}, {"length": "mm"}
    )
    assert p.particle.to_list() == ["gamma", "e-"]
    assert vectors(p.position) == pytest.approx(np.array([[0.2, 0, 5], [0.4, 0, 5]]))
    assert p.weight.to_list() == [2, 2]
    with pytest.raises(ValueError, match="same length"):
        sources.from_columns({"energy": [1.0], "time": [1.0, 2.0]})
    assert len(sources.from_columns({"energy": [], "event": []})) == 0


# --- MCPL, against bytes put together by the tables of its publication


def mcpl_bytes(order="<", single=False):
    f = "f" if single else "d"
    head = b"MCPL003" + (b"L" if order == "<" else b"B")
    size = struct.calcsize(f"{order}11{f}iI")
    head += struct.pack(f"{order}Q5Ii2I", 2, 2, 1, 1, 1, single, 0, size, 0)
    for text in (b"code", b"stat:sum:histories:                     500", b"hi"):
        head += struct.pack(f"{order}I", len(text)) + text
    head += struct.pack(f"{order}I", 3) + b"key" + struct.pack(f"{order}I", 2) + b"\0\1"
    # x is the largest component, then z; the sign of the energy is that of it
    first = (0.1, 0.2, 0.3, 1, 2, 3, 1 / 0.48, 0.6, -1.5, 0.25, 0.5, 11, 6)
    second = (0, 0, 0, 4, 5, 6, 0.0, -0.6, 2.5, 0, 1, 2112, 2**32 - 1)
    return head + b"".join(
        struct.pack(f"{order}11{f}iI", *row) for row in (first, second)
    )


@pytest.mark.parametrize("order", ["<", ">"])
@pytest.mark.parametrize("single", [False, True])
@pytest.mark.parametrize("suffix", [".mcpl", ".mcpl.gz"])
def test_mcpl_layout(tmp_path, order, single, suffix):
    path = tmp_path / f"list{suffix}"
    data = mcpl_bytes(order, single)
    path.write_bytes(gzip.compress(data) if suffix.endswith("gz") else data)
    p = sources.read(path)
    close = {"rel": 1e-7, "abs": 1e-7}
    assert p.energy.to_list() == [1500, 2500]
    assert p.time.to_list() == [250, 0]
    assert p.weight.to_list() == [0.5, 1]
    assert p.pdg.to_list() == [11, 2112]
    assert p.userflags.to_list() == [6, 2**32 - 1]
    assert vectors(p.position).tolist() == [[1, 2, 3], [4, 5, 6]]
    expected = np.array([[-0.64, 0.6, 0.48], [0, -0.6, 0.8]])
    assert vectors(p.direction) == pytest.approx(expected, **close)
    assert vectors(p.polarization)[0] == pytest.approx([0.1, 0.2, 0.3], **close)
    head = sources.header(path)
    assert head["histories"] == 500
    assert head["particles"] == 2
    assert head["comments"][1] == "hi"
    assert sources.read(path, start=1).to_list() == p[1:].to_list()
    by_event = sources.read(path, columns={"event": "userflags"}, stop=1)
    assert by_event.event.to_list() == [6]
    assert "userflags" not in by_event.primaries.fields


def test_damaged_mcpl(tmp_path):
    path = tmp_path / "list.mcpl"
    data = mcpl_bytes()
    for wrong, message in (
        (data[:-1], "ends before the last"),
        (data[:60], "ends within its header"),
        (data.replace(b"003L", b"002L"), "version 002"),
        (data[:8] + bytes(8) + data[16:], "stopped early"),
        (data[:40] + b"\1" + data[41:], "damaged"),
        (b"text", "not an MCPL file"),
    ):
        path.write_bytes(wrong)
        with pytest.raises(ValueError, match=message):
            sources.read(path)


@pytest.mark.parametrize("single", [False, True])
@pytest.mark.parametrize("same", [False, True])
def test_mcpl_and_its_own_package(tmp_path, single, same):
    p = sample()
    if same:
        p["pdg"] = np.full(len(p), 2112)
        p["weight"] = np.full(len(p), 0.25)
    else:
        p["userflags"] = np.arange(len(p)) * 1000
    path = tmp_path / "list.mcpl"
    sources.write(path, p, histories=12345, single_precision=single)
    tolerance = 1.2e-7 if single else 1e-15
    assert_same(sources.read(path), p, tolerance)

    mcpl = pytest.importorskip("mcpl")
    file = mcpl.MCPLFile(str(path))
    assert file.opt_singleprec == single
    assert (file.opt_universalpdgcode, file.opt_universalweight) == (
        (2112, 0.25) if same else (0, 0)
    )
    assert file.stat_sum == {"histories": 12345}
    with np.errstate(over="ignore"):
        block = file.read_block()
        direction = np.asarray(block.direction)
    assert np.allclose(block.ekin, p.energy / 1e3, rtol=tolerance, atol=0)
    assert np.allclose(block.time, p.time / 1e3, rtol=tolerance, atol=0)
    assert np.allclose(block.position, vectors(p.position), rtol=tolerance, atol=0)
    assert np.allclose(direction, vectors(p.direction), rtol=0, atol=tolerance)
    assert np.allclose(block.weight, p.weight, rtol=tolerance, atol=0)
    assert block.pdgcode.tolist() == p.pdg.to_list()
    if not same:
        assert block.userflags.tolist() == p.userflags.to_list()


# --- other formats


@pytest.mark.parametrize("name", ["a.csv", "a.tsv.gz", "a.mcpl", "a.mcpl.gz", "a.root"])
def test_files_give_back_events(tmp_path, name):
    if name.endswith("root"):
        pytest.importorskip("uproot")
    flat = sample(30)
    counts = [2, 0, 5, 3, 20]
    p = ak.zip({"primaries": ak.unflatten(flat, counts)}, depth_limit=1)
    path = sources.write(tmp_path / name, p)
    columns = {"event": "userflags"} if "mcpl" in name else None
    q = sources.read(path, columns=columns)
    assert q.event.to_list() == [0, 2, 3, 4]
    assert ak.num(q.primaries, axis=1).to_list() == [2, 5, 3, 20]
    assert_same(ak.flatten(q.primaries), flat)
    # joined runs have the same numbers twice, which must not join their events
    twice = sources.read(sources.write(path, sources.repeat(q, 2)), columns=columns)
    assert ak.num(twice.primaries, axis=1).to_list() == [2, 5, 3, 20] * 2
    empty = sources.read(sources.write(path, p[:0]), columns=columns)
    assert len(empty) == 0


def test_trees(tmp_path):
    uproot = pytest.importorskip("uproot")
    path = tmp_path / "a.root"
    with uproot.recreate(path) as file:
        hits = {"Ekin_MeV": np.arange(1.0, 5), "ID": np.array([1, 1, 0, 0])}
        for name in ("hits", "more"):
            file.mktree(name, {k: v.dtype for k, v in hits.items()}).extend(hits)
    with pytest.raises(ValueError, match="'hits', 'more'"):
        sources.read(path)
    p = sources.read(path, tree="hits", columns={"event": "ID"}, start=1)
    assert p.primaries.energy.to_list() == [[3000, 4000], [2000]]


def test_names_and_codes(tmp_path):
    names = ["e-", "e+", "neutron", "alpha", "Co60", "U235"]
    p = ak.zip({"particle": names, "energy": np.ones(6)}, depth_limit=1)
    with pytest.raises(ValueError, match="need the position, direction of each"):
        sources.write(tmp_path / "a.mcpl", p)
    axis = records([(0, 0, 1)] * 6)
    p = ak.with_field(ak.with_field(p, axis, "position"), axis, "direction")
    codes = [11, -11, 2112, 1000020040, 1000270600, 1000922350]
    q = sources.read(sources.write(tmp_path / "a.mcpl", p))
    assert q.pdg.to_list() == codes
    assert q.weight.to_list() == [1] * 6
    excited = ak.with_field(p, ["Am242[48.6]"] * 6, "particle")
    with pytest.raises(ValueError, match="excited state"):
        sources.write(tmp_path / "a.mcpl", excited)
    path = sources.write(tmp_path / "a.csv", excited, histories=1e6)
    assert sources.read(path).particle.to_list() == ["Am242[48.6]"] * 6
    assert sources.header(path)["histories"] == 1e6
    wrong = ak.with_field(p, ["geantino"] * 6, "particle")
    with pytest.raises(ValueError, match="PDG code of 'geantino'"):
        sources.write(tmp_path / "a.mcpl", wrong)


IAEA = """$FILE_TYPE:
0
$RECORD_CONTENTS:
    1     // X is stored ?
    1     // Y is stored ?
    0     // Z is stored ?
    1     // U is stored ?
    1     // V is stored ?
    1     // W is stored ?
    0     // Weight is stored ?
    1     // Extra floats stored ?
    2     // Extra longs stored ?
    3     // ZLAST
    2     // LATCH
    {kind}     // the second one
$RECORD_CONSTANT:
   80.0     // Constant Z
    0.5     // Constant Weight
$RECORD_LENGTH:
33
$BYTE_ORDER:
{order}
$ORIG_HISTORIES:
1000
$PARTICLES:
4
$TITLE:
A test
"""


@pytest.mark.parametrize("kind", [0, 1])
@pytest.mark.parametrize("order", ["<", ">"])
def test_iaea(tmp_path, order, kind):
    """By hand; compared with the library of the IAEA during development."""
    number = 1234 if order == "<" else 4321
    path = tmp_path / "linac_10x10.IAEAheader"
    path.write_text(IAEA.format(kind=kind, order=number))
    rows = [  # a new history has a negative energy, or a number above 0 if kind is 1
        (1, -6.0, 1, 2, 0.6, 0, 9, 5, 3),
        (-2, 0.5, 3, 4, 0, 0.8, 9, 5, 0),
        (3, -1.5, 0, 0, 0, 0, 9, 5, 0 if kind else 1),
        (-4, -2.0, 0, 0, 0, 0, 9, 5, 7),
    ]
    data = b"".join(struct.pack(f"{order}b6f2i", *row) for row in rows)
    path.with_suffix(".IAEAphsp").write_bytes(data)
    p = sources.read(path)
    assert p.event.to_list() == ([1, 2] if kind else [1, 2, 3])
    f = ak.flatten(p.primaries)
    assert f.pdg.to_list() == [22, 11, -11, 2112]
    assert f.energy.to_list() == [6000, 500, 1500, 2000]
    assert f.weight.to_list() == [0.5] * 4
    assert vectors(f.position)[:2].tolist() == [[1, 2, 80], [3, 4, 80]]
    expected = np.array([[0.6, 0, 0.8], [0, 0.8, -0.6], [0, 0, 1], [0, 0, -1]])
    assert vectors(f.direction) == pytest.approx(expected, abs=1e-6)
    head = sources.header(path)
    assert (head["histories"], head["particles"]) == (1000, 4)
    assert head["title"] == "A test"
    part = sources.read(path.with_suffix(".IAEAphsp"), start=0, stop=2)
    assert ak.flatten(part.primaries).to_list() == f[:2].to_list()
    path.with_suffix(".IAEAphsp").write_bytes(data[:-1])
    with pytest.raises(ValueError, match="has 131 bytes"):
        sources.read(path)


# --- tools


def test_times():
    n = 40_000
    flat = ak.zip({"energy": np.ones(n)}, depth_limit=1)
    t = np.asarray(sources.add_times(flat, 4, start=1, seed=1).time)
    assert t.min() >= 1
    assert t.max() <= 5
    assert abs(t.mean() - 3) < 5 * 4 / math.sqrt(12 * n)
    t = np.asarray(sources.add_times(flat, 2, shape="gaussian", start=7, seed=2).time)
    assert abs(t.mean() - 7) < 5 * t.std() / math.sqrt(n)
    # by the meaning of the width: at 1 from the middle there is half of the density
    near, far = np.sum(np.abs(t - 7) < 0.05), np.sum(np.abs(np.abs(t - 7) - 1) < 0.05)
    assert abs(far / 2 - near / 2) < 5 * math.sqrt(near / 4 + far / 4)
    t = sources.add_times(flat, 0.5, period=10, pulses=4, seed=3).time
    pulse, rest = np.divmod(np.asarray(t), 10)
    assert rest.max() <= 0.5
    counts = np.bincount(pulse.astype(int))
    assert len(counts) == 4
    assert np.all(np.abs(counts - n / 4) < 5 * math.sqrt(n / 4))

    # particles of an event stay together, and what they had is kept
    times = {"event": [1, 1, 2], "time": [0.0, 5.0, 1.0]}
    p = sources.add_times(sources.from_columns(times), 100, seed=4)
    (a, b), (c,) = p.primaries.time.to_list()
    assert b - a == pytest.approx(5)
    assert c != a
    for wrong in ({"pulses": 3}, {"period": 3.0}, {"shape": "square"}, {"pulses": 0}):
        with pytest.raises(ValueError, match=r"period|shape|pulses"):
            sources.add_times(flat, 1, **wrong)


@pytest.mark.parametrize("distance", [2, 100, 1e6])
def test_isotropic_towards(distance):
    n, radius = 200_000, 1.0
    position = np.array([1.0, -2.0, 0.5])
    axis = np.array([2.0, -1, 2]) / 3
    center = position + distance * axis
    direction, weight = sources.isotropic_towards(n, position, center, radius, seed=1)
    d = vectors(direction)
    assert np.linalg.norm(d, axis=1) == pytest.approx(np.ones(n))
    assert weight.max() == pytest.approx(10)
    # moments of an isotropic source, and the solid angle of a sphere
    values = np.column_stack(
        [
            np.ones(n),
            d,
            d**2,
            d @ axis > 0.5,
            np.linalg.norm(np.cross(d, axis), axis=1) * distance < radius,
        ]
    )
    values[:, -1] *= d @ axis > 0
    solid = (
        radius**2 / distance**2 / (2 * (1 + math.sqrt(1 - (radius / distance) ** 2)))
    )
    expected = np.array([1, 0, 0, 0, 1 / 3, 1 / 3, 1 / 3, 0.25, solid])
    scores = values * weight[:, None]
    error = scores.std(axis=0) / math.sqrt(n)
    assert np.all(np.abs(scores.mean(axis=0) - expected) < 5 * error)
    assert error[-1] < 2e-3 * solid
    # evenly spread over the target, seen from the source
    if distance > 50:
        r2 = (np.linalg.norm(np.cross(d, axis), axis=1) * distance / radius) ** 2
        r2 = r2[values[:, -1] > 0]
        assert abs(r2.mean() - 0.5) < 5 / math.sqrt(12 * len(r2)) + 1e-4


def test_isotropic_from_many_points():
    points = np.array([(0, 0, 0), (0, 0, 9.5), (0, 0, 20)] * 1000, dtype=float)
    direction, weight = sources.isotropic_towards(3000, points, (0, 0, 10), 1, seed=2)
    assert np.all(weight[1::3] == 1)  # these are in the target
    z = np.asarray(direction.z)
    aimed = weight < 0.5
    assert np.all(z[::3][aimed[::3]] > 0)
    assert np.all(z[2::3][aimed[2::3]] < 0)
    for wrong in ({"fraction": 1}, {"target_radius": 0}, {"position": (0, 0)}):
        arguments = {"position": (0, 0, 0), "target_center": (1, 0, 0)}
        arguments.update({"target_radius": 1, **wrong})
        with pytest.raises(ValueError, match=r"fraction|radius|position"):
            sources.isotropic_towards(5, **arguments)


# --- with Geant4

GDML = """<gdml><define/><materials/><solids>
<box name="W" x="600" y="600" z="600"/><box name="s" x="400" y="400" z="40"/>
<box name="p" x="590" y="590" z="0.1"/><orb name="d" r="40"/></solids><structure>
<volume name="sv"><materialref ref="{slab}"/><solidref ref="s"/></volume>
<volume name="pv"><materialref ref="G4_Galactic"/><solidref ref="p"/></volume>
<volume name="dv"><materialref ref="{ball}"/><solidref ref="d"/></volume>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/>
<physvol name="slab"><volumeref ref="sv"/></physvol>
<physvol name="plane"><volumeref ref="pv"/><position z="60"/></physvol>
<physvol name="detector"><volumeref ref="dv"/><position z="120"/></physvol>
</volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""
VOID = "G4_Galactic"


def mean(x):
    x = np.asarray(x)
    return x.mean(), x.std() / math.sqrt(len(x))


@needs_geant4
def test_two_stages(tmp_path):
    """A second run from a plane has to give the result of one run through all."""
    n = 6000
    with g4.Application(gdml=GDML.format(slab="G4_Fe", ball="G4_BGO"), seed=1) as app:
        app.generator.particle("gamma").energy(1, "MeV")
        app.generator.position(0, 0, -20, "cm").direction(0, 0, 1)
        app.set_event_fields({"id", "step_energy", "step_volume", "step_volume_post"})
        events = app.run(n)
        with pytest.raises(ValueError, match=r"track_particle.*CROSSING_FIELDS"):
            sources.crossing(events, "plane")
        single = np.asarray(events.energy_in_volume("detector"))
        app.set_event_fields(sources.CROSSING_FIELDS)
        events = app.run(n)
        with pytest.warns(UserWarning, match="no particle came to 'plan'"):
            assert len(sources.crossing(events, "plan")) == 0
        entered = sources.crossing(events, "plane")
    p = ak.flatten(entered.primaries)
    # on one of the faces, and later than light in a straight line
    assert set(np.round(p.position.z, 6).tolist()) <= {5.995, 6.005}
    assert ak.all(p.time * 29979.2458 > 20 + p.position.z - 1e-6)
    straight = p[(p.energy == 1000) & (p.direction.z == 1)]
    # attenuation of 4 cm of iron: XCOM has 0.05995 cm2/g at 1 MeV
    expected = n * math.exp(-0.05995 * 7.874 * 4)
    assert abs(len(straight) - expected) < 5 * math.sqrt(expected) + 0.01 * expected

    path = sources.write(tmp_path / "plane.mcpl.gz", entered, histories=n)
    second = sources.read(path, columns={"event": "userflags"})
    with g4.Application(gdml=GDML.format(slab=VOID, ball="G4_BGO"), seed=2) as app:
        app.set_event_fields({"id", "step_energy", "step_volume"})
        deposits = np.asarray(app.run(second).energy_in_volume("detector"))
    two = np.zeros(int(sources.header(path)["histories"]))
    two[np.asarray(second.event)] = deposits
    for score in (lambda x: x, lambda x: x > 0, lambda x: x > 900):
        (a, ea), (b, eb) = mean(score(single)), mean(score(two))
        assert ea < 0.12 * a
        assert abs(a - b) < 5 * math.hypot(ea, eb)


@needs_geant4
def test_primaries_in_geant4():
    with g4.Application(gdml=GDML.format(slab=VOID, ball=VOID), seed=3) as app:
        # the codes have to be those of Geant4
        names = [*sources._PARTICLES, "Co60", "Fe56", "U235", "Fm257"]
        columns = {"pdg": [sources._pdg_code(name) for name in names]}
        beam = {"energy": 1e3, "x": 0, "y": 0, "z": -10, "dx": 0, "dy": 0, "dz": 1}
        app.set_event_fields({"id", "primaries"})
        app.set_decay_time_limit(1)  # some of the ions live long
        primaries = app.run(sources.from_columns(columns, beam)).primaries
        assert primaries.particle[:, 0].to_list() == names

        # an isotropic source, seen by a ball of 4 cm at a distance of 22 cm
        n = 2000
        direction, weight = sources.isotropic_towards(
            n, (0, 0, -10), (0, 0, 12), 4, seed=4
        )
        app.set_event_fields(sources.CROSSING_FIELDS)
        source = ak.zip({"direction": direction, "weight": weight}, depth_limit=1)
        app.generator.particle("gamma").energy(1, "MeV").position(0, 0, -10, "cm")
        entered = sources.crossing(app.run(source), "detector")
        solid = (1 - math.sqrt(1 - (4 / 22) ** 2)) / 2
        p = ak.flatten(entered.primaries)
        score = np.zeros(n)
        score[np.asarray(entered.event)] = p.weight
        value, error = mean(score)
        assert error < 0.02 * solid
        assert abs(value - solid) < 5 * error
        distance = np.linalg.norm(vectors(p.position) - [0, 0, 12], axis=1)
        assert distance == pytest.approx(np.full(len(p), 4.0))

        # start times, and the limit for neutrons that the documentation warns about
        columns = {"pdg": np.full(20, 2112)}
        neutrons = sources.from_columns(columns, {**beam, "time": 1})
        speed = 29979.2458 * math.sqrt(1 - (1 + 1 / 939.565) ** -2)  # cm/us
        found = sources.crossing(
            app.run(sources.add_times(neutrons, 0, start=2)), "detector"
        )
        times = np.asarray(ak.flatten(found.primaries.time))
        assert times == pytest.approx(np.full(20, 3 + 18 / speed), rel=1e-6)
        late = sources.add_times(neutrons, 5, start=20, seed=1)
        app.command("/physics_engine/neutron/timeLimit 1 s")
        assert len(sources.crossing(app.run(late), "detector")) == 20
