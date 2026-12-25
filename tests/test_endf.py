from __future__ import annotations

import os
import warnings
import zlib

import awkward as ak
import numpy as np
import pytest

from geant4_python_application import Application, endf

# The isotopes and resonances below are invented. Files are written by the small
# formatter that comes first; expected values come from textbook formulas, not from
# the module.


def number(x: float) -> str:
    """An ENDF number of 11 characters: 1.234567+5"""
    if x == 0:
        return " 0.000000+0"
    mantissa, exponent = f"{x:.6e}".split("e")
    if abs(int(exponent)) > 9:
        mantissa, exponent = f"{x:.5e}".split("e")
    return f"{mantissa}{int(exponent):+d}".rjust(11)


class Section:
    def __init__(self, mf: int, mt: int):
        self.mf, self.mt, self.lines = mf, mt, []

    def values(self, values) -> Section:
        for i in range(0, len(values), 6):
            self.lines.append("".join(number(v) for v in values[i : i + 6]))
        return self

    def cont(self, c1, c2, l1, l2, n1, n2) -> Section:
        whole = "".join(f"{int(v):11d}" for v in (l1, l2, n1, n2))
        self.lines.append(number(c1) + number(c2) + whole)
        return self

    def list(self, c1, c2, l1, l2, n2, values) -> Section:
        return self.cont(c1, c2, l1, l2, len(values), n2).values(values)

    def tab1(self, c1, c2, l1, l2, x, y, law=2) -> Section:
        self.cont(c1, c2, l1, l2, 1, len(x))
        self.lines.append(f"{len(x):11d}{law:11d}")
        return self.values(np.column_stack([x, y]).ravel())

    def tab2(self, n, law=2) -> Section:
        self.cont(0, 0, 0, 0, 1, n)
        self.lines.append(f"{n:11d}{law:11d}")
        return self


ALWAYS = np.array([1e-5, 2e7])


def write(
    path,
    tables,
    file2=None,
    angles=None,
    za=79197,
    awr=195.274,
    isomer=0,
    lrp=None,
    temperature=0,
    sublibrary=10,
    material=7925,
):
    """``tables`` is {MT: (energies, cross sections[, law])}"""
    if lrp is None:
        lrp = 0 if file2 is None else 1
    head = Section(1, 451).cont(za, awr, lrp, 0, 0, 0)
    head.cont(0, 0, 0, isomer, 0, 6).cont(1, 2e7, 0, 0, sublibrary, 8)
    head.cont(temperature, 0, 0, 0, 0, 0)
    sections = [head] + ([file2] if file2 else [])
    for mt, (x, y, *law) in sorted(tables.items()):
        table = Section(3, mt).cont(za, awr, 0, 0, 0, 0)
        sections.append(table.tab1(0, 0, 0, 0, x, y, *law))
    sections += [angles] if angles else []
    lines = ["invented".ljust(66) + "   1 0  0"]
    for i, section in enumerate(sections):
        end = f"{material:4d}{section.mf:2d}{section.mt:3d}"
        lines += [line.ljust(66) + end for line in section.lines]
        # ends of the section, the file, the material and the tape
        lines.append(" " * 66 + f"{material:4d}{section.mf:2d}  0")
        if sections[i + 1 :] and sections[i + 1].mf == section.mf:
            continue
        lines.append(" " * 66 + f"{material:4d} 0  0")
    lines += [" " * 66 + "   0 0  0", " " * 66 + "  -1 0  0"]
    path.write_text("\n".join(lines) + "\n")
    return path


def resonances(
    formalism,
    rows,
    spin=0.0,
    radius=0.9,
    l=0,  # noqa: E741
    awr=195.274,
    last=1e4,
    choice=1,
):
    """File 2 with one resolved range and one angular momentum."""
    file2 = Section(2, 151).cont(79197, awr, 0, 0, 1, 0).cont(79197, 1, 0, 0, 1, 0)
    file2.cont(1e-5, last, 1, formalism, 0, choice).cont(spin, radius, 0, 0, 1, 0)
    return file2.list(awr, 0, l, 0, len(rows), np.ravel(rows))


FLAT = {2: (ALWAYS, [0, 0]), 102: (ALWAYS, [0, 0])}


def wave_number(energy, awr=195.274):
    """In 1/(10 fm), from sqrt(2 m E) / (hbar c)."""
    reduced = awr / (awr + 1)
    return reduced * np.sqrt(2 * 939.565420e6 * energy) / 197.32698e6 * 10


def at(energy, points):
    return np.interp(energy, *points)


def random_energies(low, high, n=3000):
    return np.exp(np.random.default_rng(1).uniform(np.log(low), np.log(high), n))


@pytest.mark.parametrize(
    ("law", "expected"),
    [
        (1, lambda e: np.where(e < 100, 4.0, 1.0)),
        (2, lambda e: np.interp(e, [1, 100], [4, 1])),
        (3, lambda e: 4 - 1.5 * np.log10(e)),
        (4, lambda e: 4 * 0.25 ** ((e - 1) / 99)),
        (5, lambda e: 4 * e ** (np.log(0.25) / np.log(100))),
    ],
)
def test_interpolation_laws(tmp_path, law, expected):
    table = [1, 100], [4, 1], law
    path = write(tmp_path / "x", {2: ([1, 100], [1, 1]), 102: table})
    energy = random_energies(1, 99.99)
    points = endf.read_endf(path).cross_section("Capture", 1e-4)
    assert np.all(np.diff(points[0]) > 0)
    np.testing.assert_allclose(at(energy, points), expected(energy), rtol=1.1e-4)


def test_tolerance_and_steps(tmp_path):
    x = [1e-5, 1e3, 1e3, 2e7]
    tables = {2: (ALWAYS, [9, 9]), 102: (x, [1e4, 1, 5, 2], 5)}
    evaluation = endf.read_endf(write(tmp_path / "x", tables))
    energy, values = evaluation.cross_section("Capture", 1e-2)
    assert np.all(np.diff(energy) > 0)
    # 1/v, then a step at 1 keV
    low = random_energies(1e-5, 999)
    error = np.abs(at(low, (energy, values)) / np.sqrt(1e3 / low) - 1)
    assert 1e-3 < error.max() < 1.01e-2
    assert at(1e3 * (1 - 1e-6), (energy, values)) == pytest.approx(1, rel=1e-3)
    assert at(1e3, (energy, values)) == pytest.approx(5)
    with pytest.raises(ValueError, match="tolerance"):
        evaluation.cross_section("Capture", 0)


@pytest.mark.parametrize("formalism", [1, 2, 3])
def test_single_resonance(tmp_path, formalism):
    """One s-wave resonance: the three formalisms are the same Breit-Wigner formula."""
    er, neutron, gamma, fission = 5.0, 0.016, 0.12, 0.03
    if formalism == 3:
        row = [er, 0.5, neutron, gamma, fission, 0]
    else:
        row = [er, 0.5, neutron + gamma + fission, neutron, gamma, fission]
    file2 = resonances(formalism, [row], radius=0.95)
    tables = {**FLAT, 18: (ALWAYS, [0, 0])}
    evaluation = endf.read_endf(write(tmp_path / "x", tables, file2))

    e = random_energies(1e-4, 1e3)
    k = wave_number(e)
    width = neutron * np.sqrt(e / er)
    total = width + gamma + fission
    # the collision function; g = 1 for a target of spin 0
    u = np.exp(-2j * k * 0.95) * (1 + 1j * width / (er - e - 0.5j * total))
    line = np.pi / k**2 * width / ((e - er) ** 2 + total**2 / 4)
    expected = {
        "Elastic": np.pi / k**2 * np.abs(1 - u) ** 2,
        "Capture": line * gamma,
        "Fission": line * fission,
    }
    for reaction, values in expected.items():
        found = at(e, evaluation.cross_section(reaction))
        np.testing.assert_allclose(found, values, rtol=1.2e-3, err_msg=reaction)
    assert not evaluation.cross_section("Inelastic")[1].any()


def test_multilevel_breit_wigner(tmp_path):
    """Interference of resonances of the same spin, and none between spins 1 and 2."""
    rows = [
        (-3, 2, 0.05, 0.12),
        (4.9, 2, 0.015, 0.124),
        (8, 2, 0.4, 0.1),
        (7, 1, 0.3, 0.2),
    ]
    file2 = resonances(2, [[er, j, n + c, n, c, 0] for er, j, n, c in rows], spin=1.5)
    evaluation = endf.read_endf(write(tmp_path / "x", FLAT, file2))
    e = random_energies(1e-3, 100)
    k = wave_number(e)
    expected = 0
    for j in (1, 2):
        u = 1
        for er, spin, neutron, gamma in rows:
            if spin == j:
                width = neutron * np.sqrt(e / abs(er))
                u = u + 1j * width / (er - e - 0.5j * (width + gamma))
        u = u * np.exp(-2j * k * 0.9)
        expected += (2 * j + 1) / 8 * np.pi / k**2 * np.abs(1 - u) ** 2
    found = at(e, evaluation.cross_section("Elastic"))
    np.testing.assert_allclose(found, expected, rtol=1.2e-3)


def test_reich_moore_with_fission(tmp_path):
    """Overlapping levels, two fission channels; compared with the level matrix."""
    er = np.array([-1.0, 2.0, 2.3, 5.0])
    neutron = np.array([0.02, 0.03, 0.01, 0.05])
    gamma = np.array([0.04, 0.04, 0.05, 0.04])
    first = np.array([0.1, -0.3, 0.2, 0.05])
    second = np.array([0.0, 0.1, -0.2, -0.4])
    j = np.full(4, 3.0)
    file2 = resonances(
        3, np.column_stack([er, j, neutron, gamma, first, second]), spin=3.5
    )
    tables = {**FLAT, 18: (ALWAYS, [0, 0])}
    evaluation = endf.read_endf(write(tmp_path / "x", tables, file2))
    e = random_energies(1e-2, 20, 400)
    k = wave_number(e)
    fission, capture, elastic = np.zeros((3, len(e)))
    for i, energy in enumerate(e):
        # U = 1 + i a A a^T, with the inverse of A = (E_r - E) - i/2 (sum a a + gamma)
        a = np.column_stack(
            [
                np.sqrt(neutron * np.sqrt(energy / np.abs(er))),
                np.sign(first) * np.sqrt(np.abs(first)),
                np.sign(second) * np.sqrt(np.abs(second)),
            ]
        )
        matrix = np.diag(er - energy - 0.5j * gamma) - 0.5j * a @ a.T
        u = np.eye(3) + 1j * a.T @ np.linalg.inv(matrix) @ a
        elastic[i] = abs(1 - u[0, 0] * np.exp(-2j * k[i] * 0.9)) ** 2
        fission[i] = (np.abs(u[0, 1:]) ** 2).sum()
        capture[i] = 1 - (np.abs(u[0]) ** 2).sum()
    scale = np.pi / k**2 * 7 / 16
    # the other spin that l=0 can make, J=4, has no resonance
    potential = np.pi / k**2 * 9 / 16 * 4 * np.sin(k * 0.9) ** 2
    for name, values in (
        ("Elastic", elastic * scale + potential),
        ("Fission", fission * scale),
        ("Capture", capture * scale),
    ):
        found = at(e, evaluation.cross_section(name))
        np.testing.assert_allclose(found, values, rtol=1.2e-3, err_msg=name)


@pytest.mark.parametrize("formalism", [2, 3])
def test_p_wave(tmp_path, formalism):
    """Penetrability of l=1, and hard-sphere scattering of all its spins."""
    er, neutron, gamma = 400.0, 1e-4, 0.5
    if formalism == 3:
        row = [er, 1.5, neutron, gamma, 0, 0]
    else:
        row = [er, 1.5, neutron + gamma, neutron, gamma, 0]
    # with choice=0 the penetrability has the channel radius 0.123 (m A)^(1/3) + 0.08
    file2 = resonances(formalism, [row], l=1, radius=0.6, choice=0, last=1e5)
    evaluation = endf.read_endf(write(tmp_path / "x", FLAT, file2))
    radius = 0.123 * (1.008665 * 195.274) ** (1 / 3) + 0.08

    def penetrability(energy):
        rho = wave_number(energy) * radius
        return rho**3 / (1 + rho**2)

    e = random_energies(1e-2, 300)
    width = neutron * penetrability(e) / penetrability(er)
    expected = 2 * np.pi / wave_number(e) ** 2 * width * gamma
    expected /= (e - er) ** 2 + gamma**2 / 4
    found = at(e, evaluation.cross_section("Capture"))
    np.testing.assert_allclose(found, expected, rtol=2e-3, atol=2e-9)

    e = random_energies(3e4, 9e4)
    rho = wave_number(e) * 0.6
    phase = rho - np.arctan(rho)
    expected = 4 * np.pi / wave_number(e) ** 2 * 3 * np.sin(phase) ** 2
    found = at(e, evaluation.cross_section("Elastic"))
    np.testing.assert_allclose(found, expected, rtol=3e-3)


@pytest.mark.parametrize("fission_table", [False, True])
def test_unresolved(tmp_path, fission_table):
    """Averages over sampled resonance widths, from chi-squared distributions."""
    spacing, reduced, gamma, radius, spin = 5.0, 4e-4, 0.05, 0.9, 0.5
    energies = np.array([100.0, 150, 200])
    fission = 0.2 * energies / 100 if fission_table else np.zeros(3)
    file2 = Section(2, 151).cont(79197, 195.274, 0, 0, 1, 0)
    file2.cont(79197, 1, 0, int(fission_table), 1, 0).cont(100, 200, 2, 1, 0, 1)
    if fission_table:
        file2.list(spin, radius, 0, 0, 1, energies)
        file2.cont(195.274, 0, 0, 0, 1, 0)
        file2.list(0, 0, 0, 2, 0, [spacing, 1, 1, reduced, gamma, 0, *fission])
    else:
        file2.cont(spin, radius, 0, 0, 1, 0)
        file2.list(195.274, 0, 0, 0, 1, [spacing, 1, 1, reduced, gamma, 0])
    capture_table = [1e-5, 100, 100, 200, 200, 2e7], [0, 0, 1, 1, 0, 0]
    tables = {**FLAT, 102: capture_table}
    path = write(tmp_path / "x", tables, file2)
    evaluation = endf.read_endf(path)

    rng = np.random.default_rng(3)
    n = 400_000
    for energy, fission_width in zip(energies[:2], fission[:2]):
        k = wave_number(energy)
        g_n = reduced * np.sqrt(energy) * rng.chisquare(1, n)
        g_f = fission_width * rng.chisquare(2, n) / 2
        total = g_n + g_f + gamma
        sine2 = np.sin(k * radius) ** 2
        scale = 2 * np.pi**2 / k**2 * (3 / 4) / spacing
        samples = {
            "Capture": scale * g_n * gamma / total + 1,  # the table adds 1 b
            "Fission": scale * g_n * g_f / total,
            "Elastic": scale * (g_n**2 / total - 2 * g_n * sine2)
            + 4 * np.pi / k**2 * sine2,
        }
        for name, values in samples.items():
            found = at(energy, evaluation.cross_section(name))
            error = values.std() / np.sqrt(n)
            assert abs(found - values.mean()) <= 5 * error + 1e-12, name
            assert error <= 0.01 * values.mean()
    # nothing is added where the file says that the tables are complete (LSSF=1)
    if not fission_table:
        file2.lines[3] = file2.lines[3][:22] + "          1" + file2.lines[3][33:]
        complete = endf.read_endf(write(tmp_path / "y", tables, file2))
        assert at(150, complete.cross_section("Capture")) == pytest.approx(1)


def test_resonances_only_where_the_file_wants_them(tmp_path):
    file2 = resonances(3, [[5, 0.5, 0.01, 0.1, 0, 0]], last=100)
    tables = {2: (ALWAYS, [3, 3]), 102: (ALWAYS, [2, 2])}
    evaluation = endf.read_endf(write(tmp_path / "x", tables, file2))
    capture = evaluation.cross_section("Capture")
    assert at(5, capture) > 1000
    capture[1][:] *= 2  # the caller owns the arrays
    capture = evaluation.cross_section("Capture")
    assert at([101, 1e5], capture) == pytest.approx([2, 2])
    # processed files (PENDF) keep the parameters but contain the cross sections
    processed = endf.read_endf(write(tmp_path / "y", tables, file2, lrp=2))
    assert set(processed.cross_section("Capture")[1]) == {2.0}


def test_inelastic_is_the_sum_of_the_other_reactions(tmp_path):
    high = [1e6, 2e7]
    tables = {
        1: (ALWAYS, [99, 99]),
        2: (ALWAYS, [3, 3]),
        3: (ALWAYS, [99, 99]),
        # n' only as levels, (n,p) as sum and levels, a lumped channel at the end
        51: (high, [1, 1]),
        91: (high, [2, 2]),
        102: (ALWAYS, [50, 50]),
        103: (ALWAYS, [0.1, 0.1]),
        600: (ALWAYS, [0.1, 0.1]),
        16: ([1e7, 1.5e7], [4, 4]),
        5: ([1.5e7, 2e7], [8, 8]),
        203: (ALWAYS, [99, 99]),
        444: (ALWAYS, [99, 99]),
    }
    evaluation = endf.read_endf(write(tmp_path / "x", tables))
    energy, values = evaluation.cross_section("Inelastic")
    assert np.all(np.diff(energy) > 0)
    found = at([1, 9.9e5, 1.1e6, 1.2e7, 1.6e7, 2e7], (energy, values))
    np.testing.assert_allclose(found, [0.1, 0.1, 3.1, 7.1, 11.1, 11.1])
    assert values.max() < 11.2  # no double counting where MT=16 ends and MT=5 begins
    assert evaluation.cross_section(4)[1].max() == pytest.approx(3)
    assert set(evaluation.cross_section(107)[1]) == {0.0}
    with pytest.raises(ValueError, match="sum"):
        evaluation.cross_section(1)
    with pytest.raises(ValueError, match="unknown reaction"):
        evaluation.cross_section("elastic")

    del tables[51], tables[91], tables[103], tables[600], tables[16], tables[5]
    with pytest.raises(ValueError, match="MT=3"):
        endf.read_endf(write(tmp_path / "y", tables)).cross_section("Inelastic")


def test_refused_files(tmp_path):
    limited = resonances(7, [[5, 0.5, 0.01, 0.1, 0, 0]])
    for options, message in (
        ({"temperature": 293.6}, "Doppler"),
        ({"sublibrary": 0}, "incident-neutron"),
        ({"file2": limited}, "RECONR"),
        ({"lrp": 1}, "file 2"),
        ({"za": 101258}, "Z=101"),
    ):
        path = write(tmp_path / "x", FLAT, **options)
        with pytest.raises(ValueError, match=message):
            endf.read_endf(path)
    with pytest.raises(ValueError, match="MT=2"):
        endf.read_endf(write(tmp_path / "x", {102: (ALWAYS, [1, 1])}))

    good = write(tmp_path / "x", FLAT)
    text = good.read_text()
    good.write_text("\n".join(text.splitlines()[:-6]))
    with pytest.raises(ValueError, match="too early"):
        endf.read_endf(good)
    other = write(tmp_path / "y", FLAT, material=1).read_text()
    good.write_text(text + other)
    with pytest.raises(ValueError, match=r"\[1, 7925\]"):
        endf.read_endf(good)
    assert endf.read_endf(good, 1).material == 1
    with pytest.raises(ValueError, match="no material"):
        endf.read_endf(good, 2)
    good.write_text("nothing")
    with pytest.raises(ValueError, match="not an ENDF-6 file"):
        endf.read_endf(good)


# ------------------------------------------------------------------ library


def put(path, energy, values):
    path.parent.mkdir(parents=True, exist_ok=True)
    pairs = " ".join(f"{e} {v}" for e, v in zip(energy, values))
    path.with_name(path.name + ".z").write_bytes(
        zlib.compress(f"0 0 {len(energy)}\n{pairs}\n".encode())
    )


@pytest.fixture
def base(tmp_path):
    """A library with gold and with natural carbon."""
    base = tmp_path / "G4NDL"
    for name in ("79_197_Gold", "6_nat_Carbon"):
        for channel in ("Elastic", "Capture"):
            put(base / channel / "CrossSection" / name, ALWAYS, [1, 1])
            put(base / channel / "FS" / name, [], [])
        put(base / "Inelastic/CrossSection" / name, [1e6, 2e6, 2e7], [0, 1, 1])
        put(base / "Inelastic/F01" / name, [], [])
    put(base / "Elastic/FS/80_200_Mercury", [], [])
    (base / "Fission/CrossSection").mkdir(parents=True)
    (base / "ThermalScattering").mkdir()
    (base / "ThermalScattering/water").write_text("water")
    return base


GOLD = {
    2: (ALWAYS, [7, 7]),
    4: ([1.1e6, 2e7], [0, 3]),
    102: (ALWAYS, [98, 98]),
}


@pytest.mark.parametrize("copy", [False, True])
def test_overlay(tmp_path, base, copy):
    before = {p: p.read_bytes() for p in base.rglob("*") if p.is_file()}
    path = write(tmp_path / "gold", GOLD)
    out = endf.overlay([path], tmp_path / "new", base, copy=copy)
    assert out == tmp_path / "new"
    assert {p: p.read_bytes() for p in base.rglob("*") if p.is_file()} == before
    # all files are there, and only the three cross sections differ
    files = {p.relative_to(out) for p in out.glob("*/*/*")}
    assert files == {p.relative_to(base) for p in base.glob("*/*/*")}
    changed = [f for f in files if (out / f).read_bytes() != (base / f).read_bytes()]
    expected = {"Elastic": 7, "Capture": 98, "Inelastic": 3}
    assert {f.parts for f in changed} == {
        (c, "CrossSection", "79_197_Gold.z") for c in expected
    }
    for channel, value in expected.items():
        file = out / channel / "CrossSection/79_197_Gold"
        assert at(2e7, endf.read_g4ndl(file)) == value
    assert (out / "ThermalScattering/water").read_text() == "water"
    assert any(p.is_symlink() for p in out.rglob("*")) != copy

    with pytest.raises(FileExistsError, match="new directory"):
        endf.overlay(path, out, base)


def test_file_format(tmp_path, base):
    out = endf.overlay(write(tmp_path / "gold", GOLD), tmp_path / "new", base)
    text = zlib.decompress((out / "Inelastic/CrossSection/79_197_Gold.z").read_bytes())
    # an optional source, two numbers that Geant4 skips, the number of points
    words = text.split()
    assert words[0] == b"G4NDL"
    assert words[2:5] == [b"0", b"0", str((len(words) - 5) // 2).encode()]
    energy = np.array(words[5::2], dtype=float)
    assert energy[0] == 1e-5
    assert energy[-1] == 2e7


def test_names_and_base(tmp_path, base, monkeypatch):
    path = write(tmp_path / "x", FLAT, za=95242, isomer=1)
    assert endf.read_endf(path).g4ndl_name == "95_242m1_Americium"
    path = write(tmp_path / "x", FLAT, za=6000)
    assert endf.read_endf(path).g4ndl_name == "6_nat_Carbon"
    # C-12 can use the final states of natural carbon
    path = write(tmp_path / "x", GOLD, za=6012)
    monkeypatch.setenv("G4NEUTRONHPDATA", str(base))
    out = endf.overlay(path, tmp_path / "new")
    folder = out / "Capture/CrossSection"
    assert sorted(p.name for p in folder.iterdir()) == [
        "6_12_Carbon.z",
        "6_nat_Carbon.z",
        "79_197_Gold.z",
    ]


def test_overlay_refuses(tmp_path, base):
    new = tmp_path / "new"
    mercury = write(tmp_path / "x", GOLD, za=80200)
    with pytest.raises(ValueError, match="no final states for the capture"):
        endf.overlay(mercury, new, base)
    gold = write(tmp_path / "gold", GOLD)
    with pytest.raises(ValueError, match="same isotope"):
        endf.overlay([gold, gold], new, base)
    with pytest.raises(ValueError, match="at least one"):
        endf.overlay([], new, base)
    with pytest.raises(FileNotFoundError, match="not a G4NDL library"):
        endf.overlay(gold, new, tmp_path)
    with pytest.raises(ValueError, match="inside"):
        endf.overlay(gold, base / "new", base)
    assert not new.exists()


def test_overlay_warns_about_thresholds(tmp_path, base):
    early = {**GOLD, 4: ([5e5, 2e7], [0, 3])}
    with pytest.warns(UserWarning, match="leave neutrons"):
        endf.overlay(write(tmp_path / "x", early), tmp_path / "a", base)
    fission = {**GOLD, 18: ([1e7, 2e7], [0, 1])}
    with pytest.warns(UserWarning, match="no fission for Z=79"):
        endf.overlay(write(tmp_path / "x", fission), tmp_path / "b", base)
    # no warning for a reaction without threshold in both
    reactions = base / "Inelastic/CrossSection/79_197_Gold"
    put(reactions, ALWAYS, [5, 1])
    early[4] = (ALWAYS, [6, 2])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        endf.overlay(write(tmp_path / "x", early), tmp_path / "c", base)
        # a reaction that the new evaluation does not have becomes zero
        del early[4]
        out = endf.overlay(write(tmp_path / "x", early), tmp_path / "d", base)
    assert not endf.read_g4ndl(out / "Inelastic/CrossSection/79_197_Gold")[1].any()


def test_elastic_angles(tmp_path, base):
    angles = Section(4, 2).cont(79197, 195.274, 0, 3, 0, 0)
    angles.cont(0, 195.274, 0, 2, 0, 0).tab2(2)
    angles.list(0, 1e-5, 0, 0, 0, [0.0, 0.0])
    angles.list(0, 1e6, 0, 0, 0, [0.4, 0.1])
    angles.tab2(1).tab1(0, 2e6, 0, 0, [-1, 1], [0.1, 0.9])
    path = write(tmp_path / "x", GOLD, angles=angles)
    out = endf.overlay(path, tmp_path / "new", base, elastic_angles=True)
    text = zlib.decompress((out / "Elastic/FS/79_197_Gold.z").read_bytes()).split()
    # tables, mass ratio, centre of mass; 3 energies in 2 regions, all linear
    assert [float(w) for w in text[:9]] == [2, 195.274, 2, 3, 2, 2, 2, 3, 2]
    position, found = 9, []
    for _ in range(3):
        head = [float(word) for word in text[position : position + 7]]
        _, energy, _, count, regions, end, law = head
        assert (regions, end, law) == (1, count, 2)
        position += 7
        values = np.array(text[position : position + 2 * int(count)], dtype=float)
        position += 2 * int(count)
        found.append((energy, values[::2], values[1::2]))
    assert position == len(text)
    assert [f[0] for f in found] == [1e-5, 1e6, 2e6]
    assert all(cosine[0] == -1 and cosine[-1] == 1 for _, cosine, _ in found)
    mu = np.linspace(-1, 1, 201)
    np.testing.assert_allclose(np.interp(mu, *found[0][1:]), 0.5)
    expected = 0.5 + 1.5 * 0.4 * mu + 2.5 * 0.1 * (1.5 * mu**2 - 0.5)
    np.testing.assert_allclose(np.interp(mu, *found[1][1:]), expected, atol=2e-3)
    np.testing.assert_allclose(np.interp(mu, *found[2][1:]), 0.5 + 0.4 * mu)

    isotropic = Section(4, 2).cont(79197, 195.274, 0, 0, 0, 0)
    isotropic.cont(0, 195.274, 1, 2, 0, 0)
    path = write(tmp_path / "x", GOLD, angles=isotropic)
    text = endf.read_endf(path).elastic_angles().split()
    assert [float(w) for w in text[:7]] == [2, 195.274, 2, 2, 1, 2, 2]
    assert [float(w) for w in text[-4:]] == [-1, 0.5, 1, 0.5]

    with pytest.raises(ValueError, match="MF=4"):
        endf.overlay(
            write(tmp_path / "x", GOLD), tmp_path / "b", base, elastic_angles=True
        )


GEOMETRY = """<?xml version="1.0"?>
<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
<define/><materials>
<isotope name="Au197" Z="79" N="197"><atom unit="g/mole" value="196.96657"/></isotope>
<element name="GoldElement"><fraction ref="Au197" n="1"/></element>
<material name="Gold"><D unit="g/cm3" value="19.3"/><fraction ref="GoldElement" n="1"/>
</material></materials>
<solids><box name="w" x="10" y="10" z="10" lunit="cm"/>
<box name="s" x="9" y="9" z="0.1" lunit="cm"/></solids>
<structure><volume name="S"><materialref ref="Gold"/><solidref ref="s"/></volume>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="w"/>
<physvol name="sample"><volumeref ref="S"/></physvol></volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""


def test_geant4_uses_the_library(tmp_path, monkeypatch):
    """Thermal neutrons through 1 mm of an invented gold that captures twice as much."""
    capture = 197.4
    tables = {
        2: (ALWAYS, [7, 7]),
        102: (ALWAYS, capture * np.sqrt(0.0253 / ALWAYS), 5),
        4: ([1e6, 2e7], [0, 3]),
    }
    path = write(tmp_path / "gold", tables)
    out = endf.overlay(path, tmp_path / "library")
    monkeypatch.setenv("G4NEUTRONHPDATA", str(out))
    n = 4000
    neutrons = ak.Array(
        [
            {
                "particle": "neutron",
                "energy": 0.0253e-3,
                "position": {"x": 0, "y": 0, "z": -1},
                "direction": {"x": 0, "y": 0, "z": 1},
            }
        ]
        * n
    )
    with Application(gdml=GEOMETRY, physics="FTFP_BERT_HP", seed=5) as app:
        events = app.run(neutrons)
    tracks = events.track[events.track.particle == "neutron"]
    process = ak.flatten(tracks.step.process, axis=-1)
    absorbed = ak.any(process == "nCapture", axis=-1)
    scattered = ak.any(process == "hadElastic", axis=-1)
    atoms = 19.3 / 196.96657 * 6.02214076e23 * 0.1 * 1e-24  # per barn
    free = 1 - np.mean(ak.to_numpy(absorbed | scattered))
    # 1/v capture is not changed by the motion of the atoms; the elastic cross section
    # rises by less than 1 % at 293 K, from the average relative speed
    expected = np.exp(-atoms * (capture + 7))
    assert free == pytest.approx(expected, abs=4 * np.sqrt(expected / n))
    assert os.environ["G4NEUTRONHPDATA"] == str(out)
