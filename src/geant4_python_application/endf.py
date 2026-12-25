"""Use neutron data from ENDF-6 files (ENDF/B, JEFF, JENDL, TENDL ...) in Geant4.

Geant4's high-precision neutron models (``*_HP`` physics lists) read a library in
their own format, G4NDL. :func:`overlay` makes a copy of the installed library in
which the cross sections of some isotopes come from ENDF-6 files::

    path = endf.overlay(["n-079_Au_197.endf"], "my_data")
    os.environ["G4NEUTRONHPDATA"] = str(path)  # before the Application is made

What is converted: the elastic, capture, fission and inelastic cross sections
(files 2 and 3 of the evaluation) and, on request, the elastic angular distributions
(file 4). They are written at 0 K, because Geant4 applies the Doppler broadening
itself. Everything else, in particular the energies and angles of the secondary
particles and the way the inelastic cross section is shared between (n,2n), (n,p) ...,
stays as in the installed library.

What to keep in mind:

* Geant4 uses these data below 20 MeV, and thins the cross sections of every element
  to 2 % when it loads them, whatever ``tolerance`` was used here.
* Thermal scattering tables (``*_HPT`` lists) replace the elastic cross section of the
  atoms they are for below 4 eV.
* Resonances in the R-matrix limited format (LRF=7) and in the Adler-Adler format
  (LRF=4) are not reconstructed. Process such a file with NJOY (module RECONR, 0 K) and
  use the resulting PENDF file instead.
"""

from __future__ import annotations

import os
import re
import shutil
import warnings
import zlib
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path

import numpy as np

CHANNELS = ("Elastic", "Capture", "Fission", "Inelastic")
_INELASTIC_SUM = 1000  # not an MT number
_CHANNEL_NUMBERS = dict(zip(CHANNELS, (2, 102, 18, _INELASTIC_SUM)))
# The reactions to which file 2 adds resonances, in the order of the rows of _Range
_RESONANT = (2, 18, 102)

# sqrt(2 m_n) / (hbar c), with m_n c^2 = 939.56542052 MeV and
# hbar c = 197.3269804 MeV fm (CODATA 2018). It gives the wave number k in 1/(10 fm)
# from an energy in eV, so that pi / k^2 is in barn.
_WAVE_NUMBER = np.sqrt(2 * 939.56542052e6) / 197.3269804e6 * 10
_NEUTRON_MASS = 1.00866491595  # u
# A cross section that jumps gets two points this far apart (relative).
_STEP = 1e-7
# Cross sections (barn) below this need not be interpolated accurately.
_NEGLIGIBLE = 1e-9

# The spelling of the file names, from G4ParticleHPNames.cc
_ELEMENTS = [
    "Hydrogen",
    "Helium",
    "Lithium",
    "Berylium",
    "Boron",
    "Carbon",
    "Nitrogen",
    "Oxygen",
    "Fluorine",
    "Neon",
    "Sodium",
    "Magnesium",
    "Aluminum",
    "Silicon",
    "Phosphorous",
    "Sulfur",
    "Chlorine",
    "Argon",
    "Potassium",
    "Calcium",
    "Scandium",
    "Titanium",
    "Vanadium",
    "Chromium",
    "Manganese",
    "Iron",
    "Cobalt",
    "Nickel",
    "Copper",
    "Zinc",
    "Gallium",
    "Germanium",
    "Arsenic",
    "Selenium",
    "Bromine",
    "Krypton",
    "Rubidium",
    "Strontium",
    "Yttrium",
    "Zirconium",
    "Niobium",
    "Molybdenum",
    "Technetium",
    "Ruthenium",
    "Rhodium",
    "Palladium",
    "Silver",
    "Cadmium",
    "Indium",
    "Tin",
    "Antimony",
    "Tellurium",
    "Iodine",
    "Xenon",
    "Cesium",
    "Barium",
    "Lanthanum",
    "Cerium",
    "Praseodymium",
    "Neodymium",
    "Promethium",
    "Samarium",
    "Europium",
    "Gadolinium",
    "Terbium",
    "Dysprosium",
    "Holmium",
    "Erbium",
    "Thulium",
    "Ytterbium",
    "Lutetium",
    "Hafnium",
    "Tantalum",
    "Tungsten",
    "Rhenium",
    "Osmium",
    "Iridium",
    "Platinium",
    "Gold",
    "Mercury",
    "Thallium",
    "Lead",
    "Bismuth",
    "Polonium",
    "Astatine",
    "Radon",
    "Francium",
    "Radium",
    "Actinium",
    "Thorium",
    "Protactinium",
    "Uranium",
    "Neptunium",
    "Plutonium",
    "Americium",
    "Curium",
    "Berkelium",
    "Californium",
    "Einsteinium",
    "Fermium",
]

# Reactions that may be given only by their parts: the MT number of the sum and those
# of the parts (levels and continuum).
_PARTS = {
    4: range(50, 92),
    16: range(875, 892),
    18: (19, 20, 21, 38),
    102: range(900, 1000),
    103: range(600, 650),
    104: range(650, 700),
    105: range(700, 750),
    106: range(750, 800),
    107: range(800, 850),
}
# Everything that is neither elastic, capture, fission nor a sum of other reactions.
_INELASTIC = (
    *(4, 5, 11, 16, 17, *range(22, 26), *range(28, 31), *range(32, 38), 41, 42, 44, 45),
    *(*range(103, 110), *range(111, 118), *range(152, 201)),
)


def read_endf(path: str | Path, material: int | None = None) -> Evaluation:
    """Read the evaluation of one isotope from an ENDF-6 file (or PENDF at 0 K).

    ``material`` is the MAT number, needed only when the file holds several. Raises
    ValueError for files that are not incident-neutron data in the ENDF-6 format.
    """
    sections: dict[int, dict[tuple[int, int], list[str]]] = {}
    with Path(path).open(encoding="latin-1") as file:
        for line in file:
            try:
                mat, mf, mt = int(line[66:70]), int(line[70:72]), int(line[72:75])
            except ValueError:
                continue
            if mat > 0 and mt > 0 and mf in (1, 2, 3, 4):
                sections.setdefault(mat, {}).setdefault((mf, mt), []).append(line)
    sections = {mat: found for mat, found in sections.items() if (1, 451) in found}
    if not sections:
        message = f"{path} is not an ENDF-6 file: it has no section MF=1, MT=451"
        raise ValueError(message)
    if material is None:
        if len(sections) > 1:
            message = f"{path} holds the materials {sorted(sections)}: choose one"
            raise ValueError(message)
        material = next(iter(sections))
    elif material not in sections:
        message = f"{path} has no material {material}, only {sorted(sections)}"
        raise ValueError(message)
    try:
        return Evaluation(sections[material], str(path), material)
    except (IndexError, OverflowError) as error:
        message = f"{path} is damaged: a section of material {material} ends too early"
        raise ValueError(message) from error


class Evaluation:
    """The neutron cross sections of one isotope; made by :func:`read_endf`.

    ``z``, ``a`` (0 for a natural element) and ``isomer`` (0 for the ground state) say
    which isotope it is, ``mass_ratio`` is its mass divided by the neutron's,
    ``reactions`` lists the MT numbers that have a cross section, and ``g4ndl_name``
    is the name of its files in G4NDL, such as "95_242m1_Americium".
    """

    def __init__(
        self,
        sections: dict[tuple[int, int], list[str]],
        source: str,
        material: int,
    ):
        self.source = source
        self.material = material
        records = _Records(sections[1, 451])
        za, self.mass_ratio, lrp = records.cont()[:3]
        self.z, self.a = divmod(round(za), 1000)
        isomer, _, version = records.cont()[3:]
        self.isomer = int(isomer)
        if version != 6:
            message = f"{source} is not in the ENDF-6 format (NFOR={version:g})"
            raise ValueError(message)
        library = int(records.cont()[4])
        if library // 10 != 1:
            message = f"{source} is not incident-neutron data (NSUB={library})"
            raise ValueError(message)
        temperature = records.cont()[0]
        if temperature > 0:
            message = (
                f"{source} is Doppler broadened to {temperature:g} K. Geant4 does the "
                "broadening itself: give the original evaluation, or a file for 0 K"
            )
            raise ValueError(message)
        if not 1 <= self.z <= len(_ELEMENTS):
            message = f"{source}: Geant4 has no data files for Z={self.z}"
            raise ValueError(message)
        self._tables = {
            mt: _file3(lines) for (mf, mt), lines in sections.items() if mf == 3
        }
        if 2 not in self._tables:
            message = f"{source} has no elastic cross section (MF=3, MT=2)"
            raise ValueError(message)
        # LRP=1: file 2 has resonances that are not contained in file 3
        self._resonances: list[_Range] = []
        if lrp == 1:
            if (2, 151) not in sections:
                message = f"{source} announces resonances (LRP=1) but has no file 2"
                raise ValueError(message)
            self._resonances = _file2(sections[2, 151], source)
        self._angles = sections.get((4, 2))
        self._resonant: dict[float, list[tuple[np.ndarray, np.ndarray]]] = {}

    def __repr__(self) -> str:
        return f"<Evaluation {self.g4ndl_name} from {self.source}>"

    @property
    def g4ndl_name(self) -> str:
        mass = str(self.a) if self.a else "nat"
        isomer = f"m{self.isomer}" if self.isomer else ""
        return f"{self.z}_{mass}{isomer}_{_ELEMENTS[self.z - 1]}"

    @property
    def reactions(self) -> list[int]:
        return sorted(self._tables)

    def cross_section(
        self, reaction: str | int, tolerance: float = 1e-3
    ) -> tuple[np.ndarray, np.ndarray]:
        """Energies (eV) and cross sections (barn) at 0 K for linear interpolation.

        ``reaction`` is "Elastic", "Capture", "Fission" or "Inelastic", or the MT number
        of a reaction. "Inelastic" is the sum that Geant4 gives this name: every
        reaction except elastic scattering, capture and fission, so with (n,2n), (n,p),
        (n,alpha) and so on. Between the points the error is below ``tolerance``
        (relative). The energies are strictly increasing; where the cross section jumps
        there are two points very close to each other. The arrays are zero for a
        reaction that the evaluation does not have, and where resonance formulas or
        corrections to them make a cross section negative. If the file has both a sum,
        such as (n,p), and its parts, the sum counts; NJOY adds up the parts, which
        differs in the few evaluations where the two disagree.

        Energies are in eV, as in ENDF files. ``Application.set_cross_sections`` takes
        keV: pass ``energies / 1000``. These values are at 0 K.
        """
        if not 0 < tolerance < 1:
            message = f"tolerance must be between 0 and 1, not {tolerance}"
            raise ValueError(message)
        number = _CHANNEL_NUMBERS.get(reaction, reaction)
        if isinstance(number, str) or number < 1:
            message = f"unknown reaction {reaction!r}: use an MT number or {CHANNELS}"
            raise ValueError(message)
        if number in _RESONANT and self._resonances:
            if tolerance not in self._resonant:
                self._resonant = {tolerance: self._reconstruct(_RESONANT, tolerance)}
            energy, values = self._resonant[tolerance][_RESONANT.index(number)]
            return energy.copy(), values.copy()
        return self._reconstruct([number], tolerance)[0]

    def _reconstruct(
        self, numbers: Sequence[int], tolerance: float
    ) -> list[tuple[np.ndarray, np.ndarray]]:
        tables = [self._find(number) for number in numbers]
        ranges = self._resonances if numbers is _RESONANT else []
        elastic = self._tables[2]
        first, last = elastic.x[0], elastic.x[-1]

        def function(energy: np.ndarray) -> np.ndarray:
            total = np.zeros((len(numbers), len(energy)))
            for row, found in zip(total, tables):
                for table in found:
                    value = table(energy)
                    if table.x[-1] < last:
                        # another table goes on from here
                        value[energy >= table.x[-1]] = 0
                    row += value
            for r in ranges:
                inside = (energy >= r.first) & (energy < r.last)
                if inside.any():
                    total[:, inside] += r.abundance * r(energy[inside])
            return np.maximum(total, 0)

        nodes = [np.array([first, last])]
        nodes += [table.nodes() for found in tables for table in found]
        nodes += [r.nodes() for r in ranges]
        if ranges:
            # a first grid fine enough to notice the curvature between resonances
            count = int(10 * np.log10(last / first)) + 2
            nodes.append(np.geomspace(first, last, count))
        points = np.unique(np.concatenate(nodes))
        points = points[(points >= first) & (points <= last)]
        return _linearise(function, points, tolerance)

    def elastic_angles(self) -> str:
        """The elastic angular distributions as the text of a G4NDL Elastic/FS file.

        Legendre expansions become tables, linear in the cosine, which are within 0.1 %
        of the largest value of the distribution; negative values are set to zero.
        """
        if self._angles is None:
            message = f"{self.source} has no elastic angular distributions (MF=4, MT=2)"
            raise ValueError(message)
        return _file4(self._angles, self.source)

    def _find(self, mt: int) -> list[_Table]:
        """The tables of file 3 whose sum is the reaction."""
        if mt == _INELASTIC_SUM:
            tables = [table for part in _INELASTIC for table in self._find(part)]
            if not tables and 3 in self._tables:
                message = (
                    f"{self.source} gives the non-elastic cross section (MT=3) without "
                    "its parts, so the inelastic part is unknown"
                )
                raise ValueError(message)
            return tables
        if mt in (1, 3, 27, 101):
            message = f"MT={mt} is a sum of other reactions; ask for its parts"
            raise ValueError(message)
        if mt in self._tables:
            return [self._tables[mt]]
        parts = _PARTS.get(mt, ())
        return [self._tables[part] for part in parts if part in self._tables]


# ------------------------------------------------------------------ G4NDL


def overlay(
    endf_files: str | Path | Evaluation | Iterable[str | Path | Evaluation],
    output_dir: str | Path,
    base: str | Path | None = None,
    *,
    tolerance: float = 1e-3,
    elastic_angles: bool = False,
    copy: bool = False,
) -> Path:
    """Make a G4NDL library with the cross sections of some isotopes replaced.

    ``endf_files`` are ENDF-6 files (or results of :func:`read_endf`), one per isotope.
    ``output_dir`` is created and must not exist, or be empty. The rest of the library
    comes from ``base``: by default the one in the environment variable
    G4NEUTRONHPDATA, or else the one that this package installed. It is linked, so the
    result takes little space but needs ``base`` to stay where it is; ``copy=True``
    makes a complete copy (about 1 GB for G4NDL 4.7).

    Returns the absolute path of ``output_dir``. Set the environment variable
    G4NEUTRONHPDATA to it before the ``Application`` is made.

    ``tolerance`` is that of :meth:`Evaluation.cross_section`. ``elastic_angles`` also
    replaces the angular distributions of elastic scattering. All other final states
    are those of ``base``. A ValueError is raised if it has none for a reaction: Geant4
    could make the reaction happen but not say what comes out. A warning is given where
    the new inelastic cross section begins at a lower energy than the reactions in
    ``base``, since Geant4 then leaves the neutron unchanged.
    """
    if isinstance(endf_files, (str, Path, Evaluation)):
        endf_files = [endf_files]
    evaluations = [e if isinstance(e, Evaluation) else read_endf(e) for e in endf_files]
    if not evaluations:
        message = "overlay needs at least one ENDF-6 file"
        raise ValueError(message)
    names = [e.g4ndl_name for e in evaluations]
    if len(set(names)) < len(names):
        message = f"there are two files for the same isotope: {', '.join(names)}"
        raise ValueError(message)
    base = _base_library(base)
    output = Path(output_dir).absolute()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        message = f"{output} exists already: give a new directory"
        raise FileExistsError(message)
    if base in (output.resolve(), *output.resolve().parents):
        message = f"{output} is inside the library {base}: give another directory"
        raise ValueError(message)

    files = {}
    for evaluation in evaluations:
        files.update(_g4ndl_files(evaluation, base, tolerance, elastic_angles))
    _mirror(base, output, set(files), copy)
    for name, text in files.items():
        (output / f"{name}.z").write_bytes(zlib.compress(text.encode()))
    return output


def read_g4ndl(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Energies (eV) and cross sections (barn) of a G4NDL ``CrossSection`` file.

    ``path`` may leave out the ending ".z" of compressed files, as Geant4 does.
    """
    path = Path(path)
    if path.suffix != ".z" and path.with_name(path.name + ".z").exists():
        path = path.with_name(path.name + ".z")
    data = path.read_bytes()
    words = (zlib.decompress(data) if path.suffix == ".z" else data).split()
    if words[:1] == [b"G4NDL"]:
        words = words[2:]
    count = int(words[2])
    values = np.array(words[3 : 3 + 2 * count], dtype=float)
    if len(values) != 2 * count:
        message = f"{path} is damaged: it should have {count} points"
        raise ValueError(message)
    return values[::2], values[1::2]


def _base_library(base: str | Path | None) -> Path:
    if base is None:
        base = os.environ.get("G4NEUTRONHPDATA")
    if base is None:
        from geant4_python_application.files import datasets

        dataset = next(d for d in datasets.datasets if d.env == "G4NEUTRONHPDATA")
        base = Path(
            datasets.application_data_directory(), dataset.name + dataset.version
        )
        if not base.is_dir():
            base = datasets.installation_datasets().get(dataset.env)
        if base is None:
            message = (
                f"{dataset.name} {dataset.version} is not installed: call "
                "geant4_python_application.install_datasets(), or give base"
            )
            raise FileNotFoundError(message)
    base = Path(base).resolve()
    missing = [c for c in CHANNELS if not (base / c / "CrossSection").is_dir()]
    if missing:
        message = f"{base} is not a G4NDL library: it has no {missing[0]}/CrossSection"
        raise FileNotFoundError(message)
    return base


def _g4ndl_files(
    evaluation: Evaluation, base: Path, tolerance: float, elastic_angles: bool
) -> dict[str, str]:
    """The files that replace those of ``base``, as {path without .z: text}."""
    name = evaluation.g4ndl_name
    # Geant4 falls back to the final states of the natural element
    natural = f"{evaluation.z}_nat_{_ELEMENTS[evaluation.z - 1]}"
    folders = {
        "Elastic": ["Elastic/FS"],
        "Capture": ["Capture/FSMF6", "Capture/FS"],
        "Fission": ["Fission/FS"],
        "Inelastic": [f"Inelastic/F{i:02d}" for i in range(1, 37)],
    }
    files = {}
    for channel, places in folders.items():
        energy, values = evaluation.cross_section(channel, tolerance)
        key = f"{channel}/CrossSection/{name}"
        if channel == "Fission" and evaluation.z < 88:
            if values.any():
                warnings.warn(
                    f"{evaluation.source}: Geant4's high-precision models have no "
                    f"fission for Z={evaluation.z} (below 88); it is left out",
                    stacklevel=3,
                )
            continue
        if not values.any() and not _exists(base / key):
            continue
        if channel == "Elastic" and elastic_angles:
            files[f"Elastic/FS/{name}"] = evaluation.elastic_angles()
        elif values.any() and not any(
            _exists(base / place / isotope)
            for place in places
            for isotope in (name, natural)
        ):
            message = (
                f"{evaluation.source}: {base} has no final states for the "
                f"{channel.lower()} reactions of {name}, so Geant4 could not say which "
                "particles come out of them. Only isotopes that the library has can be "
                "replaced"
            )
            raise ValueError(message)
        if channel == "Inelastic" and values.any():
            reference = base / key
            if not _exists(reference):
                reference = base / f"{channel}/CrossSection/{natural}"
            _check_threshold(evaluation, energy, values, reference)
        files[key] = _g4ndl_text(evaluation.material, energy, values)
    return files


def _check_threshold(
    evaluation: Evaluation, energy: np.ndarray, values: np.ndarray, reference: Path
) -> None:
    if not _exists(reference):
        return
    old_energy, old_values = read_g4ndl(reference)
    if not old_values.any():
        return
    start = old_energy[max(np.argmax(old_values > 0) - 1, 0)]
    # thresholds may differ in the last digits
    limit = 0.99 * start
    highest = max(
        values[energy < limit].max(initial=0),
        np.interp(limit, energy, values, left=0),
    )
    if highest > 1e-6:
        warnings.warn(
            f"{evaluation.source}: the inelastic cross section reaches {highest:.3g} "
            f"barn below {start:.6g} eV, where the library has no inelastic reactions. "
            "Geant4 will leave neutrons that react there unchanged",
            stacklevel=4,
        )


def _exists(path: Path) -> bool:
    return path.exists() or path.with_name(path.name + ".z").exists()


def _g4ndl_text(material: int, energy: np.ndarray, values: np.ndarray) -> str:
    # "G4NDL <source>" is optional. The next two numbers are not used by Geant4.
    lines = [f"G4NDL ENDF-6_MAT{material}", "0", "0", str(len(energy))]
    lines += [f"{e:.10e} {v:.7e}" for e, v in zip(energy, values)]
    return "\n".join(lines) + "\n"


def _mirror(source: Path, target: Path, replaced: set[str], copy: bool) -> None:
    """Link or copy a directory, without the files in ``replaced``."""
    target.mkdir(parents=True, exist_ok=True)
    for entry in source.iterdir():
        name = entry.name[:-2] if entry.suffix == ".z" else entry.name
        below = {r[len(name) + 1 :] for r in replaced if r.startswith(name + "/")}
        if name in replaced:
            continue
        if entry.is_dir() and below:
            _mirror(entry, target / entry.name, below, copy)
        elif not copy:
            (target / entry.name).symlink_to(entry.resolve(), entry.is_dir())
        elif entry.is_dir():
            shutil.copytree(entry, target / entry.name)
        else:
            shutil.copy2(entry, target / entry.name)


# ------------------------------------------------------------------ ENDF-6 records


class _Records:
    """Reads the records of one section in order."""

    def __init__(self, lines: list[str]):
        self.lines = lines
        self.position = 0

    def cont(self) -> list[float]:
        line = self.lines[self.position]
        self.position += 1
        return [_number(line[i : i + 11]) for i in range(0, 66, 11)]

    def values(self, count: int) -> np.ndarray:
        end = self.position + (count + 5) // 6
        if end > len(self.lines):
            raise IndexError
        lines = self.lines[self.position : end]
        self.position = end
        out = [_number(line[i : i + 11]) for line in lines for i in range(0, 66, 11)]
        return np.array(out[:count], dtype=float)

    def values_with_head(self) -> tuple[list[float], np.ndarray]:
        head = self.cont()
        return head, self.values(int(head[4]))

    def tab2(self) -> tuple[list[float], np.ndarray, np.ndarray]:
        """Head, and the ends (point numbers) and laws of the interpolation regions."""
        head = self.cont()
        regions = self.values(2 * int(head[4])).astype(int)
        return head, regions[::2], regions[1::2]

    def tab1(self) -> tuple[list[float], _Table]:
        head, ends, laws = self.tab2()
        points = self.values(2 * int(head[5]))
        return head, _Table(points[::2], points[1::2], ends, laws)


def _number(field: str) -> float:
    field = field.strip()
    if not field:
        return 0.0
    try:
        return float(field)
    except ValueError:
        # FORTRAN style: 1.234567-5, 1.234567D-05, 1.234567 -5
        text = field.replace(" ", "").upper().replace("D", "E")
        text = re.sub(r"(?<=[0-9.])([+-])", r"E\1", text)
    try:
        return float(text)
    except ValueError:
        message = f"{field!r} in the ENDF-6 file is not a number"
        raise ValueError(message) from None


class _Table:
    """A tabulated function with ENDF interpolation laws; zero outside the table.

    At an energy that is given twice it has the second value.
    """

    def __init__(
        self, x: np.ndarray, y: np.ndarray, ends: np.ndarray, laws: np.ndarray
    ):
        if len(x) < 1 or np.any(np.diff(x) < 0):
            message = "a table of the ENDF-6 file is not in order of energy"
            raise ValueError(message)
        if len(ends) < 1 or ends[-1] < len(x) or not set(laws) <= {1, 2, 3, 4, 5}:
            message = f"unknown interpolation law in an ENDF-6 table: {list(laws)}"
            raise ValueError(message)
        self.x, self.y = x, y
        self.law = laws[np.searchsorted(ends, np.arange(len(x) - 1) + 2)]

    def __call__(self, x: np.ndarray) -> np.ndarray:
        if len(self.x) == 1:
            return np.where(x == self.x[0], self.y[0], 0.0)
        i = np.clip(np.searchsorted(self.x, x, side="right") - 1, 0, len(self.x) - 2)
        y = _interpolate(
            x, self.x[i], self.x[i + 1], self.y[i], self.y[i + 1], self.law[i]
        )
        y = np.where(x == self.x[-1], self.y[-1], y)
        return np.where((x < self.x[0]) | (x > self.x[-1]), 0.0, y)

    def nodes(self) -> np.ndarray:
        """The energies of the table, with one just below every step."""
        jump = np.append(np.diff(self.x) == 0, False)
        jump[1:] |= self.law == 1
        jump[0] = self.y[0] != 0
        jump[-1] = self.y[-1] != 0
        steps = self.x[jump]
        return np.concatenate([self.x, steps - _STEP * np.abs(steps)])


def _interpolate(x, x1, x2, y1, y2, law):
    """ENDF interpolation; law is 1 (constant), 2 (linear), 3 (y linear in ln x),
    4 (ln y linear in x) or 5 (ln y linear in ln x)."""
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        linear = np.where(x2 > x1, (x - x1) / (x2 - x1), 0.0)
        logarithmic = np.log(x / x1) / np.log(x2 / x1)
        logarithmic = np.where((x1 > 0) & (x2 > x1), logarithmic, linear)
        t = np.where((law == 3) | (law == 5), logarithmic, linear)
        # a logarithm of zero has no meaning: such intervals (thresholds) are linear
        power = (law >= 4) & (y1 > 0) & (y2 > 0)
        y = np.where(power, y1 * np.exp(t * np.log(y2 / y1)), y1 + t * (y2 - y1))
    return np.where(law == 1, y1, y)


def _linearise(
    function: Callable[[np.ndarray], np.ndarray],
    nodes: np.ndarray,
    tolerance: float,
    absolute: float = _NEGLIGIBLE,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Halve the intervals between the nodes until linear interpolation is accurate.

    ``function`` gives several rows, one per curve. The result has the points of each
    curve; one that is smoother than the others gets fewer points.
    """
    x1, x2 = nodes[:-1], nodes[1:]
    values = function(nodes)
    y1, y2 = values[:, :-1], values[:, 1:]
    all_x, all_y = [nodes], [values]
    needed = [np.ones(values.shape, dtype=bool)]
    while len(x1):
        middle = 0.5 * (x1 + x2)
        value = function(middle)
        error = np.abs(value - 0.5 * (y1 + y2))
        coarse = error > tolerance * value + absolute
        coarse &= x2 - x1 > 1.01 * _STEP * np.abs(x2)
        split = coarse.any(axis=0)
        x1, x2, y1, y2 = x1[split], x2[split], y1[:, split], y2[:, split]
        middle, value = middle[split], value[:, split]
        all_x.append(middle)
        all_y.append(value)
        needed.append(coarse[:, split])
        x1, x2 = np.concatenate([x1, middle]), np.concatenate([middle, x2])
        y1 = np.concatenate([y1, value], axis=1)
        y2 = np.concatenate([value, y2], axis=1)
    x = np.concatenate(all_x)
    order = np.argsort(x)
    x = x[order]
    y = np.concatenate(all_y, axis=1)[:, order]
    keep = np.concatenate(needed, axis=1)[:, order]
    return [(x[k], row[k]) for row, k in zip(y, keep)]


def _file3(lines: list[str]) -> _Table:
    records = _Records(lines)
    records.cont()
    return records.tab1()[1]


# ------------------------------------------------------------------ resonances
#
# The formulas are those of appendix D of the ENDF-6 manual (ENDF-102).


def _file2(lines: list[str], source: str) -> list[_Range]:
    records = _Records(lines)
    ranges = []
    for _ in range(int(records.cont()[4])):
        _, abundance, _, fission, number, _ = records.cont()
        for _ in range(int(number)):
            first, last, kind, formalism, radius, choice = records.cont()
            table = records.tab1()[1] if radius else None
            if kind == 0:
                records.cont()
                continue
            if kind == 2 and formalism in (1, 2):
                made = _Unresolved(records, formalism, bool(fission))
                if made.complete:
                    continue
            elif kind == 1 and formalism in (1, 2):
                made = _BreitWigner(records, multilevel=formalism == 2)
            elif kind == 1 and formalism == 3:
                made = _ReichMoore(records)
            else:
                names = {4: "Adler-Adler", 7: "R-matrix limited"}
                message = (
                    f"{source} has resonances in a format that is not supported "
                    f"(LRU={kind:g}, LRF={formalism:g}"
                    f"{', ' + names[formalism] if formalism in names else ''}). Make a "
                    "0 K PENDF file from it with the module RECONR of NJOY and use that"
                )
                raise ValueError(message)
            made.set_range(first, last, abundance, table, int(choice))
            ranges.append(made)
    return ranges


class _Range:
    """One energy range of file 2.

    Calling it with energies (eV) gives an array (3, n) with the elastic, fission and
    capture cross sections (barn).
    """

    spin: float  # of the target
    radius: float  # AP, the scattering radius (10 fm)
    mass_ratio: float

    def set_range(self, first, last, abundance, radius_table, choice) -> None:
        self.first, self.last, self.abundance = first, last, abundance
        self.radius_table, self.radius_choice = radius_table, choice
        self.prepare()

    def prepare(self) -> None:
        pass

    def nodes(self) -> np.ndarray:
        edges = np.array([self.first, self.last])
        return np.concatenate([edges * (1 - _STEP), edges])

    def wave_number(self, energy):
        factor = _WAVE_NUMBER * self.mass_ratio / (self.mass_ratio + 1)
        return factor * np.sqrt(np.abs(energy))

    def radii(self, energy, own: float = 0.0):
        """Radii (10 fm) for the penetrability and for the phase shift.

        ``own`` is the radius given for one angular momentum (APL), if any.
        """
        channel = 0.123 * (_NEUTRON_MASS * self.mass_ratio) ** (1 / 3) + 0.08
        fixed = own or self.radius
        if self.radius_table is None:
            return (fixed if self.radius_choice == 1 else channel), fixed
        x = np.clip(np.abs(energy), self.radius_table.x[0], self.radius_table.x[-1])
        varying = self.radius_table(x)
        return {1: varying, 2: fixed}.get(self.radius_choice, channel), varying


def _penetrability(l: int, rho):  # noqa: E741
    """Penetrability and shift factor for a neutron of angular momentum l."""
    p, s = rho, np.zeros_like(rho)
    for i in range(1, l + 1):
        denominator = (i - s) ** 2 + p**2
        p, s = rho**2 * p / denominator, rho**2 * (i - s) / denominator - i
    return p, s


def _phase_shift(l: int, rho):  # noqa: E741
    """Hard-sphere phase shift."""
    p, s, phase = rho, np.zeros_like(rho), rho
    for i in range(1, l + 1):
        phase = phase - np.arctan(p / (i - s))
        denominator = (i - s) ** 2 + p**2
        p, s = rho**2 * p / denominator, rho**2 * (i - s) / denominator - i
    return phase


def _in_blocks(energy: np.ndarray, resonances: int, function) -> np.ndarray:
    """Evaluate in blocks of energies: energies x resonances must fit in memory, and
    it is fastest when they fit in the cache of the processor."""
    size = max(1, 200_000 // max(resonances, 1))
    blocks = [function(energy[i : i + size]) for i in range(0, len(energy), size)]
    return np.concatenate(blocks, axis=1)


def _around(energies, widths) -> np.ndarray:
    """Energies on and around resonances."""
    steps = np.array([0, 0.25, 0.5, 1, 2, 4, 8, 16, 32])
    steps = np.concatenate([-steps[:0:-1], steps])
    return (np.asarray(energies)[:, None] + np.outer(widths, steps)).ravel()


class _Resolved(_Range):
    def __init__(self, records: _Records):
        self.spin, self.radius, _, _, number, _ = records.cont()
        if number < 1:
            message = "a resolved resonance range has no resonance parameters"
            raise ValueError(message)
        # for every angular momentum: a head, and a row of six numbers per resonance
        self.levels = []
        for _ in range(int(number)):
            head, values = records.values_with_head()
            self.levels.append((head, values.reshape(-1, 6)))
        self.mass_ratio = self.levels[0][0][0]

    def nodes(self) -> np.ndarray:
        found = [_around(r[:, 0], self.widths(r)) for _, r in self.levels]
        points = np.concatenate(found)
        points = points[(points > self.first) & (points < self.last)]
        return np.concatenate([super().nodes(), points])

    def weight(self, spin):
        return (2 * spin + 1) / (4 * self.spin + 2)

    def spins(self, l: int) -> dict[float, int]:  # noqa: E741
        """The spins J that l can make, and in how many ways (channel spins)."""
        out: dict[float, int] = {}
        for channel in {abs(self.spin - 0.5), self.spin + 0.5}:
            for j in np.arange(abs(l - channel), l + channel + 0.5):
                out[float(j)] = out.get(float(j), 0) + 1
        return out


class _BreitWigner(_Resolved):
    """Single-level (LRF=1) or multi-level (LRF=2) Breit-Wigner resonances."""

    def __init__(self, records: _Records, multilevel: bool):
        super().__init__(records)
        self.multilevel = multilevel

    @staticmethod
    def widths(r: np.ndarray) -> np.ndarray:
        return np.abs(r[:, 2])

    def prepare(self) -> None:
        self.groups = []
        for head, values in self.levels:
            l = int(head[2])  # noqa: E741
            energy, spin, total, neutron, gamma, fission = values.T
            spin = np.abs(spin)
            other = np.zeros(len(energy))
            threshold = 0.0
            if head[3]:
                # The rest of the width belongs to inelastic scattering, which opens
                # at -QX (in the centre of mass system)
                threshold = -head[1] * (self.mass_ratio + 1) / self.mass_ratio
                other = total - neutron - gamma - fission
                other[(other < 1e-5 * total) | (energy < threshold)] = 0
            rho = self.wave_number(energy) * self.radii(energy)[0]
            p, s = _penetrability(l, rho)
            exit_p = self.exit_penetrability(l, energy, threshold)
            other = np.divide(other, exit_p, out=np.zeros_like(other), where=exit_p > 0)
            self.groups.append(
                (l, energy, spin, neutron / p, gamma, fission, other, s, threshold)
            )

    def exit_penetrability(self, l: int, energy, threshold):  # noqa: E741
        # as in NJOY: the inelastic neutron leaves a 2+ level of an even-even nucleus
        out = {0: 2, 2: 0}.get(l, l)
        excess = np.maximum(energy - threshold, 0)
        return _penetrability(out, self.wave_number(excess) * self.radii(energy)[0])[0]

    def __call__(self, energy: np.ndarray) -> np.ndarray:
        most = max(len(g[1]) for g in self.groups)
        return _in_blocks(energy, most, self.block)

    def block(self, e: np.ndarray) -> np.ndarray:
        elastic, fission, capture = np.zeros((3, len(e)))
        k = self.wave_number(e)
        radius, scattering = self.radii(e)
        for group in self.groups:
            l, energy, spin, reduced = group[:4]  # noqa: E741
            gamma, fissions, other, shifts, threshold = group[4:]
            p, s = _penetrability(l, k * radius)
            phase = _phase_shift(l, k * scattering)
            sin2, sine = 2 * np.sin(phase) ** 2, np.sin(2 * phase)
            neutron = reduced * p[:, None]
            rest = gamma + fissions
            if other.any():
                rest = rest + other * self.exit_penetrability(l, e, threshold)[:, None]
            total = neutron + rest
            distance = e[:, None] - energy - 0.5 * reduced * (shifts - s[:, None])
            line = neutron / (distance**2 + 0.25 * total**2)
            weight = self.weight(spin)
            capture += line @ (weight * gamma)
            fission += line @ (weight * fissions)
            if self.multilevel:
                possible = self.spins(l)
                # evaluators who do not know a spin may give a value in between
                nearest = np.floor(spin - min(possible) + 0.5) + min(possible)
                one = 0.5 * line * total
                two = line * distance
                extra = 2.0 * l + 1
                for j in possible:
                    g = self.weight(j)
                    here = nearest == j
                    a = sin2 - one[:, here].sum(axis=1)
                    b = sine + two[:, here].sum(axis=1)
                    elastic += g * (a**2 + b**2)
                    extra -= g
                elastic += 2 * extra * sin2
            else:
                shape = neutron * (1 - sin2[:, None]) - rest * sin2[:, None]
                shape += 2 * distance * sine[:, None]
                elastic += (line * shape) @ weight + 2 * (2 * l + 1) * sin2
        return np.array([elastic, fission, capture]) * np.pi / k**2


class _ReichMoore(_Resolved):
    """Reich-Moore resonances (LRF=3)."""

    @staticmethod
    def widths(r: np.ndarray) -> np.ndarray:
        return np.abs(r[:, 2:]).sum(axis=1)

    def prepare(self) -> None:
        self.groups = []
        for head, values in self.levels:
            own, l = head[1], int(head[2])  # noqa: E741
            energy, spin, neutron, gamma, first, second = values.T
            impossible = set(np.abs(spin)) - set(self.spins(l))
            if impossible:
                message = (
                    f"a resonance with l={l} on a target of spin {self.spin:g} cannot "
                    f"have the spin {impossible.pop():g}"
                )
                raise ValueError(message)
            rho = self.wave_number(energy) * self.radii(energy, own)[0]
            p, _ = _penetrability(l, rho)
            # amplitudes: the sign of a fission width is that of its amplitude
            a = np.column_stack(
                [
                    np.sqrt(np.abs(neutron) / p),
                    np.sign(first) * np.sqrt(np.abs(first)),
                    np.sign(second) * np.sqrt(np.abs(second)),
                ]
            )
            self.groups.append((l, own, energy, spin, gamma, a))

    def __call__(self, energy: np.ndarray) -> np.ndarray:
        most = max(len(g[2]) for g in self.groups)
        return _in_blocks(energy, most, self.block)

    def block(self, e: np.ndarray) -> np.ndarray:
        elastic, fission, capture = np.zeros((3, len(e)))
        k = self.wave_number(e)
        for l, own, energy, spin, gamma, amplitude in self.groups:
            radius, scattering = self.radii(e, own)
            p = _penetrability(l, k * radius)[0]
            phase = _phase_shift(l, k * scattering)
            for j, ways in self.spins(l).items():
                g = self.weight(j)
                # Two channel spins can lead to J; a negative J then marks the
                # resonances of the lower one. Without resonances, a channel spin
                # only has potential scattering.
                groups = [spin == j, spin == -j] if j else [spin == 0]
                groups = [here for here in groups if here.any()]
                for here in groups:
                    el, fi, ca = self.collisions(
                        e, p, phase, energy[here], gamma[here], amplitude[here]
                    )
                    elastic += g * el
                    fission += g * fi
                    capture += g * ca
                elastic += g * max(ways - len(groups), 0) * 4 * np.sin(phase) ** 2
        return np.array([elastic, fission, capture]) * np.pi / k**2

    @staticmethod
    def collisions(e, p, phase, energy, gamma, amplitude):
        """|1 - U|^2 and the fission and capture parts of 1 - |U|^2 for one channel."""
        # 1 - K, with K = i/2 sum a a / (E_r - E - i gamma/2)
        distance = energy - e[:, None]
        inverse = 1 / (distance * distance + 0.25 * gamma**2)
        distance *= inverse
        if not amplitude[:, 1:].any():
            square = amplitude[:, 0] ** 2
            absorbed = p * (inverse @ (0.25 * gamma * square))
            m = 1 + absorbed - 0.5j * p * (distance @ square)
            inverted = 1 / m
            fission = np.zeros(len(e))
            capture = 4 * absorbed * np.abs(inverted) ** 2
        else:
            products = (amplitude[:, :, None] * amplitude[:, None, :]).reshape(-1, 9)
            root = np.ones((len(e), 3))
            root[:, 0] = np.sqrt(p)
            scale = root[:, :, None] * root[:, None, :]
            absorbed = inverse @ (0.25 * gamma[:, None] * products)
            absorbed = absorbed.reshape(-1, 3, 3) * scale
            m = np.eye(3) + absorbed
            m = m - 0.5j * (distance @ products).reshape(-1, 3, 3) * scale
            row = np.linalg.inv(m)[:, 0]
            inverted = row[:, 0]
            fission = 4 * (np.abs(row[:, 1:]) ** 2).sum(axis=1)
            # not from 1 - |U|^2 - fission, which would lose digits
            capture = 4 * np.einsum("ni,nij,nj->n", row, absorbed, row.conj()).real
        u = np.exp(-2j * phase) * (2 * inverted - 1)
        return np.abs(1 - u) ** 2, fission, capture


class _Unresolved(_Range):
    """Averages over unresolved resonances (LRU=2), for infinite dilution.

    With LSSF=1 (``complete``) they are contained in file 3 and not needed.
    """

    def __init__(self, records: _Records, formalism: float, fission: bool):
        grid = None
        if formalism == 1 and fission:
            head, grid = records.values_with_head()
            number = head[5]
        else:
            head = records.cont()
            number = head[4]
        self.spin, self.radius = head[:2]
        self.complete = bool(head[2])
        # (l, J, degrees of freedom of the competitive, neutron and fission widths,
        #  energies, interpolation law, table with D, GX, GN0, GG and GF as columns)
        self.groups = []
        for _ in range(int(number)):
            if formalism == 1 and not fission:
                head, values = records.values_with_head()
                for spacing, spin, freedom, neutron, gamma, _ in values.reshape(-1, 6):
                    table = np.array([[spacing, 0, neutron, gamma, 0]])
                    self.groups.append(
                        (int(head[2]), spin, (0, freedom, 0), np.ones(1), 2, table)
                    )
            else:
                head = records.cont()
                for _ in range(int(head[4])):
                    inner, values = records.values_with_head()
                    if formalism == 1:
                        spacing, spin, freedom, neutron, gamma, _ = values[:6]
                        table = np.tile([spacing, 0, neutron, gamma, 0], (len(grid), 1))
                        table[:, 4] = values[6 : 6 + len(grid)]
                        freedoms, energies, law = (0, freedom, inner[3]), grid, 2
                    else:
                        spin, law = inner[0], int(inner[2])
                        freedoms = values[2], values[3], values[5]
                        energies, table = values[6::6], values[6:].reshape(-1, 6)[:, 1:]
                    self.groups.append(
                        (int(head[2]), spin, freedoms, energies, law, table)
                    )
            self.mass_ratio = head[0]

    def prepare(self) -> None:
        """Cross sections at the given energies; :meth:`__call__` interpolates them."""
        given = np.unique(np.concatenate([g[3] for g in self.groups]))
        if len(given) < 2:
            given = np.array([self.first, self.last])
        # As in NJOY, cross sections are not interpolated across intervals wider than a
        # factor 1.26. These get more points, with interpolated widths.
        points = [given]
        for low, high in zip(given[:-1], given[1:]):
            if high > 1.26 * low:
                count = int(np.log(high / low) / 0.02) + 2
                points.append(np.geomspace(low, high, count)[1:-1])
        e = np.unique(np.concatenate(points))
        ends = np.array([len(e)])
        law = np.array([self.groups[0][4]])
        self.tables = [_Table(e, y, ends, law) for y in self.averages(e)]

    def nodes(self) -> np.ndarray:
        inside = self.tables[0].x
        inside = inside[(inside > self.first) & (inside < self.last)]
        return np.concatenate([super().nodes(), inside])

    def __call__(self, energy: np.ndarray) -> np.ndarray:
        x = self.tables[0].x
        return np.array([t(np.clip(energy, x[0], x[-1])) for t in self.tables])

    def averages(self, e: np.ndarray) -> np.ndarray:
        elastic, fission, capture = np.zeros((3, len(e)))
        k = self.wave_number(e)
        radius, scattering = self.radii(e)
        done = set()
        for l, spin, freedoms, energies, _, table in self.groups:
            sine2 = np.sin(_phase_shift(l, k * scattering)) ** 2
            if l not in done:
                elastic += 4 * (2 * l + 1) * sine2
                done.add(l)
            if len(energies) == 1:
                columns = np.repeat(table.T, len(e), axis=1)
            else:
                # The law is that of the cross sections. The widths are interpolated
                # linearly, as in NJOY
                columns = [np.interp(e, energies, y) for y in table.T]
            spacing, other, reduced, gamma, fissions = columns
            rho = k * radius
            penetrability = _penetrability(l, rho)[0] / rho
            neutron = reduced * penetrability * np.sqrt(e) * freedoms[1]
            widths = (other, neutron, fissions)
            g = (2 * spin + 1) / (4 * self.spin + 2)
            factor = 2 * np.pi * g / spacing
            elastic += factor * _fluctuation(widths, freedoms, gamma, 1)
            elastic -= factor * 2 * neutron * sine2
            fission += factor * _fluctuation(widths, freedoms, gamma, 2)
            capture += factor * _fluctuation(widths, freedoms, gamma, None)
        return np.array([elastic, fission, capture]) * np.pi / k**2


def _fluctuation(widths, freedoms, gamma, partner: int | None) -> np.ndarray:
    """Average of (neutron width) * (width) / (total width) over resonances.

    ``widths`` are the averages of the competitive, neutron and fission widths, which
    have chi-squared distributions with ``freedoms`` degrees of freedom (constant if
    0); ``gamma``, the capture width, is constant. ``partner`` is the index of the
    other width in the product, None for capture.

    From 1/x = integral of exp(-x t) dt, the average is a one-dimensional integral over
    products of the averages of exp(-width t), times width or width squared, which are
    known. In the variable ln(t) the trapezoidal rule is accurate to about 1e-10.
    """
    step = 0.2
    total = gamma + sum(widths)
    t = np.exp(np.arange(-40, 50, step))[:, None] / total
    average = np.exp(-gamma * t)
    for i, (width, freedom) in enumerate(zip(widths, freedoms)):
        power = (i == 1) + (i == partner)
        if freedom == 0:
            average = average * width**power * np.exp(-width * t)
            continue
        half = 0.5 * freedom
        average = average * (1 + width * t / half) ** (-half - power)
        average = average * (1, width, width**2 * (1 + 1 / half))[power]
    if partner is None:
        average = average * gamma
    return (average * t).sum(axis=0) * step


# ------------------------------------------------------------------ elastic angles


def _file4(lines: list[str], source: str) -> str:
    records = _Records(lines)
    representation = int(records.cont()[3])
    _, mass_ratio, isotropic, frame, _, _ = records.cont()
    if isotropic:
        flat = np.array([-1.0, 1.0]), np.array([0.5, 0.5])
        tables = [(1e-5, *flat), (2e7, *flat)]
        return _angle_text(mass_ratio, frame, tables, [2], [2])
    if representation not in (1, 2, 3):
        message = f"{source}: unknown angular distributions (LTT={representation})"
        raise ValueError(message)
    tables = []
    ends: list[int] = []
    laws: list[int] = []
    for kind in (1, 2) if representation == 3 else (representation,):
        head, region_ends, region_laws = records.tab2()
        ends += [len(tables) + int(i) for i in region_ends]
        laws += [int(i) for i in region_laws]
        for _ in range(int(head[5])):
            if kind == 1:
                head, coefficients = records.values_with_head()
                tables.append((head[1], *_legendre(coefficients)))
            else:
                head, table = records.tab1()
                nodes = np.unique(table.nodes())
                nodes = nodes[nodes >= table.x[0]]
                x, y = _linearise(lambda c, t=table: t(c)[None], nodes, 1e-3)[0]
                tables.append((head[1], x, np.maximum(y, 0)))
    if not set(laws) <= {1, 2, 3, 4, 5}:
        message = f"{source}: unknown interpolation of angular distributions: {laws}"
        raise ValueError(message)
    return _angle_text(mass_ratio, frame, tables, ends, laws)


def _angle_text(
    mass_ratio: float,
    frame: float,
    tables: list[tuple[float, np.ndarray, np.ndarray]],
    ends: list[int],
    laws: list[int],
) -> str:
    # 2: tables; 2 numbers per region, then for every energy the temperature, the
    # energy, a number that is not used, the number of points and their interpolation
    out = [f"2 {mass_ratio:.7g} {frame:.0f}", str(len(tables)), str(len(ends))]
    out += [f"{end} {law}" for end, law in zip(ends, laws)]
    for energy, x, y in tables:
        out += [f"0 {energy:.10e} 0 {len(x)}", "1", f"{len(x)} 2"]
        out += [f"{a:.8e} {b:.7e}" for a, b in zip(x, y)]
    return "\n".join(out) + "\n"


def _legendre(coefficients: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Cosines and probability densities for linear interpolation."""
    a = np.concatenate([[1.0], coefficients])
    a = a * (np.arange(len(a)) + 0.5)
    nodes = np.cos(np.linspace(np.pi, 0, 2 * len(a) + 1))
    peak = np.polynomial.legendre.legval(nodes, a).max()
    x, y = _linearise(
        lambda c: np.polynomial.legendre.legval(c, a)[None], nodes, 0, 1e-3 * peak
    )[0]
    return x, np.maximum(y, 0)
