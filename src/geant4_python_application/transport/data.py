"""Evaluated nuclear and atomic data in the HDF5 format of OpenMC.

Libraries such as ENDF/B-VII.1 and ENDF/B-VIII.0 are distributed in this format at
https://openmc.org/data. Geant4's own data files are deliberately not used: the
terms of its photon data (G4EMLOW) only allow them to be used within Geant4.
"""

from __future__ import annotations

import os
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

_ENDF_SHELLS = [
    "K",
    "L1",
    "L2",
    "L3",
    "M1",
    "M2",
    "M3",
    "M4",
    "M5",
    "N1",
    "N2",
    "N3",
    "N4",
    "N5",
    "N6",
    "N7",
    "O1",
    "O2",
    "O3",
    "O4",
    "O5",
    "O6",
    "O7",
    "O8",
    "O9",
    "P1",
    "P2",
    "P3",
    "P4",
    "P5",
    "P6",
    "P7",
    "P8",
    "P9",
    "P10",
    "P11",
    "Q1",
    "Q2",
    "Q3",
]


def _h5py():
    try:
        import h5py
    except ImportError as error:
        message = (
            "Reading nuclear data needs h5py: "
            "pip install 'geant4-python-application[transport]'"
        )
        raise ImportError(message) from error
    return h5py


class DataLibrary:
    """The files listed in a ``cross_sections.xml``.

    ``path`` is that file or its directory, by default the environment variable
    ``OPENMC_CROSS_SECTIONS``.
    """

    def __init__(self, path: str | os.PathLike | None = None):
        if path is None:
            path = os.environ.get("OPENMC_CROSS_SECTIONS")
            if not path:
                message = (
                    "No nuclear data library. Download one (https://openmc.org/data) "
                    "and pass its path as `data=`, or set OPENMC_CROSS_SECTIONS to "
                    "its cross_sections.xml"
                )
                raise FileNotFoundError(message)
        self.path = Path(path).expanduser()
        if self.path.is_dir():
            self.path = self.path / "cross_sections.xml"
        root = ET.parse(self.path).getroot()
        directory = root.findtext("directory")
        base = self.path.parent / directory if directory else self.path.parent
        if not base.is_dir():
            base = self.path.parent
        self.files: dict[tuple[str, str], Path] = {}
        for entry in root.iter("library"):
            for name in entry.get("materials", "").split():
                self.files[entry.get("type"), name] = base / entry.get("path")

    def open(self, kind: str, name: str):
        """Open the file for ``name``; kind is neutron, photon or thermal."""
        if (kind, name) not in self.files:
            msg = f"{self.path} has no {kind} data for {name}"
            raise KeyError(msg)
        return _h5py().File(self.files[kind, name], "r")

    def __contains__(self, key: tuple[str, str]) -> bool:
        return key in self.files


def _repeat(values, at):
    return np.insert(values, at, values[at])


def load_photon_element(engine, library: DataLibrary, symbol: str) -> int:
    """Add an element's photon data to a native engine; returns its index."""
    with library.open("photon", symbol) as file:
        group = file[symbol]
        pair = group["pair_production_nuclear/xs"][:]
        if "pair_production_electron" in group:
            pair = pair + group["pair_production_electron/xs"][:]
        sf = group["incoherent/scattering_factor"][:]
        ff = group["coherent/scattering_factor"][:]
        # The grid holds one point per absorption edge. Repeat it, without the new
        # shell, so that interpolation makes a step there instead of a ramp.
        xs = [
            (int(s["xs"].attrs["threshold_idx"]), s["xs"][:])
            for s in map(group["subshells"].get, group["subshells"])
        ]
        edges = np.unique([k for k, _ in xs if k > 0])
        energy = np.insert(group["energy"][:], edges, group["energy"][:][edges])
        photoelectric = group["photoelectric/xs"][:]
        below = [
            sum(x[k - k0] for k0, x in xs if k0 < k <= k0 + len(x) - 1) for k in edges
        ]
        index = engine.add_photon_element(
            energy,
            _repeat(group["coherent/xs"][:], edges),
            _repeat(group["incoherent/xs"][:], edges),
            np.insert(photoelectric, edges, below),
            _repeat(pair, edges),
            sf[0],
            sf[1],
            ff[0],
            ff[1],
        )
        shells = group["subshells"]
        names = [x.decode() for x in shells.attrs["designators"]]
        # transitions number the shells in the order of the ENDF-6 manual, from 1
        order = {_ENDF_SHELLS.index(n) + 1: i for i, n in enumerate(names)}
        order[0] = -1
        for name in names:
            shell = shells[name]
            transitions = []
            if "transitions" in shell:
                transitions = [
                    (order[int(a)], order[int(b)], energy, probability)
                    for a, b, energy, probability in shell["transitions"][:]
                ]
            k0, x = int(shell["xs"].attrs["threshold_idx"]), shell["xs"][:]
            engine.add_photon_shell(
                index,
                float(shell.attrs.get("binding_energy", 0.0)),
                k0 + int(np.searchsorted(edges, k0, side="right")),
                _repeat(x, edges[edges > k0] - k0),
                transitions,
            )
    return index
