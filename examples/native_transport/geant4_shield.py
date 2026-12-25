"""Photons through a thick iron shield into a detector, simulated by Geant4 with weight
windows that the native engine generates, and without.

    python geant4_shield.py --data /path/to/cross_sections.xml --thickness 25
"""

from __future__ import annotations

import argparse
import math
import time

import numpy as np

from geant4_python_application import Application
from geant4_python_application import transport as mc

GDML = """<gdml><define/><materials/><solids>
<box name="world" x="100" y="100" z="{world}" lunit="cm"/>
<box name="slab" x="40" y="40" z="{t}" lunit="cm"/>
<tube name="tube" rmax="4" z="8" deltaphi="360" aunit="deg" lunit="cm"/>
</solids><structure>
<volume name="shield_v"><materialref ref="G4_Fe"/><solidref ref="slab"/></volume>
<volume name="crystal_v"><materialref ref="G4_SODIUM_IODIDE"/><solidref ref="tube"/>
</volume>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="world"/>
<physvol name="shield"><volumeref ref="shield_v"/>
<position z="{middle}" unit="cm"/></physvol>
<physvol name="crystal"><volumeref ref="crystal_v"/>
<position z="{behind}" unit="cm"/></physvol>
</volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""


def make_windows(gdml: str, thickness: float, data) -> mc.WeightWindows:
    geometry = mc.read_gdml(gdml)
    flux = mc.Tally.cell(geometry.cell("crystal"))
    source = mc.Source.point((0, 0, -1), direction=(0, 0, 1), energy=1e6)
    simulation = mc.Simulation(geometry.cells, source, tallies=[flux], data=data)
    depth = math.ceil(thickness) + 13
    mesh = mc.Mesh((-20, -20, 0), (20, 20, depth), (9, 9, depth))
    groups = [1e3, 2e5, 5e5, 1.01e6]
    return simulation.optimize(flux, mesh, energy=groups, histories=4000)


def simulate(app: Application, seconds: float, batch: int) -> tuple[float, float, int]:
    """Mean energy in the crystal (keV per photon), its error, number of events."""
    deposits, start = [], time.monotonic()
    while time.monotonic() - start < seconds:
        deposits.append(np.asarray(app.run(batch).energy_in_volume("crystal")))
    x = np.concatenate(deposits)
    return x.mean(), x.std() / math.sqrt(len(x)), len(x)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", help="cross_sections.xml of a nuclear data library")
    parser.add_argument("--thickness", type=float, default=15, help="iron, in cm")
    parser.add_argument("--seconds", type=float, default=20, help="per simulation")
    args = parser.parse_args()

    t = args.thickness
    gdml = GDML.format(t=t, middle=t / 2, behind=t + 9, world=2 * t + 60)
    start = time.monotonic()
    windows = make_windows(gdml, t, args.data)
    print(f"windows made in {time.monotonic() - start:.1f} s")
    with Application(gdml=gdml, seed=1) as app:
        app.set_event_fields({"id", "step_energy", "step_volume"})
        app.set_weight_windows(windows)
        app.generator.particle("gamma").energy(1, "MeV")
        app.generator.position(0, 0, -1, "cm").direction(0, 0, 1)
        simulate(app, 0.1, 100)  # leaves the initialization out of the comparison
        for name, w, batch in (("with", windows, 1000), ("without", None, 10_000)):
            app.set_weight_windows(w)
            mean, error, events = simulate(app, args.seconds, batch)
            print(
                f"{name:7} windows: {mean:.4g} +- {error:.2g} keV per photon, "
                f"{events} events"
            )


if __name__ == "__main__":
    main()
