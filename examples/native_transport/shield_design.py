"""How thick must a gamma shield be, and how much do tolerances matter?

A 2 MeV photon beam hits 20 cm of water followed by lead. Newton's method finds the
lead thickness for a wanted dose reduction. The derivative it needs comes from the
same run as the dose, so there are no finite differences between noisy runs, and
weight windows generated on the fly keep the statistical error the same however
thick the shield gets.

    python shield_design.py --data /path/to/cross_sections.xml
"""

from __future__ import annotations

import argparse

import numpy as np

from geant4_python_application import transport as mc

# air kerma-like response: photon energy (eV) times mass energy absorption (cm2/g)
ENERGY = [1e4, 3e4, 6e4, 1e5, 2e5, 5e5, 1e6, 2e6, 3e6]
MU_EN_AIR = [
    4.742,
    0.1537,
    0.03041,
    0.02325,
    0.02672,
    0.02966,
    0.02789,
    0.02345,
    0.02057,
]
RESPONSE = (ENERGY, [e * m for e, m in zip(ENERGY, MU_EN_AIR)])


def transmission(water_cm: float, lead_cm: float, data: str, seed: int):
    """Dose behind the shield relative to the open beam, with d/d(thickness)."""
    water = mc.Material("water", {"H": 2, "O": 1}, 1.0)
    lead = mc.Material("lead", {"Pb": 1}, 11.35)
    cells = mc.slabs([(water_cm, water), (lead_cm, lead)])
    total = water_cm + lead_cm
    exit_plane = next(
        s
        for s in cells[-1].region.surfaces
        if isinstance(s, mc.ZPlane) and abs(s.offset - total) < 1e-9
    )
    dose = mc.Tally.surface(exit_plane, response=RESPONSE, derivatives=True)
    # In a slab problem, scaling the density of a layer is scaling its thickness.
    simulation = mc.Simulation(
        cells,
        mc.Source.point((0, 0, 1e-9), energy=2e6, direction=(0, 0, 1)),
        tallies=[dose],
        parameters=[mc.Parameter(water), mc.Parameter(lead)],
        survival_biasing=True,
        data=data,
        seed=seed,
    )
    mesh = mc.Mesh((-1000, -1000, 0), (1000, 1000, total), (1, 1, 30))
    simulation.optimize(dose, mesh, histories=2000)
    result = simulation.run(relative_error=0.02, max_seconds=20)[dose]
    open_beam = np.interp(2e6, *RESPONSE)
    value = result.mean[0, 0] / open_beam
    gradient = np.array([d.mean[0, 0] for d in result.derivatives]) / open_beam
    return value, result.relative_error[0, 0], gradient / [water_cm, lead_cm]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data", help="cross_sections.xml of a nuclear data library")
    parser.add_argument("--target", type=float, default=1e-4, help="dose transmission")
    args = parser.parse_args()

    water, lead = 20.0, 10.0
    for step in range(8):
        value, error, gradient = transmission(water, lead, args.data, seed=step + 1)
        print(f"lead {lead:6.2f} cm: transmission {value:.3e} +- {error:.1%}")
        if abs(value / args.target - 1) < 2 * error:
            break
        # ln(transmission) is nearly linear in the thickness
        lead += np.log(args.target / value) / (gradient[1] / value)
    print("Change of the dose for 1% more density:")
    for name, thickness, slope in zip(("water", "lead"), (water, lead), gradient):
        print(f"  {name}: {slope * thickness / value:+.2f}%")


if __name__ == "__main__":
    main()
