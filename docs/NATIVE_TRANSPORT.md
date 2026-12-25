# Native transport engine

`geant4_python_application.transport` is a second Monte Carlo engine in this
package. It is written from scratch in C++17, does not use Geant4, and
transports photons and neutrons. It complements Geant4 rather than replacing it:
use it for questions that released Geant4 (checked for 11.4.3) does not answer
by itself, and Geant4 for everything that needs charged particles, hadronic
physics, optical photons or detailed detector response. [The two can be
combined](#with-geant4).

| Capability                                         | Released Geant4 11.4.3                                                                                                 | Native engine                                                                             |
| -------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------- |
| Multiplication factor k                            | No k-eigenvalue mode; done with external codes such as G4-STORK                                                        | Power iteration with source entropy and errors corrected for correlated cycles            |
| Weight windows                                     | Applies windows that the user supplies; does not generate them                                                         | Generated automatically for a chosen tally, also [for Geant4](#windows-for-geant4)        |
| Derivatives of results                             | None (an external work-in-progress fork differentiates Geant4 11.0.4)                                                  | With respect to densities and cross sections, in the same run as the result               |
| Point detectors                                    | None; scorers need particles to enter or cross a volume                                                                | Photons and multigroup particles                                                          |
| Delta (Woodcock) tracking                          | None; available for photons in the external G4HepEm. Regular navigation skips faces between voxels of equal material | Voxel grids with a density per voxel                                                      |
| Reflective and periodic boundaries                 | No general boundary condition for all particles                                                                        | On any surface; periodic for parallel planes                                              |
| Statistical checks, stopping at a target precision | `G4ConvergenceTester` and `G4StatAnalysis`, opt-in; stopping has to be coded                                           | On every tally; `run(relative_error=0.01)`                                                |
| Continuing a finished run                          | Random engine state can be saved, tallies are up to the user                                                           | `save` and `load`; the result equals that of one long run                                 |
| Results and number of threads                      | Events are reproducible; the last digits of summed tallies are not promised to be                                      | Sums are identical to the last bit                                                        |

Most of these features exist in other codes, among them MCNP, OpenMC and
Serpent. What is new is having them next to Geant4 in one Python package.

## Limits

- No charged particles. Electrons and positrons deposit their energy where they
  are created, so energy deposition is wrong within an electron range of an
  interface. Without bremsstrahlung, about a quarter of the scattered photons
  behind 2 cm of lead is missing at 5 MeV; at 1 MeV the effect is small.
- No Doppler broadening of Compton scattering (shifts of about 1% between energy
  bins for 100 keV photons in water), no annihilation in flight, and no
  polarisation.
- Neutrons produce no photons, and there is no coupled neutron-photon transport.
- Neutron data are used at the closest temperature in the library, without
  interpolation. A warning is given if it is more than 50 K away. There is no
  resonance upscattering correction, and delayed neutrons are emitted at once.
- No depletion, and no universes or lattices in the geometry.
- Point detectors do not work with continuous-energy neutrons.
- Point detectors count the direct flux of isotropic sources only. Broad beams,
  cones and recorded particles need `collided_only=True`, and their direct flux
  added by hand.
- Derivatives are not available with respect to positions or shapes, and not in
  criticality calculations. Those of neutron heating exist for whole densities
  only, and photon parameters act on elements, not on nuclides.
- The engine has been compared with analytic solutions, OpenMC and Geant4 (see
  [Validation](#validation)), but not with experiments. Do not use it for safety
  decisions.

## Installation

The engine is part of the normal installation. Create a fresh environment first:

```bash
python3 -m venv g4-env
source g4-env/bin/activate
python -m pip install --upgrade pip
pip install "geant4-python-application[transport]"
```

The `transport` extra adds `h5py`, which reads nuclear data. Where Geant4 is not
available, the engine can be built from a clone without it. That needs a C++17
compiler, git and an internet connection, but no Geant4:

```bash
pip install ".[transport]" -Ccmake.define.GEANT4_PYTHON_APPLICATION_GEANT4=OFF
```

### Data

Photon and neutron problems need evaluated data in the HDF5 format of OpenMC,
for example ENDF/B-VII.1 or ENDF/B-VIII.0 from <https://openmc.org/data>. Pass
the path as `data=`, or set `OPENMC_CROSS_SECTIONS` to its `cross_sections.xml`.
Multigroup problems need no data files.

Geant4's own data files are not used. The photon data (G4EMLOW) state that they
"must be used within Geant4".

## A first problem

```python
from geant4_python_application import transport as mc

water = mc.Material("water", {"H": 2, "O": 1}, density=1.0)
surface = mc.Sphere(30, boundary="vacuum")
ball = mc.Cell(-surface, fill=water)

heating = mc.Tally.cell(ball, "heating")
leakage = mc.Tally.surface(surface)
simulation = mc.Simulation(
    [ball],
    mc.Source.point(energy=1e6),
    particle="photon",
    tallies=[heating, leakage],
    data="/path/to/cross_sections.xml",
)
result = simulation.run(relative_error=0.01)
print(result[heating])  # eV per source photon, with its standard deviation
print(result.summary())  # ten statistical checks per tally
```

Lengths are in cm and energies in eV, unlike the mm and keV of the Geant4 part.
After a run, changes to the problem need `simulation.reset()`, which discards
the results. Regions combine half spaces (`-s` inside or below a surface, `+s`
the other side) with `&`, `|` and `~`. The outermost surfaces need a `boundary`:
`"vacuum"` or `"reflective"`, or `mc.periodic(plane1, plane2)`.

## Deep penetration

```python
mesh = mc.Mesh((-50, -50, 0), (50, 50, 100), (10, 10, 50))
simulation.optimize(dose, mesh)
result = simulation.run(relative_error=0.02)
```

`optimize` runs short simulations that estimate how much a particle at each
place and energy contributes to the tally `dose`, and sets weight windows
accordingly. They change the precision and not the expected result. Bins of
about half to one mean free path work well; give `energy` groups where the
attenuation depends strongly on energy.

## Derivatives

```python
parameters = [
    mc.Parameter(lead),  # density of the lead
    mc.Parameter(steel, "capture", nuclide="Fe56", energy=(1e3, 1e5)),
]
dose = mc.Tally.surface(outside, derivatives=True)
simulation = mc.Simulation(
    cells,
    source,
    particle="neutron",
    parameters=parameters,
    tallies=[dose],
    data=library,
)
result = simulation.run(relative_error=0.01)
result[dose].sensitivities  # % change of the dose per % change of each parameter
```

All derivatives come from the same histories as the result, so they do not
suffer from the noise of a difference between two runs. In a stack of slabs,
scaling the density of a layer is the same as scaling its thickness;
[shield_design.py](../examples/native_transport/shield_design.py) uses that to
find a shield thickness by Newton's method. The variance grows with the number
of collisions, so expect larger errors in thick scattering media.

## Criticality

```python
source = mc.Source.point(energy=mc.watt())
simulation = mc.Simulation(cells, source, particle="neutron", data=library)
result = simulation.criticality(10_000, inactive=50, active=200)
print(result)  # k = ... +- ...
```

`result.entropy` shows whether the fission source has settled; a warning is
raised if it was still changing after the inactive cycles.
`survival_biasing=True` usually gives a smaller error of k for the same number
of histories.

Errors take the correlation between cycles into account as far as the run shows
it. In large, loosely coupled systems the local flux varies over many cycles:
use several hundred active ones.

## Neutron data

Cross sections are read point by point. Resonances that are not resolved are
sampled from probability tables, and bound atoms scatter with thermal scattering
tables, which have to be named:

```python
water = mc.Material(
    "water", {"H": 2, "O": 1}, density=1.0, thermal=["c_H_in_H2O"], temperature=294
)
```

Elements are expanded to their natural isotopes. A few rare isotopes that
libraries lack are replaced by their neighbours, as in OpenMC; any other missing
nuclide is an error.

## With Geant4

`mc.read_gdml` turns a GDML geometry into native cells and materials, so that
one geometry description serves both. It reads boxes, trapezoids (`trd`), tubes,
cones, spheres, orbs, their boolean combinations and nested placements, and
raises `NotImplementedError` for anything else.

A thick shield is a job for the native engine, and a detector behind it one for
Geant4:

```python
gdml = Path("setup.gdml").read_text()
geometry = mc.read_gdml(gdml)
back = mc.ZPlane(15, boundary="vacuum")  # behind the shield: the native part ends here
for cell in geometry.cells:
    cell.region = cell.region & -back  # this also clears cell.volume

current = mc.Tally.surface(back)
simulation = mc.Simulation(
    geometry.cells,
    mc.Source.point((0, 0, -1), direction=(0, 0, 1), energy=1e6),
    tallies=[current],
    record=[back],
)
simulation.optimize(current, mc.Mesh((-20, -20, 0), (20, 20, 15), (5, 5, 15)))
simulation.run(20_000)
handoff = mc.to_primaries(simulation, 10_000)

with Application(gdml=gdml) as app:
    events = app.run(handoff.primaries)
deposit = ...  # one number per event
print(handoff.per_source_particle(deposit))
```

Geant4 primaries carry no weights, so `to_primaries` draws particles in
proportion to theirs. The error of `per_source_particle` covers both
simulations. In the other direction, `mc.from_events` makes a native source of
the particles that enter a volume in Geant4. After `criticality`, the errors
neglect that the cycles are correlated.

### Windows for Geant4

Instead of handing particles over, the native engine can also tell Geant4 where to
look. `optimize` generates weight windows, and Geant4 uses them in a simulation
of the whole set-up with its complete physics, electrons included:

```python
gdml = Path("setup.gdml").read_text()
geometry = mc.read_gdml(gdml)
flux = mc.Tally.cell(geometry.cell("crystal"))
simulation = mc.Simulation(
    geometry.cells,
    mc.Source.point((0, 0, -1), direction=(0, 0, 1), energy=1e6),
    tallies=[flux],
)
windows = simulation.optimize(
    flux,
    mc.Mesh((-20, -20, 0), (20, 20, 28), (9, 9, 28)),
    energy=[1e3, 2e5, 5e5, 1.01e6],
    histories=4000,
)

with Application(gdml=gdml) as app:
    app.set_weight_windows(windows)  # before the first run
    app.generator.particle("gamma").energy(1, "MeV")
    app.generator.position(0, 0, -1, "cm").direction(0, 0, 1)
    events = app.run(6000)
    deposit = events.energy_in_volume("crystal")  # includes the weights
```

Describe the same source to both. The windows need not be accurate: they decide how
fast the result converges, not what it converges to.
[geant4_shield.py](../examples/native_transport/geant4_shield.py) compares runs with
and without them.

- They pay off behind thick shields only. For the energy that 1 MeV photons leave
  in a crystal behind iron, the same precision took as long as without windows for
  5 cm, about 7 times less for 15 cm and more than 100 times less for 25 cm.
- Averages over events are right, but the spectrum of the energy per event is not,
  because copies of a particle pile up in one event. For pulse heights, use the
  hand-over above.
- Photons and neutrons are split, and their secondaries inherit the weight. Windows for
  neutrons do not help with the photons that neutrons produce in the shield, and make
  the dose from those converge more slowly.
- Results that the windows were not made for stay right but may converge more
  slowly. The energy deposited in the shield itself is one of them.
- The default physics list and most others remove neutrons older than 10 µs, but
  only check at the start of a step. Windows shorten the steps, which changes the
  number of slow neutrons unless that limit is lifted: call `app.initialize()` and
  then `app.command("/physics_engine/neutron/timeLimit 10 s")`, with and without
  windows. The `HP` lists and `Shielding` have no such limit, nor that command.

## Validation

Run [validate.py](../examples/native_transport/validate.py) to repeat the
comparisons with analytic solutions, and with `--data` those with stored OpenMC
results. At the time of writing, the largest of its 98 deviations is 2.4
standard errors. Errors below are one standard error.

**Analytic solutions.** Critical spheres, slabs and cylinders of LA-13511, flux
around a point source in an infinite medium, and transmission through 5 to 20
mean free paths of a scattering slab, down to 1e-8, with its derivatives. The
stated errors are honest: 95% intervals contained the true value in 93 to 96% of
400 repeated runs.

**Neutrons, against OpenMC 0.15.3** with the same ENDF/B-VII.1 files. Pointwise
cross sections of all 423 nuclides agree to about 14 digits outside the
unresolved resonance range.

| System                               | k, native         | Native - OpenMC (pcm) |
| ------------------------------------ | ----------------- | --------------------- |
| Bare highly enriched uranium sphere  | 0.99971 ± 0.00024 | -16 ± 31              |
| Bare plutonium sphere                | 0.99982 ± 0.00024 | -3 ± 30               |
| Bare U-233 sphere                    | 1.00012 ± 0.00039 | +18 ± 46              |
| Uranium sphere, uranium reflector    | 1.00266 ± 0.00032 | -35 ± 44              |
| Light water pin cell                 | 1.35202 ± 0.00019 | +15 ± 28              |
| Uranium and water sphere             | 1.04304 ± 0.00017 | -7 ± 23               |
| Uranyl fluoride solution sphere      | 1.19552 ± 0.00016 | -5 ± 22               |
| Graphite and uranium sphere          | 0.65201 ± 0.00029 | +35 ± 41              |

**Photons, against OpenMC.** Energy deposition and leakage of spheres of water,
iron and lead at 0.1, 1 and 10 MeV agree within statistical errors of 0.05 to
1%. Spectra differ where Doppler broadening matters.

**Photons, against Geant4 11.2.2** (`G4EmStandardPhysics_option4`). Differences
come mostly from the photon data; Geant4's own physics lists differ by as much
for iron.

| Quantity                                                    | Native against Geant4 |
| ----------------------------------------------------------- | --------------------- |
| Scattered photons behind 20 cm of water, 1 MeV              | -0.2 ± 0.2%           |
| Scattered photons behind 5 cm of iron, 1 MeV                | -1.8 ± 0.3%           |
| Photons behind 15 cm of iron, 1 MeV                         | -2.6 ± 0.8%           |
| Energy in a NaI crystal behind it, native engine and Geant4 | -3.7 ± 1.7%           |

**Weight windows in Geant4**, against Geant4 11.2.2 without them. Runs of equal
length, 45 s each:

| 1 MeV photons on iron, energy in a NaI crystal behind it | With windows (keV)  | Without (keV)   |
| -------------------------------------------------------- | ------------------- | --------------- |
| 5 cm                                                     | 87.46 ± 0.33        | 88.36 ± 0.34    |
| 15 cm                                                    | 1.277 ± 0.016       | 1.270 ± 0.042   |
| 25 cm                                                    | 0.01534 ± 0.00034   | 0.027 ± 0.006   |

At 25 cm the hand-over from the native engine gives 0.0148 ± 0.0002. The energy
spectrum of the photons entering the crystal agrees as well, and so does that of
neutrons behind 15 cm of water, to 1 to 2% in seven bins from thermal energies to
2 MeV.

Geometry read from GDML assigned over 130,000 points to the same volumes as
Geant4, except inside spheres with a theta cut. There the exact solution agrees
with the native engine: Geant4 11.2.2 loses 13% of the track length in a
hemisphere. In a second hybrid set-up (0.8 MeV through concrete, lead and
polyethylene into CsI) the energy in the crystal was 1.005 ± 0.005 times that of
Geant4 alone.
