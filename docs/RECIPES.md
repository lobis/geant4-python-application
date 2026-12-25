# Recipes for common tasks

Short answers to what people often ask for on the Geant4 forum. Each block runs
as it is. On macOS and Windows, put the code of a script under
`if __name__ == "__main__":`, since Geant4 runs in a process of its own.

Energies are in keV, positions of sources in cm, times in microseconds, unless a
function says otherwise. Statistical errors are one standard deviation.

- [Particles from a file](#particles-from-a-file)
- [Results without storing events](#results-without-storing-events)
- [Cross sections and reaction channels](#cross-sections-and-reaction-channels)
- [Your own cross sections](#your-own-cross-sections)
- [Evaluated data from ENDF files](#evaluated-data-from-endf-files)
- [Dose rates and other responses](#dose-rates-and-other-responses)
- [Thick shields and rare processes](#thick-shields-and-rare-processes)
- [CAD files](#cad-files)
- [Field maps](#field-maps)
- [Detector response](#detector-response)
- [Cosmic muons](#cosmic-muons)
- [Things that move](#things-that-move)
- [Radioactive sources](#radioactive-sources)
- [Activation and cooling](#activation-and-cooling)

## Particles from a file

`sources` reads and writes text (CSV), ROOT (with `uproot`) and MCPL files, and
reads IAEA phase spaces. Column names and units are recognised, or can be given.

```python
import geant4_python_application as g4
from geant4_python_application import sources

with open("beam.csv", "w") as file:
    file.write("particle,energy_MeV,x_cm,y_cm,z_cm,dx,dy,dz\n")
    file.write("gamma,1.17,0,0,-40,0,0,1\ngamma,1.33,0.5,0,-40,0,0,1\n")

primaries = sources.read("beam.csv")
with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
    app.set_event_fields(sources.CROSSING_FIELDS)
    events = app.run(sources.repeat(primaries, 500))

    # keep what enters a volume, as the source of another simulation
    entered = sources.crossing(events, "box")
    sources.write("box.mcpl", entered, histories=len(events))
    again = sources.read("box.mcpl", columns={"event": "userflags"})
print(len(again), sources.header("box.mcpl")["histories"])
```

Results of the second simulation have to be divided by the number of particles
of the first one, which is what `histories` is for.

## Results without storing events

Tallies add up during the run, so millions of events need no memory.

```python
import numpy as np

with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
    app.set_event_fields({"id"})
    app.generator.particle("gamma").energy(1, "MeV")
    app.generator.position(0, 0, -40, "cm").direction(0, 0, 1)
    app.tallies.fluence("photons", "box", "gamma", edges=np.arange(0, 1101, 100))
    app.tallies.pulse_height("spectrum", "box", edges=np.arange(0, 1101, 10))
    app.run(10_000)
    flux = app.tallies["photons"]
    print(flux.mean, flux.error)  # 1/cm2 per event, by energy bin
    print(app.tallies["spectrum"].mean.sum())  # share of events that leave energy
```

## Cross sections and reaction channels

```python
energies = np.geomspace(10, 10_000, 50)
table = g4.cross_sections.table("gamma", "Pb", energies)  # barn, by process
print({process: values[0] for process, values in table.items()})

channels = g4.cross_sections.reactions("gamma", "Co59", 16_500, samples=5000)
for channel in channels[:5]:
    print(channel)
print(g4.cross_sections.cross_section(channels, neutron=1))  # (gamma,n) and its error
```

Channels come from the models of the physics list. At low energies they can be
far from measured values, so compare before you rely on them.

## Your own cross sections

```python
with g4.Application(gdml=g4.basic_gdml, physics="FTFP_BERT_HP", seed=1) as app:
    app.set_cross_sections(
        {
            "particle": "neutron",
            "process": "nCapture",
            "target": "H",
            "energies": [1e-8, 1e4],  # keV
            "values": [16.7, 1.67e-5],  # barn
            "interpolation": "log-log",
        },
        {"particle": "neutron", "process": "hadElastic", "factor": 1.05},
    )
    print(app.cross_sections("neutron", "G4_WATER", [2.53e-5]))  # 1/cm
```

This changes how often a reaction happens, not what comes out of it.

## Evaluated data from ENDF files

`endf.overlay` makes a copy of Geant4's neutron data in which the cross sections
of some isotopes come from ENDF-6 files. Geant4 uses it if `G4NEUTRONHPDATA`
points to it before the application is made, with a physics list that has `HP`
in its name.

<!-- not run: needs an evaluated file -->

```python
import os
from geant4_python_application import endf

library = endf.overlay(["n-026_Fe_056.endf"], "my_neutron_data")
os.environ["G4NEUTRONHPDATA"] = str(library)
```

Angular and energy distributions stay those of Geant4's library, except for
elastic scattering with `elastic_angles=True`. Files with R-matrix limited
resonances (LRF=7) have to be processed with NJOY first.

## Dose rates and other responses

A fluence tally can be folded with a `response`, a pair of energies (keV) and
values. For dose rates, give the fluence-to-dose conversion coefficients that
you work to: the package comes without tables of them. With the values equal to
the energies, as here, the result is the energy fluence. Particles with energies
outside of the table do not count. With coefficients in pSv cm2 the result is in
pSv per source particle, which times the particles of the source per second is a
dose rate.

```python
energies = [10, 10_000]
with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
    app.set_event_fields({"id"})
    app.generator.particle("gamma").energy(662, "keV")
    app.generator.position(0, 0, -40, "cm").direction(0, 0, 1)
    app.tallies.fluence("folded", "World_PV", "gamma", response=(energies, energies))
    app.run(10_000)
    folded = app.tallies["folded"]
print(folded.mean, "keV/cm2 per photon, averaged over the volume")
```

## Thick shields and rare processes

Importances split particles on their way through a shield, and process biasing
makes rare reactions more frequent. Averages stay the same, errors get smaller.

```python
import math

layers, volumes = "", ""
for i in range(10):
    volumes += (
        f'<volume name="layer{i}_lv"><materialref ref="G4_Pb"/>'
        '<solidref ref="layer"/></volume>'
    )
    layers += (
        f'<physvol name="layer{i}"><volumeref ref="layer{i}_lv"/>'
        f'<position z="{10 * i + 5}"/></physvol>'
    )
shield = f"""<gdml><define/><materials/><solids>
<box name="w" x="1000" y="1000" z="1000"/><box name="layer" x="500" y="500" z="10"/>
<box name="d" x="500" y="500" z="10"/></solids><structure>{volumes}
<volume name="detector_lv"><materialref ref="G4_AIR"/><solidref ref="d"/></volume>
<volume name="World"><materialref ref="G4_AIR"/><solidref ref="w"/>{layers}
<physvol name="detector"><volumeref ref="detector_lv"/><position z="150"/></physvol>
</volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""

with g4.Application(gdml=shield, seed=1) as app:
    app.set_importances({f"layer{i}": 2**i for i in range(10)}, ["gamma"])
    app.set_event_fields({"id"})
    app.generator.particle("gamma").energy(1, "MeV")
    app.generator.position(0, 0, -20, "cm").direction(0, 0, 1)
    app.tallies.fluence("behind", "detector", "gamma")
    app.run(5000)
    print(app.tallies["behind"])
    # direct photons alone, for comparison
    print(math.exp(-0.0710 * 11.35 * 10) / 2500)
```

`app.set_process_biasing({"particle": "gamma", "process": "photonNuclear", "factor": 100})`
does the same for a process. `app.set_weight_windows` takes windows that the
native transport engine generates by itself, see
[NATIVE_TRANSPORT.md](NATIVE_TRANSPORT.md). For a small or distant detector,
`sources.isotropic_towards` starts more particles in its direction.

## CAD files

STL, OBJ and PLY files are read without another package. Meshes are checked,
since Geant4 gives wrong results for open or inside-out surfaces without
telling.

```python
from geant4_python_application import cad

part = cad.Part("cube", *cad.cube_mesh(40))  # or cad.read_mesh("part.stl", unit="mm")
gdml = cad.assembly_gdml(
    [part, part.moved((0, 0, 60), rotation=(0, 0, 45), name="turned")],
    {"cube": "G4_Al", "turned": {"formula": "NaI", "density": 3.67}},
)
with g4.Application(gdml=gdml, seed=1) as app:
    app.generator.particle("gamma").energy(100, "keV")
    app.generator.position(0, 0, -5, "cm").direction(0, 0, 1)
    events = app.run(100)
    print(app.detector.check_overlaps(), g4.Scoring.energy_deposit(events, "turned"))
```

`cad.read_step` reads STEP files through the optional package `gmsh`. It has
only been tested with a stand-in for `gmsh` so far, so check the parts that it
returns.

## Field maps

```python
from geant4_python_application import fields

x, z = np.linspace(-10, 10, 21), np.linspace(-20, 20, 41)
field = np.zeros((21, 21, 41, 3))
field[..., 1] = 0.5 * np.exp(-((z / 8) ** 2))  # tesla
magnet = fields.FieldMap(x, x, z, magnetic=field, position=(0, 0, 0))
# or fields.read_map("comsol_export.txt")

with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
    app.detector.set_field_maps(magnet)
    app.generator.particle("e-").energy(10, "MeV").position(0, 0, -40)
    events = app.run(10)
```

## Detector response

```python
from geant4_python_application import response

with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
    app.generator.particle("gamma").energy(662, "keV")
    app.generator.position(0, 0, -40, "cm").direction(0, 0, 1)
    app.set_event_fields({"id", "step_energy", "step_volume", "step_time"})
    events = app.run(2000)

hits = response.hits(events, ["box"], threshold=10)
measured = response.broaden(hits.energy, response.fwhm_at(662, 0.07), seed=1)
start = response.event_times(len(events), activity=5000, seed=1)
times = start[hits.event] + hits.time
kept = response.dead_time(times, tau=5, paralyzable=False)
print(response.measuring_time(len(events), activity=5000), "s", kept.mean())
```

`response.coincidences` finds pairs, for example for PET.

## Cosmic muons

```python
from geant4_python_application import cosmic

primaries, seconds = cosmic.muons(2000, sphere=45, seed=1)
with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
    energy = g4.Scoring.energy_deposit(app.run(primaries), "box")
print(np.count_nonzero(energy > 1000) / seconds, "muons per second")
```

Muons at sea level only. Their rate is known to 10 to 25 %.

## Things that move

```python
from geant4_python_application import motion


def turn(app, t):  # t in seconds
    app.detector.move("box", rotation=motion.rotation("z", 30 * t))


with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
    app.set_event_fields({"id"})
    app.generator.particle("gamma").position(26, 0, -40, "cm").direction(0, 0, 1)
    app.tallies.fluence("box", "box", "gamma")
    result = motion.run(app, turn, duration=6, frames=12, events=1200)
print(result.total["box"], [frame["box"].mean for frame in result.frames])
```

## Radioactive sources

Ions are primaries like any other. Geant4 does not let nuclei decay that live
longer than a year unless told so.

```python
import awkward as ak

with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
    app.set_decay_time_limit(None)
    events = app.run(ak.Array([{"particle": "Co60", "energy": 0.0}] * 100))
    print(app.decay_data("Mo99"))  # half-lives and daughters
```

A source that has grown old has daughters. This samples them by their
activities:

```python
from geant4_python_application import activation

year = 365.25 * 86400
with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
    data = app.decay_data("Ra226")
    activities = activation.chain_activities("Ra226", data, 30 * year, activity=1e4)
    primaries, seconds = activation.source(activities, data, 1000, seed=1)
    app.stop_decay_chains()
    events = app.run(primaries)  # what happens in this many seconds
```

## Activation and cooling

```python
gdml = g4.basic_gdml.replace("G4_WATER", "G4_Fe")
with g4.Application(gdml=gdml, physics="QGSP_BIC", seed=1) as app:
    app.add_physics("G4RadioactiveDecayPhysics")  # for the decay data
    app.set_event_fields({"id"})
    app.generator.particle("proton").energy(60, "MeV")
    app.generator.position(0, 0, -30, "cm").direction(0, 0, 1)
    app.tallies.nuclides("made", "box")
    app.run(5000)
    rates, errors = activation.production_rates(app.tallies["made"], beam=6.24e12)
    data = app.decay_data(rates)

schedule = [(8 * 3600, 1.0), (16 * 3600, 0.0)] * 5  # five days with 8 hours of beam
result = activation.inventory(
    rates, data, schedule, cooling_times=[0, 86400, 30 * 86400], relative_errors=errors
)
print(result.table())
```
