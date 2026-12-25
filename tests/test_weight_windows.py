"""Weight windows in Geant4 simulations."""

from __future__ import annotations

import math
import os

import numpy as np
import pytest

from geant4_python_application import transport as mc

g4 = pytest.importorskip("geant4_python_application")
if not hasattr(g4, "Application"):
    pytest.skip("built without Geant4", allow_module_level=True)
ak = pytest.importorskip("awkward")

SLAB = """<gdml><define/><materials/><solids>
<box name="W" x="600" y="600" z="600"/><box name="s" x="400" y="400" z="{t}"/>
<box name="d" x="100" y="100" z="50"/></solids><structure>
<volume name="sv"><materialref ref="{material}"/><solidref ref="s"/></volume>
<volume name="dv"><materialref ref="G4_SODIUM_IODIDE"/><solidref ref="d"/></volume>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/>
<physvol name="slab"><volumeref ref="sv"/></physvol>
<physvol name="detector"><volumeref ref="dv"/><position z="{z}"/></physvol>
</volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""

FIELDS = {
    "id",
    "track_particle",
    "track_creator_process",
    "step_energy",
    "step_volume",
    "step_volume_post",
}
MESH = mc.Mesh((-20, -20, -10), (20, 20, 20), (4, 4, 30))


def slab(material="G4_Fe", t=60):
    return SLAB.format(material=material, t=t, z=t / 2 + 100)


def prepare(app, particle="gamma", energy=1.0):
    app.set_event_fields(FIELDS)
    app.generator.particle(particle).energy(energy, "MeV")
    app.generator.position(0, 0, -20, "cm").direction(0, 0, 1)


def constant(bound, mesh=MESH, **kwargs):
    return mc.WeightWindows(mesh, np.full(mesh.shape, bound), **kwargs)


def test_weights_in_a_void():
    """Every copy flies on, so the weights that leave the world are known exactly."""
    with g4.Application(gdml=slab("G4_Galactic"), seed=2) as app:
        # half of the depth has a window that asks for 0.05 to 0.25
        bounds = np.zeros(MESH.shape)
        bounds[:, :, 15:] = 0.05
        app.set_weight_windows(mc.WeightWindows(MESH, bounds))
        prepare(app)
        app.set_event_fields(FIELDS | {"step_weight", "step_position"})
        app.generator.position(15, 15, -20, "cm")  # past the detector
        steps = app.run(5).track.step
    leaving = steps.volume_post == "OutOfWorld"
    assert ak.sum(ak.sum(leaving, axis=2), axis=1).tolist() == [4] * 5
    assert set(ak.flatten(steps.weight[leaving], axis=None).tolist()) == {0.25}
    # the split happens at the face of the mesh in the middle, at z = 5 cm
    whole = steps.weight == 1
    assert ak.max(steps.position.z[whole]) == pytest.approx(50, abs=1e-3)


def test_roulette_never_exceeds_the_weight_of_the_source():
    mesh = mc.Mesh((-20, -20, -10), (20, 20, 20), (1, 1, 2))
    bounds = np.array([0.02, 1e4]).reshape(mesh.shape)
    with g4.Application(gdml=slab("G4_Galactic"), seed=3) as app:
        app.set_weight_windows(mc.WeightWindows(mesh, bounds))
        prepare(app)
        app.set_event_fields(FIELDS | {"step_weight"})
        app.generator.position(15, 15, -20, "cm")
        steps = app.run(400).track.step
    leaving = steps.weight[steps.volume_post == "OutOfWorld"]
    weights = ak.to_numpy(ak.sum(ak.flatten(leaving, axis=-1), axis=1))
    assert set(np.round(ak.to_numpy(ak.flatten(leaving, axis=None)), 12)) == {1.0}
    error = weights.std() / math.sqrt(len(weights))
    assert 0 < error < 0.1
    assert abs(weights.mean() - 1) < 5 * error


@pytest.mark.parametrize(
    ("particle", "energy", "material", "t"),
    [("gamma", 1.0, "G4_Fe", 60), ("neutron", 2.0, "G4_WATER", 100)],
)
def test_windows_do_not_change_the_mean(particle, energy, material, t):
    """Random windows, which split and kill all the time but do not help."""
    rng = np.random.default_rng(1)
    edges = [0, energy * 3e5, energy * 1.1e6]
    windows = mc.WeightWindows(MESH, rng.uniform(0.05, 0.33, (2, *MESH.shape)), edges)
    means, errors = [], []
    with g4.Application(gdml=slab(material, t), seed=4) as app:
        app.set_weight_windows(windows, particle)
        prepare(app, particle, energy)
        app.initialize()
        if particle == "neutron":
            app.command("/physics_engine/neutron/timeLimit 10 s")
        for w, n in ((windows, 6000), (None, 20_000)):
            app.set_weight_windows(w, particle)
            app.set_event_fields(FIELDS | {"step_weight"})
            events = app.run(n)
            track, steps = events.track, events.track.step
            split = ak.any(track.creator_process == "weightWindow", axis=None)
            assert split == (w is not None)
            enters = (steps.volume != "detector") & (steps.volume_post == "detector")
            enters = enters & (track.particle == particle)
            entering = ak.sum(ak.flatten(steps.weight * enters, axis=-1), axis=1)
            scores = np.stack(
                [np.asarray(events.energy_in_volume("detector")), np.asarray(entering)]
            )
            means.append(scores.mean(axis=1))
            errors.append(scores.std(axis=1) / math.sqrt(n))
    spread = np.hypot(*errors)
    assert np.all(spread < 0.15 * means[1])
    assert np.all(np.abs(means[0] - means[1]) < 5 * spread)


def test_scoring_includes_the_weights():
    with g4.Application(gdml=slab(t=20), seed=5) as app:
        app.set_weight_windows(constant(0.02))
        prepare(app)
        app.set_event_fields(FIELDS | {"step_weight", "step_position"})
        events = app.run(200)
    steps = events.track.step
    inside = steps.volume == "detector"
    expected = ak.sum(
        ak.flatten((steps.energy * steps.weight)[inside], axis=-1), axis=1
    )
    assert ak.sum(expected) > 0
    assert ak.max(steps.weight[inside]) < 0.5
    for found in (
        events.energy_in_volume("detector"),
        g4.Scoring.energy_deposit(events, "detector"),
    ):
        assert ak.to_numpy(found) == pytest.approx(ak.to_numpy(expected))
    mesh, _ = g4.Scoring.energy_mesh(events, 3, volume="detector")
    assert mesh.sum() == pytest.approx(float(ak.sum(expected)))


def test_wrong_use():
    with g4.Application(gdml=slab(), seed=6) as app:
        app.set_weight_windows({"gamma": constant(0.1), "neutron": constant(0.2)})
        for wrong in (3, {"gamma": np.ones(3)}):
            with pytest.raises(TypeError, match="expected weight windows"):
                app.set_weight_windows(wrong)
        neutron = constant(0.1, particle="neutron")
        with pytest.raises(ValueError, match="made for neutrons"):
            app.set_weight_windows(neutron, "gamma")
        app.set_weight_windows({"gamma": None, "neutron": neutron})
        prepare(app)
        assert ak.all(app.run(20).track.step.weight == 1)  # photons have no windows
        app.set_weight_windows(None)
        assert len(app.run(3)) == 3
        with pytest.raises(ValueError, match="Only particles that had"):
            app.set_weight_windows(constant(0.1), "e-")
    with g4.Application(gdml=slab(), seed=6) as app:
        prepare(app)
        app.run(1)
        app.set_weight_windows(None)
        with pytest.raises(RuntimeError, match="before the first run"):
            app.set_weight_windows(constant(0.1))
    with g4.Application(gdml=slab(), seed=6) as app:
        app.command("/run/initialize")
        with pytest.raises(RuntimeError, match="before the first run"):
            app.set_weight_windows(constant(0.1))


def test_windows_for_electrons():
    """Splitting electrons keeps the energy that they leave behind a foil."""
    means = {}
    for bound in (None, 0.1):
        with g4.Application(gdml=slab("G4_Al", 1), seed=12) as app:
            if bound is not None:
                app.set_weight_windows(constant(bound), "e-")
            prepare(app, "e-", 1.0)
            app.set_event_fields({"id"})
            app.tallies.fluence("electrons", "detector", "e-")
            app.run(4000)
            means[bound] = app.tallies["electrons"]
    difference = means[0.1].mean - means[None].mean
    error = np.hypot(means[0.1].error, means[None].error)
    assert abs(difference) < 4.5 * error
    assert error < 0.05 * means[None].mean


def test_weights_are_recorded_whatever_the_fields():
    with g4.Application(gdml=slab("G4_Galactic"), seed=8) as app:
        app.set_weight_windows(constant(0.05))
        prepare(app)
        app.generator.position(15, 15, -20, "cm")
        app.set_event_fields({"id", "track_particle", "step_volume_post"})
        track = app.run(3).track
    leaving = track.step.weight[track.step.volume_post == "OutOfWorld"]
    assert ak.sum(ak.sum(leaving, axis=2), axis=1).tolist() == [1] * 3
    assert "weight" in track.fields


def test_split_limit_is_per_event():
    bounds = np.zeros(MESH.shape) + 0.01
    windows = mc.WeightWindows(MESH, bounds, upper_ratio=1.02, survival_ratio=1.01)
    windows.max_split = 200
    with g4.Application(gdml=slab("G4_Galactic"), seed=9) as app:
        app.set_weight_windows(windows)
        prepare(app)
        app.set_event_fields({"id", "track_particle"})
        app.generator.position(15, 15, -20, "cm")
        counts = [len(app.run(1).track.particle[0]) for _ in range(110)]
    assert set(counts) == {99}


@pytest.mark.parametrize("tilt", [0, -1.8369701987210297e-16, 1e-16, -1e-9])
def test_beam_along_a_face_of_the_mesh(tilt):
    with g4.Application(gdml=slab("G4_Galactic"), seed=10) as app:
        app.set_weight_windows(constant(0.05))
        prepare(app)
        app.set_event_fields({"id", "step_volume_post"})
        app.generator.position(10, 10, -20, "cm").direction(tilt, tilt, 1)
        steps = app.run(2).track.step
    assert ak.max(ak.num(steps.volume_post, axis=2)) < 50
    leaving = steps.weight[steps.volume_post == "OutOfWorld"]
    assert ak.sum(ak.sum(leaving, axis=2), axis=1).tolist() == [1] * 2


SCINTILLATOR = """<define>
<matrix name="R" coldim="2" values="1.5*eV 1.5 4*eV 1.5"/>
<matrix name="S" coldim="2" values="2*eV 1 3*eV 1"/>
<matrix name="Y" coldim="1" values="1000/MeV"/>
<matrix name="T" coldim="1" values="3*ns"/>
<matrix name="one" coldim="1" values="1"/></define>
<materials><element name="H" formula="H" Z="1"><atom value="1.008"/></element>
<element name="C" formula="C" Z="6"><atom value="12.011"/></element>
<material name="light" state="solid"><property name="RINDEX" ref="R"/>
<property name="SCINTILLATIONCOMPONENT1" ref="S"/>
<property name="SCINTILLATIONYIELD" ref="Y"/>
<property name="SCINTILLATIONTIMECONSTANT1" ref="T"/>
<property name="RESOLUTIONSCALE" ref="one"/>
<property name="SCINTILLATIONYIELD1" ref="one"/>
<D value="1.0" unit="g/cm3"/><fraction n="0.0774" ref="H"/>
<fraction n="0.9226" ref="C"/></material></materials>"""


def test_light_of_split_particles():
    """Optical physics has to see the weight before a split, even if it is added later."""
    gdml = slab("light").replace("<define/><materials/>", SCINTILLATOR)
    groups = [0, 6e4, 2e7]  # neutrons are split as soon as they have lost energy
    bounds = np.stack([np.full(MESH.shape, b) for b in (0.002, 0.3)])
    windows = mc.WeightWindows(MESH, bounds, groups)
    results = []
    with g4.Application(gdml=gdml, seed=11) as app:
        app.set_weight_windows(windows, "neutron")
        app.add_physics("G4OpticalPhysics")
        prepare(app, "neutron", 0.1)
        app.set_event_fields({"id", "track_creator_process", "track_weight"})
        for w, n in ((windows, 200), (None, 1000)):
            app.set_weight_windows(w, "neutron")
            track = app.run(n).track
            light = ak.sum(track.weight * (track.creator_process == "Scintillation"), 1)
            light = ak.to_numpy(light)
            results.append((light.mean(), light.std() / math.sqrt(n)))
    (a, ea), (b, eb) = results
    assert b > 20
    assert ea < 0.05 * a
    assert abs(a - b) < 5 * math.hypot(ea, eb)


def test_unweighted_use_is_refused():
    with g4.Application(gdml=slab(t=20), seed=12) as app:
        app.set_weight_windows(constant(0.02))
        prepare(app)
        app.set_event_fields(FIELDS | {"step_position", "step_time"})
        hits = app.run(100).hits("detector")
    hit = hits[int(ak.argmax(ak.num(hits.energy)))]
    with pytest.raises(ValueError, match="weight windows"):
        hit.electrons()


@pytest.mark.skipif(
    not os.environ.get("OPENMC_CROSS_SECTIONS"), reason="needs a nuclear data library"
)
def test_generated_windows_help_behind_a_shield():
    gdml = slab(t=180)
    geometry = mc.read_gdml(gdml)
    flux = mc.Tally.cell(geometry.cell("detector"))
    source = mc.Source.point((0, 0, -20), direction=(0, 0, 1), energy=1e6)
    simulation = mc.Simulation(geometry.cells, source, tallies=[flux])
    windows = simulation.optimize(flux, MESH, histories=4000)
    results = []
    with g4.Application(gdml=gdml, seed=7) as app:
        app.set_weight_windows(windows)
        prepare(app)
        for w, n in ((windows, 3000), (None, 30_000)):
            app.set_weight_windows(w)
            x = np.asarray(app.run(n).energy_in_volume("detector"))
            results.append((x.mean(), x.std() / math.sqrt(n), x.var() / x.mean() ** 2))
    (a, ea, per_event), (b, eb, per_plain_event) = results
    assert abs(a - b) < 5 * math.hypot(ea, eb)
    assert per_event < per_plain_event / 10
