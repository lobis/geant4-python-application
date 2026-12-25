"""Results that are added up during runs, and biasing by volume and process."""

from __future__ import annotations

import awkward as ak
import numpy as np
import pytest

import geant4_python_application as g4

# two slabs and a detector in a row along z; dimensions in mm
GDML = """<gdml><define/><materials/><solids>
<box name="W" x="1000" y="1000" z="1000"/>
<box name="slab" x="400" y="400" z="{t}"/>
<box name="det" x="400" y="400" z="{d}"/></solids><structure>
<volume name="slab1_lv"><materialref ref="{material}"/><solidref ref="slab"/></volume>
<volume name="slab2_lv"><materialref ref="{material}"/><solidref ref="slab"/></volume>
<volume name="det_lv"><materialref ref="{detector}"/><solidref ref="det"/></volume>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/>
<physvol name="slab1"><volumeref ref="slab1_lv"/><position z="{z1}"/></physvol>
<physvol name="slab2"><volumeref ref="slab2_lv"/><position z="{z2}"/></physvol>
<physvol name="det"><volumeref ref="det_lv"/><position z="200"/></physvol>
</volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""


def geometry(material="G4_Fe", t=30.0, detector="G4_Galactic", d=50.0):
    return GDML.format(
        material=material, t=t, detector=detector, d=d, z1=-t / 2, z2=t / 2
    )


def prepare(app, particle="gamma", energy=1000.0):
    app.set_event_fields({"id"})
    app.generator.particle(particle).energy(energy, "keV")
    app.generator.position(0, 0, -20, "cm").direction(0, 0, 1)


def near(a, b, sigmas=4.5):
    """Whether two results agree within their errors, which are not huge."""
    assert 0 < a.error < 0.1 * a.mean, a
    assert 0 < b.error < 0.1 * b.mean, b
    return abs(a.mean - b.mean) < sigmas * np.hypot(a.error, b.error)


@pytest.mark.parametrize("n_threads", [0, 3])
def test_fluence_of_a_beam_in_vacuum(n_threads):
    """A particle flies 5 cm through 40 x 40 x 5 cm3."""
    if n_threads and not g4.Application.multithreading_available():
        pytest.skip("no multithreading")
    with g4.Application(
        gdml=geometry("G4_Galactic"), seed=1, n_threads=n_threads
    ) as app:
        prepare(app)
        app.tallies.fluence("all", "det")
        app.tallies.fluence("bins", "det", "gamma", edges=[0, 500, 999, 1001, 5000])
        app.tallies.fluence("electrons", "det_lv", ["e-", "e+"])
        # energy to the power 2, exact with logarithmic interpolation
        response = ([10.0, 1e4], [1e2, 1e8])
        app.tallies.fluence("response", "det", response=response)
        app.tallies.fluence("outside", "det", response=([1.0, 999.0], [1.0, 1.0]))
        app.tallies.fluence("size", "det", volume_cm3=4000)
        app.run(50)
        result = app.tallies["all"]
        assert result.events == 50
        assert result.mean == pytest.approx(1 / 1600)
        assert result.error == pytest.approx(0, abs=1e-12)
        assert app.tallies["bins"].mean == pytest.approx([0, 0, 1 / 1600, 0])
        assert app.tallies["electrons"].mean == 0
        assert app.tallies["response"].mean == pytest.approx(1e6 / 1600)
        assert app.tallies["outside"].mean == 0
        assert app.tallies["size"].mean == pytest.approx(2 / 1600)
        both = result + app.tallies["all"]
        assert (both.events, both.mean) == (100, pytest.approx(1 / 1600))
        app.tallies.remove("all")
        app.run(10)
        assert app.tallies["bins"].events == 10
        with pytest.raises(KeyError):
            app.tallies["all"]


def test_weights_of_primaries_and_copies_of_volumes():
    gdml = """<gdml><define/><materials/><solids>
    <box name="W" x="1000" y="1000" z="1000"/><box name="m" x="100" y="100" z="100"/>
    <box name="c" x="100" y="100" z="20"/></solids><structure>
    <volume name="cell_lv"><materialref ref="G4_Galactic"/><solidref ref="c"/></volume>
    <volume name="mother_lv"><materialref ref="G4_Galactic"/><solidref ref="m"/>
    <physvol name="cell"><volumeref ref="cell_lv"/></physvol></volume>
    <volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/>
    <physvol name="m1"><volumeref ref="mother_lv"/><position z="-200"/></physvol>
    <physvol name="m2"><volumeref ref="mother_lv"/><position z="200"/></physvol>
    </volume></structure>
    <setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""
    with g4.Application(gdml=gdml, seed=1) as app:
        app.set_event_fields({"id"})
        app.tallies.fluence("cell", "cell")  # one object, two copies
        app.tallies.fluence("shell", "mother_lv")  # without the cells in them
        app.tallies.fluence("tree", "mother_lv", daughters=True)
        source = {
            "particle": "geantino",
            "energy": 1.0,
            "position": {"x": 0.0, "y": 0.0, "z": -40.0},
            "direction": {"x": 0.0, "y": 0.0, "z": 1.0},
        }
        app.run(ak.Array([{**source, "weight": w} for w in (0.5, 2.5)]))
        assert app.tallies["cell"].mean == pytest.approx(1.5 / 100)
        assert app.tallies["shell"].mean == pytest.approx(1.5 / 100)
        assert app.tallies["cell"].error == pytest.approx(1 / 100)
        # 20 cm of track in 2000 cm3, of both
        assert app.tallies["tree"].mean == pytest.approx(1.5 * 20 / 2000)
        app.tallies.fluence("one", "m1", daughters=True)
        with pytest.raises(ValueError, match="also of 'm2'"):
            app.run(1)


def test_wrong_tallies():
    with g4.Application(gdml=geometry(), seed=1) as app:
        prepare(app)
        for edges in ([1.0], [2.0, 1.0], [-1.0, 1.0], [0.0, np.nan]):
            with pytest.raises(ValueError, match="edges"):
                app.tallies.pulse_height("x", "det", edges)
        with pytest.raises(ValueError, match="response"):
            app.tallies.fluence("x", "det", response=([1, 2, 3], [1, 2]))
        with pytest.raises(ValueError, match="interpolation"):
            app.tallies.fluence("x", "det", interpolation="cubic")
        app.tallies.fluence("x", "nowhere")
        with pytest.raises(ValueError, match="no volume 'nowhere'"):
            app.run(1)
        app.tallies.remove("x")
        app.tallies.fluence("y", "det")
        with pytest.raises(RuntimeError, match="no result yet"):
            app.tallies["y"]
        app.run(2)
        assert app.tallies["y"].events == 2


def test_pulse_height_is_the_spectrum_of_the_events():
    """The same run, with a tally and from recorded steps."""
    with g4.Application(
        gdml=geometry("G4_Galactic", detector="G4_SODIUM_IODIDE"), seed=5
    ) as app:
        prepare(app, energy=662.0)
        app.set_event_fields({"id", "step_energy", "step_volume", "track_id"})
        edges = np.arange(0.0, 701.0, 20)
        app.tallies.pulse_height("spectrum", "det", edges)
        events = app.run(2000)
        energy = ak.to_numpy(events.energy_in_volume("det"))
        expected, _ = np.histogram(energy[energy > 0], edges)
        assert expected.sum() > 1000
        # sums in another order can round to the other side of an edge
        difference = app.tallies["spectrum"].mean * 2000 - expected
        assert np.abs(difference).sum() < 4


def test_importances_and_forced_collisions_keep_the_averages():
    """Photons and electrons behind 6 cm of iron; and electrons are what gammas make."""
    results, efficiency = {}, {}
    for biasing in ("none", "importances", "collisions"):
        with g4.Application(gdml=geometry(t=60.0), seed=11) as app:
            prepare(app)
            edges = [10, 511.5, 999, 1001]
            app.tallies.fluence("photons", "det", "gamma")
            app.tallies.fluence("bins", "det", "gamma", edges=edges)
            app.tallies.fluence("electrons", "slab2", "e-")
            if biasing == "importances":
                app.set_importances({"slab2": 8, "det": 64}, ["gamma", "e-"])
            if biasing == "collisions":
                app.set_process_biasing(
                    {"particle": "gamma", "process": "compt", "factor": 4},
                    {
                        "particle": "gamma",
                        "process": "phot",
                        "factor": 3,
                        "volumes": ["slab1", "slab2"],
                    },
                )
            n = {"none": 60_000, "importances": 8000, "collisions": 6000}[biasing]
            app.run(n)
            results[biasing] = {name: app.tallies[name] for name in app.tallies}
            r = results[biasing]["photons"]
            efficiency[biasing] = 1 / (n * (r.error / r.mean) ** 2)
    analog = results["none"]
    for biasing in ("importances", "collisions"):
        for name in ("photons", "electrons"):
            assert near(results[biasing][name], analog[name]), (biasing, name)
        a, b = results[biasing]["bins"], analog["bins"]
        z = (a.mean - b.mean) / np.hypot(a.error, b.error)
        assert np.all(np.abs(z) < 4.5)
    # unscattered photons, with the cross section that Geant4 uses
    assert efficiency["importances"] > 2.5 * efficiency["none"]


def test_transmission_with_biased_collisions_is_exponential():
    with g4.Application(gdml=geometry(t=20.0), seed=3) as app:
        prepare(app)
        everything = [
            {"particle": "gamma", "process": p, "factor": 5}
            for p in ("compt", "phot", "Rayl")
        ]
        app.set_process_biasing(*everything)
        app.tallies.fluence("direct", "det", "gamma", edges=[999.999, 1000.001])
        app.run(4000)
        result = app.tallies["direct"]
        mu = sum(app.cross_sections("gamma", "G4_Fe", [1000.0]).values())[0]
        expected = np.exp(-mu * 4.0) / 1600
        # Rayleigh scattering keeps the energy, mostly at small angles
        without = np.exp(-(mu - 0.026) * 4.0) / 1600
        assert expected - 4 * result.error[0] < result.mean[0] < 1.1 * without
        assert result.error[0] < 0.02 * result.mean[0]


@pytest.mark.parametrize("method", ["importances", "windows"])
def test_pulse_height_with_splitting(method):
    """Spectra behind a shield stay those of an analog simulation."""
    from geant4_python_application import transport as mc

    spectra = {}
    edges = [0, 200, 400, 600, 800, 990, 1010, 2100]
    for biased in (False, True):
        gdml = geometry(t=40.0, detector="G4_SODIUM_IODIDE")
        with g4.Application(gdml=gdml, seed=21) as app:
            prepare(app)
            app.tallies.pulse_height("spectrum", "det", edges)
            app.tallies.pulse_height("any", "det", [0, 1e4])
            if biased and method == "importances":
                app.set_importances({"slab2": 4, "det": 8})
            if biased and method == "windows":
                mesh = mc.Mesh((-20, -20, -10), (20, 20, 25), (1, 1, 35))
                bounds = np.full(mesh.shape, 0.5)
                bounds[..., :] = 0.4 * np.exp(-0.35 * np.clip(np.arange(35) - 6, 0, 8))
                app.set_weight_windows(mc.WeightWindows(mesh, bounds))
            app.run(6000 if biased else 50_000)
            spectra[biased] = {name: app.tallies[name] for name in app.tallies}
    assert near(spectra[True]["any"], spectra[False]["any"])
    a, b = spectra[True]["spectrum"], spectra[False]["spectrum"]
    assert a.mean[-1] <= 5 * b.error[-1] + b.mean[-1]  # no sums above the source energy
    z = (a.mean - b.mean)[:-1] / np.hypot(a.error, b.error)[:-1]
    assert np.all(np.abs(z) < 4.5), z
    # more information from each event
    ratio = b.error[5] ** 2 * 50_000 / (a.error[5] ** 2 * 6000)
    assert ratio > 1.5


def test_nuclides():
    """Activation of cobalt agrees with the cross section that Geant4 uses."""
    with g4.Application(
        gdml=geometry("G4_Galactic", detector="G4_Co", d=10.0),
        seed=2,
        physics="QGSP_BIC",
    ) as app:
        prepare(app, "gamma", 17_000.0)
        app.set_process_biasing(
            {"particle": "gamma", "process": "photonNuclear", "factor": 300}
        )
        app.tallies.nuclides("made", "det")
        # shorter than the detector, so that the beam hardly changes
        app.run(6000)
        result = app.tallies["made"]
        sigma = app.cross_sections("gamma", "G4_Co", [17_000.0])
        mu = sum(sigma.values())[0]
        reactions = sigma["photonNuclear"][0] * (1 - np.exp(-mu)) / mu
        channels = app.reactions("gamma", "G4_Co", 17_000.0, samples=5000)
        share = sum(c.cross_section for c in channels if "Co58" in c.products)
        share /= sum(c.cross_section for c in channels)
        assert 0.1 < share < 1
        expected = reactions * share
        assert result.mean["Co58"] == pytest.approx(
            expected, abs=4.5 * result.error["Co58"] + 0.05 * expected
        )
        assert result.error["Co58"] < 0.1 * result.mean["Co58"]


def test_wrong_biasing():
    with g4.Application(gdml=geometry(), seed=1) as app:
        prepare(app)
        with pytest.raises(ValueError, match="positive"):
            app.set_importances({"slab1": 0})
        with pytest.raises(ValueError, match="at least 1"):
            app.set_process_biasing(
                {"particle": "gamma", "process": "compt", "factor": 0.5}
            )
        with pytest.raises(ValueError, match="needs particle"):
            app.set_process_biasing({"particle": "gamma", "factor": 2})
        app.set_importances({"slab1": 2}, "gamma")
        app.run(1)
        app.set_importances({"slab1": 3}, "gamma")
        with pytest.raises(ValueError, match="no volume"):
            app.set_importances({"nowhere": 3}, "gamma")
        with pytest.raises(ValueError, match="cannot change"):
            app.set_importances({"slab1": 3}, "e-")
        with pytest.raises(RuntimeError, match="before the application is initialized"):
            app.set_process_biasing(
                {"particle": "gamma", "process": "compt", "factor": 2}
            )
        app.set_importances(None)
        app.run(1)
    with g4.Application(gdml=geometry(), seed=1) as app:
        app.set_process_biasing(
            {"particle": "gamma", "process": "nothing", "factor": 2}
        )
        with pytest.raises(
            ValueError, match=r"Possible with this physics list: .*compt"
        ):
            app.run(1)
