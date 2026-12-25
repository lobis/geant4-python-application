"""Cross sections, reactions and decays that Geant4 is asked for, and own cross sections."""

from __future__ import annotations

import math
import time
import warnings

import awkward as ak
import numpy as np
import pytest

import geant4_python_application as g4
from geant4_python_application import cross_sections

SLAB = """<gdml><define/><materials/><solids>
<box name="W" x="1000" y="1000" z="1000"/><box name="s" x="400" y="400" z="{t}"/>
<box name="d" x="400" y="400" z="10"/></solids><structure>
<volume name="slab_lv"><materialref ref="{material}"/><solidref ref="s"/></volume>
<volume name="det_lv"><materialref ref="G4_Galactic"/><solidref ref="d"/></volume>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/>
<physvol name="slab"><volumeref ref="slab_lv"/></physvol>
<physvol name="det"><volumeref ref="det_lv"/><position z="{z}"/></physvol>
</volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""


def slab(material, t=50.0, z=300.0):
    return SLAB.format(material=material, t=t, z=z)


def test_photons_agree_with_xcom():
    """Lead without coherent scattering, in cm2/g, from NIST XCOM."""
    energies = [100.0, 1000.0, 10_000.0]
    table = cross_sections.table("gamma", "Pb", energies)
    assert {"phot", "compt", "conv", "Rayl"} <= set(table)
    total = sum(v for k, v in table.items() if k != "photonNuclear")
    # mu/rho of NIST: 5.549, 0.07102 and 0.04972 with coherent scattering
    assert total * 0.602214 / 207.2 == pytest.approx(
        [5.549, 0.07102, 0.04972], rel=0.02
    )


def test_targets():
    assert cross_sections.parse_target("Co59") == (27, 59)
    assert cross_sections.parse_target("Co") == (27, 0)
    for wrong in ("co59", "Xx", "Co5", "Co5999", "", "59Co"):
        with pytest.raises(ValueError, match=r"is not an element|no isotope"):
            cross_sections.parse_target(wrong)
    with pytest.raises(ValueError, match="fixed"):
        cross_sections.table("gamma", "G4_WATER", [1.0], temperature=300)


def test_reactions_add_up():
    channels = cross_sections.reactions("gamma", "Co59", 16_500.0, samples=4000)
    total = cross_sections.table("gamma", "Co59", [16_500.0], physics="QGSP_BIC")
    assert sum(c.cross_section for c in channels) == pytest.approx(
        total["photonNuclear"][0]
    )
    one, error = cross_sections.cross_section(channels, neutron=1)
    # the giant resonance is known to peak at some 70 mb
    assert 0.04 < one < 0.1
    assert 0 < error < 0.05 * one
    assert "Co58" in str(channels[0])
    assert "neutron" in str(channels[0])
    for channel in channels:
        assert channel.process == "photonNuclear"
        assert (
            channel.products.get("proton", 0)
            + sum(
                n * {"Co": 27, "Fe": 26, "Mn": 25, "Cr": 24, "V5": 23}.get(name[:2], 0)
                for name, n in channel.products.items()
            )
            + 2 * channel.products.get("alpha", 0)
            + channel.products.get("deuteron", 0)
            + channel.products.get("triton", 0)
            + 2 * channel.products.get("He3", 0)
            == 27
        )
    with pytest.raises(ValueError, match="products must be"):
        cross_sections.cross_section(channels, neutrons=1)


@pytest.mark.parametrize("target", ["Co59", "Co"])
def test_own_cross_section(target):
    """Neutrons through cobalt that hardly does anything but what we say."""
    energies = [1e-3, 500.0, 1500.0, 1e4]
    with g4.Application(gdml=slab("G4_Co"), seed=4) as app:
        app.set_event_fields({"id"})
        app.generator.particle("neutron").energy(1000.0, "keV")
        app.generator.position(0, 0, -20, "cm").direction(0, 0, 1)
        app.set_cross_sections(
            {
                "particle": "neutron",
                "process": "neutronInelastic",
                "target": target,
                "energies": energies,
                "values": [0.0, 1.0, 3.0, 3.0],
            },
            {
                "particle": "neutron",
                "process": "nCapture",
                "target": target,
                "energies": [100.0, 1e4],
                "values": [4.0, 0.04],
                "interpolation": "log-log",
            },
            {"particle": "neutron", "process": "hadElastic", "factor": 0},
        )
        app.tallies.fluence("beam", "det", "neutron", edges=[999.99, 1000.01])
        app.run(20_000)
        result = app.tallies["beam"]
        table = app.cross_sections("neutron", "G4_Co", [750.0, 1000.0], per_atom=True)
        outside = app.cross_sections("neutron", "G4_Co", [5e4], per_atom=True)
        with pytest.raises(RuntimeError, match="before the application is initialized"):
            app.set_cross_sections()
    assert table["neutronInelastic"] == pytest.approx([1.5, 2.0])
    assert table["nCapture"] == pytest.approx([4 / 7.5, 0.4])
    assert table["hadElastic"] == pytest.approx([0, 0])
    assert 0.5 < outside["neutronInelastic"][0] < 2.5
    atoms = 8.9 * 0.602214 / 58.933  # per cm and barn
    expected = math.exp(-atoms * 2.4 * 5.0)
    assert result.mean[0] * 1600 == pytest.approx(
        expected, abs=4.5 * 1600 * result.error[0]
    )
    assert result.error[0] < 0.03 * result.mean[0]


def test_wrong_cross_sections():
    good = {
        "particle": "neutron",
        "process": "nCapture",
        "target": "Co59",
        "energies": [1.0, 2.0],
        "values": [1.0, 1.0],
    }
    with g4.Application(gdml=slab("G4_Co"), seed=1) as app:
        for change, match in (
            ({"energies": [2.0, 1.0]}, "ascending"),
            ({"values": [1.0, -1.0]}, "negative"),
            ({"values": [1.0]}, "one value"),
            ({"interpolation": "cubic"}, "interpolation"),
            ({"target": "nothing"}, "not an element"),
            ({"factor": 2.0}, "needs particle"),
            ({"wrong": 2.0}, "needs particle"),
        ):
            with pytest.raises(ValueError, match=match):
                app.set_cross_sections({**good, **change})
        app.set_cross_sections({**good, "process": "neutronCapture"})
        with pytest.raises(
            ValueError, match=r"With this physics list it has: .*nCapture"
        ):
            app.run(1)


def test_stopping_power_of_water():
    """PSTAR of NIST, in MeV cm2/g."""
    with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
        energies = [1e3, 1e4, 1e5]
        result = app.stopping_powers("proton", "G4_WATER", energies)
        assert result["electronic"] == pytest.approx([260.6, 45.64, 7.286], rel=0.015)
        with pytest.raises(ValueError, match="charged"):
            app.stopping_powers("gamma", "G4_WATER", energies)
        with pytest.raises(ValueError, match="no material"):
            app.cross_sections("gamma", "G4_Pb", energies)
        with pytest.raises(ValueError, match="Unknown particle"):
            app.cross_sections("nothing", "G4_WATER", energies)
        with pytest.raises(ValueError, match="positive"):
            app.cross_sections("gamma", "G4_WATER", [0.0])


def test_decay_data():
    day = 86400.0
    with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
        data = app.decay_data(["Mo99", "U238", "Cf252", "triton", "Np240"])
        prompt = app.decay_data("Mo99", shortest_half_life=1e5)
        with pytest.raises(ValueError, match="not a nuclide"):
            app.decay_data("gamma")
    for half_life, daughters in data.values():
        if math.isfinite(half_life):
            assert sum(daughters.values()) == pytest.approx(1)
        else:
            assert daughters == {}
        assert set(daughters) <= {*data, "fission"}
    # half-lives from ENSDF
    assert data["Mo99"][0] == pytest.approx(2.7475 * day, rel=2e-3)
    (isomer,) = (name for name in data if name.startswith("Tc99["))
    assert data["Mo99"][1][isomer] == pytest.approx(0.876, abs=0.01)
    assert data[isomer][0] == pytest.approx(6.007 * 3600, rel=2e-3)
    assert data["Cf252"][1]["fission"] == pytest.approx(0.0309, abs=2e-4)
    assert data["U238"][0] == pytest.approx(4.468e9 * 365.25 * day, rel=2e-3)
    # an isomer at an energy that is not known exactly
    (isomer,) = (name for name in data if name.startswith("Pa234["))
    assert data["Th234"][1][isomer] > 0.95
    assert data[isomer][0] == pytest.approx(1.159 * 60, rel=5e-3)
    assert data["triton"][0] == pytest.approx(12.32 * 365.25 * day, rel=2e-3)
    assert data["triton"][1] == {"He3": 1}
    assert "Np240" not in data["Np240"][1]
    # passing through the isomer
    assert set(prompt) == {"Mo99", "Tc99", "Ru99"}


def ions(*names):
    return ak.Array([{"particle": name, "energy": 0.0} for name in names])


def test_ions_that_live_long():
    fields = {"id", "track_particle", "track_creator_process"}
    with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
        app.set_event_fields(fields)
        with pytest.warns(UserWarning, match=r"Co60 live longer than a year"):
            events = app.run(ions(*["Co60"] * 20))
        assert ak.max(ak.num(events.track.particle)) < 5
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            app.run(ions("Mn56"))
            app.run(ak.Array([{"pdg": 22, "energy": 10.0}]))
            app.set_decay_time_limit(None)
            events = app.run(ions(*["Co60"] * 20))
        assert ak.all(ak.any(events.track.particle == "Ni60", axis=1))
    with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
        app.set_decay_time_limit(None)  # before the initialization
        app.set_event_fields(fields)
        events = app.run(ions(*["Cs137"] * 20))
        assert ak.all(ak.any(events.track.particle == "Ba137", axis=1))


def test_stopping_decay_chains():
    with g4.Application(gdml=g4.basic_gdml, seed=1) as app:
        app.set_event_fields({"id", "track_particle"})
        app.stop_decay_chains()
        particles = app.run(ions(*["Ra226"] * 20)).track.particle
        assert ak.all(ak.sum(particles == "alpha", axis=1) == 1)
        assert not ak.any(particles == "Rn222")
        app.stop_decay_chains(1e6)  # until Pb210
        particles = app.run(ions(*["Ra226"] * 20)).track.particle
        assert ak.sum(particles == "alpha") == 20 * 4
        app.stop_decay_chains(None)
        particles = app.run(ions(*["Ra226"] * 20)).track.particle
        assert ak.sum(particles == "alpha") == 20 * 5
        assert ak.all(ak.any(particles == "Pb206", axis=1))


@pytest.mark.parametrize("n_threads", [0, 2])
def test_times_weights_and_codes_of_primaries(n_threads):
    if n_threads and not g4.Application.multithreading_available():
        pytest.skip("no multithreading")
    with g4.Application(gdml=slab("G4_Galactic"), seed=1, n_threads=n_threads) as app:
        app.set_event_fields(
            {"id", "track_particle", "track_initial_time", "primaries"}
        )
        app.set_decay_time_limit(None)
        source = ak.Array(
            [
                {"pdg": 22, "energy": 5.0, "time": 2.0, "weight": 0.25},
                {"pdg": 1000020040, "energy": 7.0, "time": 1e6, "weight": 3.0},
                {"pdg": -11, "energy": 9.0, "time": 0.0, "weight": 1.0},
            ]
        )
        events = app.run(source)
        assert events.track.particle[:, 0].tolist() == ["gamma", "alpha", "e+"]
        assert events.track.initial_time[:, 0].tolist() == pytest.approx([2, 1e6, 0])
        assert events.track.weight[:, 0].tolist() == [0.25, 3, 1]
        assert events.primaries.energy[:, 0].tolist() == pytest.approx([5, 7, 9])
        nested = ak.Array({"primaries": [source.tolist(), source.tolist()[:1]]})
        events = app.run(nested)
        assert ak.num(events.primaries.energy).tolist() == [3, 1]
        assert sorted(events.track.weight[0].tolist())[:3] == [0.25, 1, 3]
        # nothing is left for the next run
        app.generator.particle("gamma")
        events = app.run(2)
        assert events.track.initial_time[:, 0].tolist() == [0, 0]
        assert events.track.weight[:, 0].tolist() == [1, 1]
        for wrong, match in (
            ({"particle": "nothing"}, "not found: nothing"),
            ({"pdg": 99999}, "PDG code 99999"),
            ({"pdg": 22, "particle": "gamma"}, "not both"),
            ({"weight": 0.0}, "positive"),
        ):
            with pytest.raises((RuntimeError, ValueError), match=match):
                app.run(ak.Array([wrong]))
        with pytest.raises(ValueError, match="at least one event"):
            app.run(0)
        with pytest.raises(ValueError, match="no primaries"):
            app.run(source[:0])
        assert len(app.run(source)) == 3


def test_many_primaries_are_fast():
    n = 100_000
    source = ak.zip(
        {
            "energy": np.full(n, 10.0),
            "position": ak.zip({c: np.zeros(n) for c in "xyz"}),
            "direction": ak.zip({"x": np.zeros(n), "y": np.zeros(n), "z": np.ones(n)}),
        },
        depth_limit=1,
    )
    with g4.Application(gdml=slab("G4_Galactic"), seed=1) as app:
        app.set_event_fields({"id"})
        app.generator.particle("geantino")
        app.run(1)
        start = time.perf_counter()
        app.run(n)
        plain = time.perf_counter() - start
        start = time.perf_counter()
        app.run(source)
        assert time.perf_counter() - start < 3 * plain + 1


@pytest.mark.parametrize(("z", "overlaps"), [(300.0, False), (20.0, True)])
def test_overlaps_are_found(z, overlaps):
    with g4.Application(gdml=slab("G4_WATER", z=z), seed=1) as app:
        app.initialize()
        assert app.detector.check_overlaps() is overlaps
