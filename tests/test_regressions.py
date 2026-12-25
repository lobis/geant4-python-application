"""Mistakes that a review found; each test is a case where a result was wrong."""

from __future__ import annotations

import warnings

import awkward as ak
import numpy as np
import pytest

import geant4_python_application as g4
from geant4_python_application import cad, cosmic, motion, sources

BOX = """<gdml><define/><materials/><solids>
<box name="W" x="1000" y="1000" z="1000"/><box name="s" x="400" y="400" z="{t}"/></solids>
<structure><volume name="slab_lv"><materialref ref="{material}"/><solidref ref="s"/></volume>
<volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/>
<physvol name="slab"><volumeref ref="slab_lv"/></physvol></volume></structure>
<setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""


def box(material="G4_Galactic", t=20.0):
    return BOX.format(material=material, t=t)


def one(**values):
    record = {
        "particle": "gamma",
        "energy": 100.0,
        "position": {"x": 0.0, "y": 0.0, "z": -20.0},
        "direction": {"x": 0.0, "y": 0.0, "z": 1.0},
        **values,
    }
    return ak.Array([record])


@pytest.mark.parametrize("n_threads", [0, 2])
def test_arrays_leave_the_generator_alone(n_threads):
    if n_threads and not g4.Application.multithreading_available():
        pytest.skip("no multithreading")
    with g4.Application(gdml=box(), seed=1, n_threads=n_threads) as app:
        app.set_event_fields({"id", "primaries"})
        app.generator.particle("gamma").energy(1, "MeV").position(0, 0, -30, "cm")
        app.generator.direction(0, 0, 1)
        electrons = ak.concatenate(
            [one(particle="e-", energy=50.0 + i, time=3.0) for i in range(8)]
        )
        app.run(electrons)
        after = app.run(np.int64(6)).primaries
        assert ak.all(after.particle == "gamma")
        assert ak.all(after.energy == 1000)
        assert ak.all(after.position.z == -300)
        only = app.run(ak.Array([{"direction": {"x": 1.0, "y": 0.0, "z": 0.0}}] * 4))
        assert ak.all(only.primaries.particle == "gamma")
        assert ak.all(only.primaries.energy == 1000)
        with pytest.raises(ValueError, match="unknown field.*energies"):
            app.run(ak.Array([{"particle": "gamma", "energies": 1.0}]))
        app.generator.use_gps()
        with pytest.raises(ValueError, match="particle gun"):
            app.run(electrons)


def test_one_seed_does_not_link_times_and_directions():
    n = 20_000
    direction, weight = sources.isotropic_towards(n, (0, 0, 0), (0, 0, 10), 1, seed=1)
    primaries = ak.zip({"direction": direction, "weight": weight}, depth_limit=1)
    time = ak.to_numpy(sources.add_times(primaries, 100, seed=1).time)
    aimed = ak.to_numpy(direction.z) > 0.99
    assert np.mean(time[~aimed] > 90) == pytest.approx(0.1, abs=0.02)
    muons, _ = cosmic.muons(2000, sphere=10, seed=1)
    time = ak.to_numpy(sources.add_times(muons, 100, seed=1).time)
    energy = np.log(ak.to_numpy(muons.energy))
    assert abs(np.corrcoef(time, energy)[0, 1]) < 0.1


def test_columns_that_could_mislead(tmp_path):
    columns = {"px": [0.0], "py": [0.0], "pz": [344.6]}
    columns["E"] = [1000.0]
    with pytest.warns(UserWarning, match="kinetic energy"):
        sources.from_columns(columns)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sources.from_columns({"px": [0], "py": [0], "pz": [3], "Ekin": [5]})
    with pytest.warns(UserWarning, match="'T' can be"):
        p = sources.from_columns({"T": [5.0], "x": [0], "y": [0], "z": [0]})
    assert "time" not in p.fields
    # events survive a round trip through MCPL
    particle = {
        "pdg": 22,
        "position": {"x": 0.0, "y": 0.0, "z": 0.0},
        "direction": {"x": 0.0, "y": 0.0, "z": 1.0},
    }
    both = [{**particle, "energy": 1.0}, {**particle, "energy": 2.0}]
    events = ak.Array(
        {"event": [0, 1], "primaries": [both, [{**particle, "energy": 3.0}]]}
    )
    path = sources.write(tmp_path / "a.mcpl", events)
    assert ak.num(sources.read(path).primaries).tolist() == [2, 1]


def test_cross_sections_of_high_precision_lists():
    """Thermal cross sections of the evaluations, and fast neutrons react."""
    table = g4.cross_sections.table(
        "neutron", "Au197", [2.53e-5], physics="QGSP_BIC_HP"
    )
    assert table["nCaptureHP"][0] == pytest.approx(98.7, rel=0.03)
    table = g4.cross_sections.table("neutron", "B10", [2.53e-5], physics="QGSP_BIC_HP")
    assert table["neutronInelastic"][0] == pytest.approx(3840, rel=0.03)
    table = g4.cross_sections.table("neutron", "Al27", [14e3], physics="QGSP_BIC_HP")
    assert 0.5 < table["neutronInelastic"][0] < 1.5


def test_reactions_after_a_run_and_of_ions():
    world = box("G4_Pb", 400.0)
    with g4.Application(gdml=world, physics="QGSP_BIC", seed=1) as app:
        app.set_event_fields({"id"})
        before = app.reactions("proton", "G4_Pb", 1e5, samples=1000)
        app.generator.particle("proton").energy(300, "MeV").position(0, 0, -30, "cm")
        app.run(300)
        after = app.reactions("proton", "G4_Pb", 1e5, samples=1000)
    alone = [
        sum(c.cross_section for c in x if c.products == {"proton": 1})
        / sum(c.cross_section for c in x)
        for x in (before, after)
    ]
    assert alone[0] < 0.2
    assert alone[1] < 0.2
    assert g4.cross_sections.reactions("C12", "Al27", 1.2e6, samples=50)


def table(particle, target, value, **more):
    return {
        "particle": particle,
        "process": "ionInelastic",
        "target": target,
        "energies": [1e3, 1e7],
        "values": [value, value],
        **more,
    }


def test_cross_sections_of_one_ion_and_one_isotope():
    with g4.Application(gdml=box("G4_AIR"), seed=1) as app:
        app.set_cross_sections(table("C12", "N", 9.0))
        app.set_event_fields({"id"})
        app.run(1)
        carbon, oxygen = (
            app.cross_sections(ion, "G4_AIR", [1.2e6], per_atom=True)["ionInelastic"]
            for ion in ("C12", "O16")
        )
    assert carbon[0] > 5
    assert oxygen[0] < 2
    boron = {
        "particle": "neutron",
        "process": "neutronInelastic",
        "target": "B10",
        "energies": [1e-6, 1.0],
        "values": [1.0, 1.0],
    }
    for change, match in (
        (boron, "missing: 11"),
        ({"particle": "C12", "process": "ionInelastic", "factor": 2}, "GenericIon"),
    ):
        with g4.Application(gdml=box("G4_B"), physics="QGSP_BIC_HP", seed=1) as app:
            app.set_cross_sections(change)
            with pytest.raises(ValueError, match=match):
                app.run(1)
            # it cannot be used any more, and says why
            with pytest.raises(RuntimeError, match="could not be initialized"):
                app.run(1)


def test_a_narrow_resonance_happens_for_protons():
    """Steps must be short enough to see 200 keV of a 100 b resonance."""
    energies = np.linspace(11e3, 13e3, 81)
    values = 100 * np.exp(-0.5 * ((energies - 12e3) / 200) ** 2)
    with g4.Application(gdml=box("G4_Al", 20.0), physics="QGSP_BIC", seed=2) as app:
        app.set_cross_sections(
            {
                "particle": "proton",
                "process": "protonInelastic",
                "target": "Al",
                "energies": energies,
                "values": values,
            }
        )
        app.set_event_fields({"id"})
        app.tallies.nuclides("made", "slab")
        app.generator.particle("proton").energy(20, "MeV").position(0, 0, -30, "cm")
        app.generator.direction(0, 0, 1)
        app.run(2000)
        made = sum(app.tallies["made"].mean.values())
        stopping = app.stopping_powers("proton", "G4_Al", energies)["total"] * 2.699
        atoms = 2.699 * 0.602214 / 26.98  # per cm and barn
        expected = 1 - np.exp(-np.sum(values * atoms / stopping) * 25e-3)
    assert made > 0.6 * expected


def test_stopping_powers_of_ions_are_those_of_a_run():
    with g4.Application(gdml=box("G4_Al", 0.002), seed=1) as app:
        app.set_event_fields({"id", "step_energy", "step_volume"})
        events = app.run(ak.concatenate([one(particle="C12", energy=120e3)] * 200))
        power = app.stopping_powers("C12", "G4_Al", [120e3])["total"][0]
    lost = ak.mean(events.energy_in_volume("slab"))  # keV in 2 um
    assert lost == pytest.approx(power * 2.699 * 2e-4 * 1e3, rel=0.04)


def test_isomers_and_their_names():
    with g4.Application(gdml=box(), seed=1) as app:
        app.set_event_fields({"id", "track_initial_time", "track_parent_id"})
        data = app.decay_data("Ag110[118.7]")
        assert data["Ag110[118.7]"][1].keys() <= {"Ag110", "Ag110[1.11200]"}
        app.set_decay_time_limit(None)
        app.stop_decay_chains(1.0)
        events = app.run(ak.concatenate([one(particle="Tc99[142.7]", energy=0.0)] * 50))
        times = ak.flatten(events.track.initial_time[events.track.parent_id > 0])
        assert np.median(ak.to_numpy(times)) > 1e9  # 6 hours, in us
        for wrong in ("Ta180[75.3]", "Co60[..]", "Co60[1.2.3]"):
            with pytest.raises(RuntimeError, match="not found"):
                app.run(one(particle=wrong, energy=0.0))
        assert len(app.run(one())) == 1
    with g4.Application(gdml=box(), physics="FTFP_BERT", seed=1) as app:
        app.set_event_fields({"id"})
        with pytest.warns(UserWarning, match="no radioactive decay"):
            app.run(one(particle="Co60", energy=0.0))
        with pytest.raises(RuntimeError, match="G4RadioactiveDecayPhysics"):
            app.set_decay_time_limit(None)


def test_biased_collisions_count_and_name_right():
    with g4.Application(gdml=box("G4_C", 50.0), seed=1) as app:
        app.set_process_biasing(
            {"particle": "neutron", "process": "hadElastic", "factor": 5}
        )
        app.set_event_fields({"id", "step_process"})
        app.tallies.nuclides("made", "slab")
        app.generator.particle("neutron").energy(1, "MeV").position(0, 0, -30, "cm")
        app.generator.direction(0, 0, 1)
        events = app.run(400)
        assert app.tallies["made"].mean == {}
        names = set(ak.flatten(events.track.step.process, axis=None).tolist())
    assert "hadElastic" in names
    assert "hadElastichadElastic" not in names
    with g4.Application(gdml=box("G4_WATER"), seed=1) as app:
        app.add_physics("G4OpticalPhysics")
        app.set_process_biasing({"particle": "e-", "process": "Cerenkov", "factor": 2})
        with pytest.raises(ValueError, match="Possible with this physics list"):
            app.run(1)


def test_bias_of_one_process_does_not_stop_the_next():
    with g4.Application(gdml=box("G4_W", 10.0), physics="FTFP_BERT", seed=3) as app:
        app.set_process_biasing(
            {"particle": "e-", "process": "eBrem", "factor": 50},
            {"particle": "gamma", "process": "photonNuclear", "factor": 100},
        )
        app.set_event_fields({"id", "track_creator_process", "track_weight"})
        app.generator.particle("e-").energy(30, "MeV").position(0, 0, -30, "cm")
        app.generator.direction(0, 0, 1)
        track = app.run(100).track
    weights = ak.flatten(track.weight[track.creator_process == "photonNuclear"])
    assert len(weights) > 10
    assert ak.max(weights) == pytest.approx(1 / 50 / 100)


def test_commands_can_start_runs():
    with g4.Application(gdml=box("G4_Fe"), seed=1) as app:
        app.set_importances({"slab": 2})
        app.tallies.fluence("all", "slab")
        app.set_event_fields({"id"})
        app.initialize()
        app.command("/run/beamOn 3")
        assert len(app.run(2)) == 2


def test_a_proton_spectrum_follows_the_stopping_power():
    edges = np.arange(40e3, 101e3, 2e3)
    with g4.Application(gdml=box("G4_WATER", 200.0), seed=1) as app:
        app.set_event_fields({"id"})
        app.tallies.fluence("p", "slab", "proton", edges=edges)
        app.generator.particle("proton").energy(100, "MeV").position(0, 0, -25, "cm")
        app.generator.direction(0, 0, 1)
        app.run(500)
        power = app.stopping_powers("proton", "G4_WATER", edges[:-1] + 1e3)["total"]
        volume = 40 * 40 * 20.0
        expected = 2.0 / power / volume
        ratio = app.tallies["p"].mean[:-2] / expected[:-2]
    # only nuclear reactions take protons out, some percent over 20 cm
    assert np.all(ratio > 0.8)
    assert np.all(ratio < 1.1)


def test_tallies_that_cannot_be_right_say_so():
    with g4.Application(gdml=box("G4_Fe"), seed=1) as app:
        app.set_event_fields({"id"})
        app.tallies.fluence("a", "slab", response=([0, 1000, 2000], [1.0, 2.0, 3.0]))
        app.generator.particle("gamma").energy(1, "MeV").position(0, 0, -30, "cm")
        app.generator.direction(0, 0, 1)
        app.run(50)
        assert app.tallies["a"].mean > 0
        app.tallies.pulse_height("a", "slab", [0, 500, 2000])
        with pytest.raises(RuntimeError, match="no result yet"):
            app.tallies["a"]
        two = ak.Array(
            {"primaries": [[{"weight": 1.0}, {"weight": 100.0}]]},
        )
        with pytest.raises(ValueError, match="same weight"):
            app.run(two)
    param = """<gdml><define/><materials/><solids>
    <box name="W" x="1000" y="1000" z="1000"/><tube name="r" rmax="100" z="100" deltaphi="360" aunit="deg"/>
    <tube name="c" rmax="10" z="100" deltaphi="360" aunit="deg"/></solids><structure>
    <volume name="ring_lv"><materialref ref="G4_Galactic"/><solidref ref="c"/></volume>
    <volume name="tube_lv"><materialref ref="G4_Galactic"/><solidref ref="r"/>
    <replicavol number="10"><volumeref ref="ring_lv"/><replicate_along_axis>
    <direction rho="1"/><width value="10" unit="mm"/><offset value="0" unit="mm"/>
    </replicate_along_axis></replicavol></volume>
    <volume name="World"><materialref ref="G4_Galactic"/><solidref ref="W"/>
    <physvol name="tube"><volumeref ref="tube_lv"/></physvol></volume></structure>
    <setup name="Default" version="1.0"><world ref="World"/></setup></gdml>"""
    with g4.Application(gdml=param, seed=1) as app:
        app.set_event_fields({"id"})
        app.tallies.fluence("ring", "ring_lv")
        app.generator.particle("geantino").position(0, 0, -30, "cm")
        with pytest.raises(ValueError, match="volume_cm3"):
            app.run(1)


def test_a_wrong_volume_of_importances_keeps_failing():
    with g4.Application(gdml=box("G4_Fe"), seed=1) as app:
        app.set_importances({"slab": 2, "typo": 3})
        app.set_event_fields({"id"})
        with pytest.raises(ValueError, match="no volume 'typo'"):
            app.run(1)
        with pytest.raises(RuntimeError, match="could not be initialized.*typo"):
            app.run(1)


def test_a_move_that_overlaps_is_undone():
    two = box("G4_WATER").replace(
        "</physvol></volume>",
        '</physvol><physvol name="other"><volumeref ref="slab_lv"/>'
        '<position z="300"/></physvol></volume>',
    )
    with g4.Application(gdml=two, seed=1) as app:
        app.set_event_fields({"id"})
        with pytest.raises(RuntimeError, match="overlaps"):
            app.detector.move("other", (0, 0, 1))
        assert app.detector.placement("other")[0] == pytest.approx([0, 0, 30])
        result = motion.run(
            app,
            lambda app, t: app.generator.position(0, 0, -t, "cm"),
            duration=2,
            frames=2,
            events=4,
        )
        assert len(result.times) == 2


def cube(size, x=0.0):
    vertices, faces = cad.cube_mesh(size)
    return np.asarray(vertices) + [x, 0, 0], np.asarray(faces)


def joined(*meshes):
    vertices, faces, n = [], [], 0
    for v, f in meshes:
        vertices.append(v)
        faces.append(f + n)
        n += len(v)
    return np.concatenate(vertices), np.concatenate(faces)


def test_bodies_that_touch_over_a_face_are_refused():
    vertices, faces = cube(10)
    # mirrored in y, so that the shared face is cut along the other diagonal
    mirrored = (vertices * [1, -1, 1] + [10, 0, 0], faces[:, ::-1])
    for other in (cube(4, 7.0), mirrored):
        part = cad.Part("two", *joined(cube(10), other))
        assert any("touch over a face" in p for p in cad.check_mesh(part).problems)
    assert not cad.check_mesh(cad.Part("apart", *joined(cube(10), cube(4, 9)))).problems


def test_removing_a_facet_without_area_keeps_the_surface_closed():
    vertices, faces = cube(10)
    vertices = np.vstack([vertices, [0.0, -5.0, -5.0]])  # middle of an edge
    faces = faces.tolist()
    # the bottom facet on that edge in two, stitched with a facet without area
    k = next(i for i, f in enumerate(faces) if {0, 1} <= set(f) and 2 in f)
    a, b, c = faces[k]
    while {a, b} != {0, 1}:
        a, b, c = b, c, a
    faces[k : k + 1] = [(a, 8, c), (8, b, c)]
    side = next(i for i, f in enumerate(faces) if {0, 1} <= set(f) and 8 not in f)
    faces.append(
        (a, b, 8) if (b, a) in zip(faces[side], faces[side][1:]) else (b, a, 8)
    )
    part = cad.Part("stitched", vertices, np.array(faces))
    repaired = cad.repair_mesh(part)
    assert not cad.check_mesh(repaired).problems
    assert cad.check_mesh(repaired).volume == pytest.approx(1000)


def test_byte_order_marks(tmp_path):
    text = "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 3 2\nf 1 2 4\nf 1 4 3\nf 2 3 4\n"
    path = tmp_path / "bom.obj"
    path.write_bytes(b"\xef\xbb\xbf" + text.encode())
    assert cad.check_mesh(cad.read_mesh(path)[0]).volume == pytest.approx(1 / 6)
