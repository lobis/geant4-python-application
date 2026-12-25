"""Continuous-energy neutron data for the native engine."""

from __future__ import annotations

import warnings

import numpy as np

from geant4_python_application.transport.data import DataLibrary
from geant4_python_application.transport.materials import Material, split_name

BOLTZMANN = 8.617333262e-5  # eV/K

_FISSION = (18, 19, 20, 21, 38)
# Libraries lack some rare isotopes, or have carbon as an element only. These stand
# in for them, as in OpenMC.
_SUBSTITUTES = {
    "C12": "C0",
    "C13": "C0",
    "O17": "O16",
    "O18": "O16",
    "Ta180": "Ta181",
    "W180": "W182",
}


def load_neutron_materials(
    engine, library: DataLibrary, materials: list[Material]
) -> list[list[str]]:
    """Set up neutron physics; returns the nuclide names of each material."""
    engine.set_neutron()
    nuclides: dict[tuple[str, str], int] = {}
    labels: dict[str, int] = {}
    tables: dict[tuple[str, str], tuple[int, list[str]]] = {}
    names = []
    for m in materials:
        composition = _available_nuclides(library, m)
        indices, distant = [], []
        for name in composition:
            with library.open("neutron", name) as file:
                group = file[name]
                key = name, _closest_temperature(group, m.temperature)
                if key not in nuclides:
                    label = labels.setdefault(name, len(labels))
                    nuclides[key] = _load_nuclide(engine, group, key[1], label)
                if abs(_temperature(group, key[1]) - m.temperature) > 50:
                    distant.append(f"{name} ({key[1]})")
            indices.append(nuclides[key])
        thermal = dict.fromkeys(composition, -1)
        for table in m.thermal:
            if ("thermal", table) not in library:
                known = sorted(n for kind, n in library.files if kind == "thermal")
                message = (
                    f"{m!r}: {library.path} has no thermal scattering table '{table}'; "
                    f"it has {', '.join(known) or 'none'}"
                )
                raise KeyError(message)
            with library.open("thermal", table) as file:
                group = file[table]
                key = table, _closest_temperature(group, m.temperature)
                if key not in tables:
                    index = _load_thermal(engine, group, key[1])
                    tables[key] = index, _strings(group.attrs["nuclides"])
                if abs(_temperature(group, key[1]) - m.temperature) > 50:
                    distant.append(f"{table} ({key[1]})")
            index, targets = tables[key]
            matched = [n for n in composition if n in targets]
            if not matched:
                message = f"{m!r} has none of the nuclides of {table}: {targets}"
                raise ValueError(message)
            for name in matched:
                if thermal[name] >= 0:
                    message = f"{m!r} has two thermal scattering tables for {name}"
                    raise ValueError(message)
                thermal[name] = index
        if distant:
            warnings.warn(
                f"{m!r} is at {m.temperature:g} K, but the closest data for "
                f"{', '.join(distant)} are more than 50 K away",
                stacklevel=2,
            )
        engine.add_neutron_material(
            indices, list(composition.values()), list(thermal.values())
        )
        names.append(list(composition))
    return names


def _available_nuclides(library: DataLibrary, material: Material) -> dict[str, float]:
    """Atom densities of the material by the nuclides of the library."""
    out: dict[str, float] = {}
    for name, density in material.nuclides().items():
        found = name
        if ("neutron", name) not in library:
            found = _SUBSTITUTES.get(name)
            # only carbon may replace a nuclide that was asked for by name
            explicit = name in material.atom_densities and split_name(name)[0] != "C"
            if found is None or explicit or ("neutron", found) not in library:
                message = (
                    f"{material!r}: {library.path} has no neutron data for {name}; "
                    "use another library or leave the nuclide out"
                )
                raise KeyError(message)
        out[found] = out.get(found, 0.0) + density
    return out


def _strings(values) -> list[str]:
    return [v.decode() if isinstance(v, bytes) else str(v) for v in values]


def _type(item) -> str:
    return _strings([item.attrs["type"]])[0]


def _temperature(group, name: str) -> float:
    return float(group["kTs"][name][()]) / BOLTZMANN


def _closest_temperature(group, temperature: float) -> str:
    # 0 K data, if any, are not meant for transport
    names = [n for n in group["kTs"] if n != "0K"]
    return min(names, key=lambda n: abs(_temperature(group, n) - temperature))


def _function(item) -> tuple:
    """(x, y, breakpoints, interpolation laws), without x for a polynomial."""
    kind = _type(item)
    if kind == "Polynomial":
        return [], item[:], [], []
    if kind != "Tabulated1D":
        message = f"unsupported function '{kind}' in {item.file.filename}"
        raise ValueError(message)
    x, y = item[:]
    return x, y, item.attrs["breakpoints"], item.attrs["interpolation"]


def _densities(data, first, linear, lines=None) -> tuple:
    """Probability densities stored back to back in rows (value, density, cdf)."""
    n = len(first)
    lines = [0] * n if lines is None else lines
    first = [*map(int, first), data.shape[1]]
    return first, lines, [int(i) != 1 for i in linear], data[0], data[1], data[2]


def _spectra(group, name: str) -> tuple[dict, np.ndarray]:
    """Outgoing energies tabulated at incident energies, and the raw table."""
    energy, out = group["energy"], group[name]
    laws = energy.attrs["interpolation"][1]
    table = out[:]
    law = {
        "energy": energy[:],
        "stepwise": len(laws) == 1 and laws[0] == 1,
        "out": _densities(
            table,
            out.attrs["offsets"],
            out.attrs["interpolation"],
            out.attrs["n_discrete_lines"],
        ),
    }
    return law, table


def _law(group) -> dict:
    """Energy and angle distribution of an emitted neutron."""
    kind = _type(group)
    if kind == "uncorrelated":
        law: dict = {"kind": "elastic"}
        if "energy" in group:
            energy = group["energy"]
            kind = _type(energy)
            if kind == "continuous":
                law = _spectra(energy, "distribution")[0]
            elif kind == "level":
                constants = (energy.attrs["threshold"], energy.attrs["mass_ratio"])
                law = {"constant": (*map(float, constants), 0, 0)}
            elif kind in ("maxwell", "evaporation", "watt"):
                theta = energy["a" if kind == "watt" else "theta"]
                law = {
                    "constant": (float(energy.attrs["u"]), 0, 0, 0),
                    "theta": _function(theta),
                }
                if kind == "watt":
                    law["b"] = _function(energy["b"])
            law["kind"] = kind
        if "angle" in group:
            mu = group["angle/mu"]
            law["angle_energy"] = group["angle/energy"][:]
            law["angle"] = _densities(
                mu[:], mu.attrs["offsets"], mu.attrs["interpolation"]
            )
    elif kind == "correlated":
        law, table = _spectra(group, "energy_out")
        law["cosines"] = _densities(group["mu"][:], table[4], table[3])
        law["stepwise"] = False
    elif kind == "kalbach-mann":
        law, table = _spectra(group, "distribution")
        law["r"], law["a"] = table[3], table[4]
        law["stepwise"] = False
    elif kind == "nbody":
        names = ("n_particles", "total_mass", "atomic_weight_ratio", "q_value")
        law = {"constant": tuple(float(group.attrs[n]) for n in names)}
    law.setdefault("kind", kind)
    if "applicability" in group:
        law["probability"] = _function(group["applicability"])
    return law


def _neutron_products(reaction) -> list[tuple]:
    """(yield, distributions) of every emitted neutron, the prompt ones first."""
    products = []
    names = [n for n in reaction if n.startswith("product_")]
    for name in sorted(names, key=lambda n: int(n[8:])):
        product = reaction[name]
        if _strings([product.attrs["particle"]]) != ["neutron"]:
            continue
        n = int(product.attrs["n_distribution"])
        laws = [_law(product[f"distribution_{i}"]) for i in range(n)]
        delayed = _strings([product.attrs["emission_mode"]]) == ["delayed"]
        products.append((delayed, (_function(product["yield"]), laws)))
    return [p for _, p in sorted(products, key=lambda p: p[0])]


def _load_nuclide(engine, group, temperature: str, label: int) -> int:
    energy = group["energy"][temperature][:]
    size = len(energy)
    sums = {k: np.zeros(size) for k in ("scatter", "capture", "fission")}
    elastic, heating = np.zeros(size), np.zeros(size)
    elastic_law: dict = {"kind": "elastic"}
    channels, full = [], {}

    def on_grid(reaction) -> tuple[int, np.ndarray]:
        xs = reaction[temperature]["xs"]
        values = xs[:]
        if reaction.attrs["mt"] != 301:  # heating may be negative on purpose
            values = np.maximum(values, 0.0)
        return int(np.ravel(xs.attrs["threshold_idx"])[0]), values

    for reaction in group["reactions"].values():
        mt = int(reaction.attrs["mt"])
        if temperature not in reaction:
            continue
        if mt == 301:
            start, xs = on_grid(reaction)
            heating[start : start + len(xs)] = xs
        full[mt] = reaction
        # sums of other reactions, gas production, heating and damage
        if reaction.attrs.get("redundant", 0) or 200 < mt < 600 or mt >= 900:
            continue
        start, xs = on_grid(reaction)
        products = _neutron_products(reaction)
        if mt == 2:
            elastic[start : start + len(xs)] = xs
            elastic_law = products[0][1][0]
        elif products:
            in_center = bool(reaction.attrs["center_of_mass"])
            channels.append((mt in _FISSION, in_center, start, xs, products))
        kind = "fission" if mt in _FISSION else "scatter" if products else "capture"
        sums[kind][start : start + len(xs)] += xs

    nu = _function(group["total_nu/yield"]) if "total_nu" in group else None
    index = engine.add_nuclide(
        label,
        float(group.attrs["atomic_weight_ratio"]),
        float(group["kTs"][temperature][()]),
        energy,
        sums["scatter"],
        sums["capture"],
        sums["fission"],
        elastic,
        heating,
        nu,
        elastic_law,
    )
    for channel in channels:
        engine.add_neutron_channel(index, *channel)

    if "urr" in group and temperature in group["urr"]:
        urr = group["urr"][temperature]
        inelastic = []
        flag = int(urr.attrs["inelastic"])
        if flag > 0:
            inelastic = np.zeros(size)
            start, xs = on_grid(full[flag])
            inelastic[start : start + len(xs)] = xs
        # rows: cumulative probability, total, elastic, fission, capture, heating
        table = urr["table"][:]
        engine.set_probability_tables(
            index,
            urr["energy"][:],
            table.shape[2],
            int(urr.attrs["interpolation"]) == 5,
            bool(urr.attrs["multiply_smooth"]),
            table[:, 0],
            table[:, 2],
            table[:, 3],
            table[:, 4],
            inelastic,
        )
    return index


def _load_thermal(engine, group, temperature: str) -> int:
    data = group[temperature]
    distribution = data["inelastic/distribution"]
    cross_section = _function(data["inelastic/xs"])
    table: dict = {}
    if _type(distribution) == "incoherent_inelastic_discrete":
        mu = distribution["mu_out"][:]
        table["energy"] = cross_section[0]
        table["energy_out"], table["mu"] = distribution["energy_out"][:], mu
        table["n_out"], table["n_mu"] = mu.shape[1:]
        table["skewed"] = bool(distribution["skewed"][()])
    else:
        law, rows = _spectra(distribution, "energy_out")
        offsets, mu = rows[4].astype(int), distribution["mu"][0]
        table["energy"], table["out"] = law["energy"], law["out"]
        table["n_mu"], table["mu"] = len(mu) // len(offsets), mu
        if np.any(np.diff([*offsets, len(mu)]) != table["n_mu"]):
            message = f"{group.name}: the number of discrete cosines varies"
            raise ValueError(message)
    if "elastic" in data:
        _add_thermal_elastic(
            table, data["elastic/xs"], data["elastic/distribution"], group.name
        )
    return engine.add_thermal_table(
        float(group.attrs["energy_max"]), cross_section, table
    )


def _add_thermal_elastic(table: dict, xs, distribution, name: str) -> None:
    kind = _type(xs)
    if kind == "Sum":  # coherent and incoherent
        for i in range(int(xs.attrs["n"])):
            _add_thermal_elastic(
                table, xs[f"func_{i + 1}"], distribution["incoherent"], name
            )
    elif kind == "CoherentElastic":
        table["edges"], table["factors"] = xs[:]
    elif kind == "IncoherentElastic":
        table["bound_xs"], table["debye_waller"] = map(float, xs[:])
    elif kind == "Tabulated1D" and "mu_out" in distribution:
        mu = distribution["mu_out"][:]
        table["incoherent"] = _function(xs)
        table["elastic_mu"], table["n_elastic_mu"] = mu, mu.shape[1]
    else:
        message = f"{name}: unsupported thermal elastic scattering '{kind}'"
        raise ValueError(message)
