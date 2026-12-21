# SPDX-License-Identifier: Apache-2.0
r"""Prepare a fresh, labelled-inlet ESF case from a gas phase and an existing mesh.

Example (run from the source tree):
  python3 tools/gas_fields.py input output --mechanism h2o2.yaml --phase ohmech \
    --closure N2 --basis mole --fuel H2=1 --combustible H2 --patch 3 \
    --minimum-kmol-per-kg 0 --transport-file tests/fixtures/momentum-correction/thermophysics.d

Repeat --patch for several inlets with the same feed. The prescribed mass flow
and inlet temperature are retained. This does not hold equivalence ratio fixed.
Only explicitly referenced mesh inputs are copied. No solution is transferred.
"""
import argparse
import json
import math
from pathlib import Path
import re
import shutil
import tempfile

import cantera as ct

from gas_cache import dependencies, digest, locate
from gas_case import stream, unique


def table(path):
    """Read native inversion controls and name-indexed transport parameters."""
    words = iter(re.sub(r"#[^\n]*", "", path.read_text(encoding="utf-8")).split())

    def take(key, count):
        if next(words, None) != key:
            raise ValueError(f"{path}: expected {key}")
        return [next(words, "") for _ in range(count)]

    header = []
    for key, count in (("HUNDUN_THERMOPHYSICS_V1", 0), ("temperature_bounds", 2),
                       ("temperature_inversion", 2), ("closed_mass_newton", 3)):
        header.append(" ".join([key, *take(key, count)]))
    rows = {}
    for _ in range(int(take("species_count", 1)[0])):
        name = take("species", 1)[0]
        if name in rows:
            raise ValueError(f"{path}: duplicate {name}")
        take("molecular_weight", 1)
        take("temperature_switch", 1)
        take("nasa7_low", 7)
        take("nasa7_high", 7)
        law = next(words, "")
        if re.fullmatch(r"transport_[A-Za-z]+_perry", law):
            law = "transport_perry"
        sizes = {"transport_perry": 2, "transport_constant": 2, "transport_sutherland": 4}
        if law not in sizes:
            raise ValueError(f"{path}: unsupported gas transport {law} for {name}")
        params = [float(next(words, "")) for _ in range(sizes[law])]
        if any(not math.isfinite(x) or x < 0 or (x == 0 and i != 2) for i, x in enumerate(params)):
            raise ValueError(f"{path}: invalid transport constants for {name}")
        rows[name] = " ".join([law, *map(repr, params)])
        take("end_species", 0)
    take("end", 0)
    if next(words, None) is not None:
        raise ValueError(f"{path}: unexpected input after end")
    return header, rows


def continuous_phase(gas, source, join):
    """Keep the input immutable. Resolve only explicit NASA7 high-branch joins."""
    changes = {}
    for sp in gas.species():
        if not isinstance(sp.thermo, ct.NasaPoly2):
            raise ValueError(f"{sp.name}: need NASA7")
        t, *coeff = map(float, sp.thermo.coeffs)
        high, low = coeff[:7], coeff[7:]

        def properties(a):
            return (sum(a[i]*t**i for i in range(5)),
                    sum(a[i]*t**i/(i+1) for i in range(5)) + a[5]/t,
                    a[0]*math.log(t) + sum(a[i]*t**i/i for i in range(1, 5)) + a[6])

        left, right = properties(low), properties(high)
        gaps = [abs(a-b)/max(1., abs(a), abs(b)) for a, b in zip(left, right)]
        if max(gaps[:2]) <= 1.e-6:
            continue
        if max(gaps) > 1.e-4:
            raise ValueError(f"{sp.name}: large thermodynamic gap, review original mechanism")
        revised = high.copy()
        revised[0] += left[0]-right[0]
        _, h, entropy = properties(revised)
        revised[5] += t*(left[1]-h)
        revised[6] += left[2]-entropy
        changes[sp.name] = dict(split_K=t, old_high=high, new_high=revised,
                                relative_gap_cp_h_s=gaps)
    if not changes:
        return gas, source, changes
    if not join:
        raise ValueError(f"NASA7 discontinuity for {list(changes)}. Review source or explicitly "
                         "select --join-nasa7 to create a derived phase")
    # Replace the specific scalar tokens. Other bytes (including the full
    # kinetic scheme, NO spelling, units and timestamps) remain unchanged.
    import yaml
    text = source.decode("utf-8")
    doc = yaml.compose(text, Loader=yaml.BaseLoader)
    def mapping(node):
        return {k.value: v for k, v in node.value}
    edits = []
    for sp in mapping(doc)["species"].value:
        block = mapping(sp)
        name = block["name"].value
        if name not in changes:
            continue
        data = mapping(block["thermo"])["data"].value
        if len(data)!=2 or len(data[1].value)!=7:
            raise ValueError(f"{name}: need two local NASA7 coefficient rows")
        for i in (0, 5, 6):
            node = data[1].value[i]
            if float(node.value) != changes[name]["old_high"][i]:
                raise ValueError(f"{name}: inconsistent YAML coefficient")
            edits.append((node.start_mark.index, node.end_mark.index, repr(changes[name]["new_high"][i])))
    for begin, end, value in sorted(edits, reverse=True):
        text = text[:begin]+value+text[end:]
    phase = ct.Solution(yaml=text, name=gas.name, transport_model=None)
    if phase.species_names != gas.species_names or phase.reaction_equations()!=gas.reaction_equations():
        raise ValueError("derived phase identity mismatch")
    for n, record in changes.items():
        if list(phase.species(n).thermo.coeffs[1:8]) != record["new_high"]:
            raise ValueError(f"{n}: unsupported NASA7 source layout")
    phase.case_sensitive_species_names = True
    return phase, text.encode(), changes


def thermo(gas, header, rows):
    missing = set(gas.species_names) - rows.keys()
    if missing:
        raise ValueError(f"missing transport for {sorted(missing)}, supply --transport-file")
    laws = {rows[name].split()[0] for name in gas.species_names}
    if "transport_perry" in laws and len(laws) > 1:
        raise ValueError("Perry and non-Perry laws cannot be mixed in one phase")
    bounds = list(map(float, header[1].split()[1:]))
    lines = [*header, f"species_count {gas.n_species}"]
    outside = []
    for species, weight in zip(gas.species(), gas.molecular_weights):
        name, fit = species.name, species.thermo
        if len(name) > 255 or not re.fullmatch(r"(?:[a-zA-Z0-9_-]|[(][a-zA-Z0-9_-]+[)])+", name):
            raise ValueError(f"unsupported native species name {name!r}")
        if not isinstance(fit, ct.NasaPoly2) or fit.reference_pressure != gas.reference_pressure:
            raise ValueError(f"{name}: need two NASA7 ranges with a common reference pressure")
        mid, *poly = map(float, fit.coeffs)
        if not bounds[0] < mid < bounds[1] or not all(map(math.isfinite, poly)):
            raise ValueError(f"{name}: invalid NASA7 data for the case temperature interval")
        if fit.min_temp > bounds[0] or fit.max_temp < bounds[1]:
            outside.append(name)
        # Cantera packs the high range first. The C++ reader applies its
        # continuous-enthalpy convention to these original coefficients.
        lines.extend([f"species {name}", f"molecular_weight {float(weight)!r}",
                      f"temperature_switch {mid!r}", "nasa7_low " + " ".join(map(repr, poly[7:])),
                      "nasa7_high " + " ".join(map(repr, poly[:7])), rows[name], "end_species"])
    return "\n".join([*lines, "end", ""]), dict(transport=sorted(laws), bounds_K=bounds,
                                                bounds_exceed_fit_for=outside)


def project(values, balance, names, independent, total):
    """Change the closure species without dropping mass or ensemble offsets."""
    values[balance] = total - math.fsum(values.values())
    if total and any(x < -1e-14 or x > 1 + 1e-14 for x in values.values()):
        raise ValueError("invalid inlet mass fractions")
    for name in values.keys() - names:
        if abs(values[name]) > 1e-14:
            raise ValueError(f"cannot discard nonzero {name} outside the selected fuel patches")
    return {name: values.get(name, 0.) for name in independent}


def fields(deck, original, gas, args, fuel):
    catalog = deck["transported_scalars"]
    old = {s["stable_name"]: s for s in catalog if s["role"] == "species"}
    passive = [s for s in catalog if s["role"] == "passive_scalar"]
    names = set(gas.species_names)
    if (not old or args.closure not in names or len(original.keys() - old.keys()) != 1
            or old.keys() - original.keys()):
        raise ValueError("the input and target must each have one closure species")
    balance, = original.keys() - old.keys()
    independent = [s for s in gas.species_names if s != args.closure]
    if (names.intersection(s["stable_name"] for s in passive) or names.intersection({"U", "pi", "h"})
            or len(independent) + len(passive) > 64):
        raise ValueError("scalar name collision or more than 64 transported scalars")
    # New species inherit only an unambiguous common scalar law.
    if set(independent) - old.keys() and len({(s["molecular_schmidt"], s["turbulent_schmidt"])
                                             for s in old.values()}) != 1:
        raise ValueError("species-specific Schmidt numbers need an explicit new scalar table")
    template = next(iter(old.values()))
    deck["transported_scalars"] = [dict(old.get(s, template), stable_name=s)
                                   for s in independent] + passive

    def remap(face, feed=False):
        if not face["scalars"] and not feed:
            return
        data = {s["stable_name"]: s for s in face["scalars"]}
        if old.keys() - data.keys():
            raise ValueError("expected complete species rows on the original boundary")
        if len({(data[s]["kind"], data[s]["backflow_kind"]) for s in old}) != 1:
            raise ValueError("cannot infer a common boundary law for new species")
        prototype = data[template["stable_name"]]
        mapped = [dict(prototype, stable_name=s) for s in independent]
        for key in ("value", "backflow_value"):
            values = fuel if feed else project({s: data[s][key] for s in old}, balance,
                                               names, independent, 1.)
            for row in mapped:
                row[key] = values.get(row["stable_name"], 0.)
        face["scalars"] = mapped + [data[s["stable_name"]] for s in passive]

    for face in deck["boundaries"].values():
        remap(face)
    labels = set(args.patch)
    for patch in deck["patch_inlets"]["patches"]:
        label = patch["label"]
        remap(patch["boundary"], label in labels)
        labels.discard(label)
    if labels:
        raise ValueError(f"unknown fuel patch labels {sorted(labels)}")
    ensemble = deck["reaction"]["ensemble"]
    offsets = ensemble.get("initial_species_offsets", [])
    if offsets:
        if len(offsets) != ensemble["fields"] * len(old):
            raise ValueError("inconsistent initial ensemble offsets")
        result = []
        for i in range(0, len(offsets), len(old)):
            values = dict(zip(old, offsets[i:i + len(old)]))
            result.extend(project(values, balance, names, independent, 0.).values())
        ensemble["initial_species_offsets"] = result
    tcr = ensemble.get("tcr", {})
    if args.tracker:
        if "fuel" not in tcr:
            raise ValueError("--tracker requires an existing dynamic TCR model")
        tcr["fuel"] = args.tracker
    if ("fuel" in tcr and tcr["fuel"] not in names) or (
            "progress_weights" in tcr and list(original) != gas.species_names):
        raise ValueError("review the TCR scalar or progress weights for the new phase")


def assets(deck):
    mesh = deck["mesh"]
    files = [deck["patch_inlets"]["labels_file"], *mesh["data_files"]]
    if "axes_file" in mesh:
        files.append(mesh["axes_file"])
    ibm = mesh.get("immersed_boundary") or {}
    files.extend(ibm[k] for k in ("stl_file", "marker_file") if k in ibm)
    for name in files:
        if Path(name).name != name or name in {"case.json", "mechanism.yaml", "thermophysics.d"}:
            raise ValueError(f"invalid or conflicting mesh asset {name!r}")
    return files


def check_patches(deck, selected):
    feeds = deck["reaction"].get("fuels", [])
    labels = set(selected)
    if (len(labels) != len(selected) or min(labels) <= 0 or
            any(s.get("patch") not in labels for s in feeds)):
        raise ValueError("provide distinct positive labels covering all original fuel streams")
    # A legacy two-stream deck marks its fuel and oxidizer at Z=1 and Z=0.
    # The target mechanism can still contain the previous fuel, so a name
    # projection alone cannot detect selection of an air inlet by mistake.
    if feeds or not any(s["role"] == "passive_scalar" and s["stable_name"] == "Z"
                        for s in deck["transported_scalars"]):
        return
    endpoints = {}
    for patch in deck["patch_inlets"]["patches"]:
        for scalar in patch["boundary"]["scalars"]:
            if scalar["stable_name"] == "Z" and scalar["kind"] == "dirichlet":
                endpoints[patch["label"]] = scalar["value"]
    if len(endpoints) == len(deck["patch_inlets"]["patches"]) and set(endpoints.values()) == {0., 1.}:
        expected = {label for label, z in endpoints.items() if z == 1.}
        if labels != expected:
            raise ValueError(f"expected the original Z=1 fuel labels {sorted(expected)}")


def prepare(args):
    root, target = args.source.resolve(strict=True), args.destination.resolve()
    if target.exists() or root in target.parents:
        raise ValueError("use a new destination outside the source case")
    deck = json.loads((root / "case.json").read_bytes(), object_pairs_hook=unique)
    reaction = deck["reaction"]
    if (deck["units"] != "SI" or "spray" in deck or reaction["representation"] != "direct_cantera"
            or "ensemble" not in reaction or "screen" in reaction):
        raise ValueError("expected a gas-only SI ESF case with reaction screening")
    check_patches(deck, args.patch)
    file = locate(args.mechanism, root)
    if len(dependencies(file)) != 1:
        raise ValueError("provide a self-contained Cantera mechanism for native case identity")
    source = file.read_bytes()
    gas = ct.Solution(str(file), args.phase, transport_model=None)
    gas.case_sensitive_species_names = True
    if (gas.name != args.phase or gas.thermo_model != "ideal-gas" or gas.n_species < 2
            or gas.n_phases != 1 or gas.n_reactions < 1):
        raise ValueError("a named reacting multicomponent ideal-gas phase is required")
    original_sha = digest(source)
    gas, source, joins = continuous_phase(gas, source, args.join_nasa7)
    mix = unique([(k, float(v)) for k, v in (p.split("=", 1) for p in args.fuel.split(","))])
    spec = dict(basis=args.basis, composition=mix)
    fuel = stream(gas, spec)
    active = args.combustible.split(",")
    if len(set(active)) != len(active) or set(active) - fuel.keys():
        raise ValueError("combustibles must be distinct positive components of the specified feed")
    if not math.isfinite(args.minimum_kmol_per_kg) or args.minimum_kmol_per_kg < 0:
        raise ValueError("minimum specific mole number must be finite and nonnegative")
    header, original = table(root / deck["thermophysics"]["data_file"])
    rows = original.copy()
    if args.transport_file:
        rows.update(table(args.transport_file)[1])
    elif args.constant_transport:
        if not all(math.isfinite(x) and x > 0 for x in args.constant_transport):
            raise ValueError("positive finite viscosity and conductivity are required")
        rows = dict.fromkeys(gas.species_names, "transport_constant " +
                             " ".join(map(repr, args.constant_transport)))
    text, report = thermo(gas, header, rows)
    fields(deck, original, gas, args, fuel)
    deck["thermophysics"]["data_file"] = "thermophysics.d"
    reaction.update(mechanism_file="mechanism.yaml", mechanism_sha256=digest(source), phase=args.phase)
    if args.rates:
        reaction["rates"] = args.rates
    if args.mass_tolerances:
        if deck["time"]["scheme"] != "cn_be":
            raise ValueError("--mass-tolerances selects the ESF CN tolerance basis")
        reaction["chemistry_solver"]["tolerance_basis"] = "mass_fraction"
    reaction["fuels"] = [dict(spec, patch=p, combustibles=active, minimum_kmol_per_kg=args.minimum_kmol_per_kg,
                              bilger_reference=(i == 0)) for i, p in enumerate(sorted(args.patch))]
    target.parent.mkdir(parents=True, exist_ok=True)
    case = json.dumps(deck, indent=2, allow_nan=False) + "\n"
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        stage = Path(temp) / "case"
        stage.mkdir()
        for name in assets(deck):
            shutil.copyfile(root / name, stage / name)
        (stage / "mechanism.yaml").write_bytes(source)
        (stage / "thermophysics.d").write_bytes(text.encode())
        (stage / "case.json").write_bytes(case.encode())
        stage.rename(target)
    report.update(original_mechanism_sha256=original_sha, nasa7_high_joins=joins,
                  case_sha256=digest(case.encode()), mechanism_sha256=digest(source),
                  thermophysics_sha256=digest(text.encode()), phase=gas.name, species=gas.species_names,
                  closure=args.closure, fuel_mass=fuel, fuels=reaction["fuels"],
                  rates_requested=reaction.get("rates", "direct_cantera"),
                  transport_file=str(args.transport_file) if args.transport_file else None,
                  trial_constant_transport=args.constant_transport, restart_copied=False)
    print(json.dumps(report, indent=2, allow_nan=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--mechanism", required=True, help="absolute path, source-relative file or Cantera name")
    parser.add_argument("--phase", required=True)
    parser.add_argument("--closure", required=True)
    parser.add_argument("--basis", required=True, choices=("mass", "mole"))
    parser.add_argument("--fuel", required=True, help="NAME=amount[,NAME=amount...] including diluents")
    parser.add_argument("--combustible", required=True, help="comma-separated combustible names only")
    parser.add_argument("--minimum-kmol-per-kg", type=float, required=True)
    parser.add_argument("--patch", type=int, action="append", required=True)
    parser.add_argument("--tracker", help="explicit replacement of a dynamic TCR tracking scalar")
    parser.add_argument("--rates", choices=("generated",))
    parser.add_argument("--join-nasa7", action="store_true",
                        help="derive a separate NASA7 phase with explicit cp, h and entropy joins")
    parser.add_argument("--mass-tolerances", action="store_true",
                        help="use case Y tolerances instead of the CN molar reference controls")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--transport-file", type=Path, help="use transport rows by species from this native table")
    mode.add_argument("--constant-transport", type=float, nargs=2, metavar=("MU", "K"),
                      help="explicit trial override for all species, viscosity [Pa s] and conductivity [W/(m K)]")
    args = parser.parse_args()
    try:
        prepare(args)
    except (OSError, ValueError, KeyError, ct.CanteraError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
