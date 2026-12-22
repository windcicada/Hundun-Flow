# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

"""Prepare a verified gas phase for the solver's gas subcommand."""
import argparse
import contextlib
import json
import math
import os
from pathlib import Path
import sys
import struct

import cantera as ct
from gas_cache import dependencies, digest, get_kernel, identity, locate


def unique(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("duplicate JSON key")
    return result


def fields(data, required, optional=()):
    if not isinstance(data, dict):
        raise ValueError("expected a JSON object")
    error = (set(required) - data.keys()) | (data.keys() - set(required) - set(optional))
    if error:
        raise ValueError("missing or unrecognized keys: " + ", ".join(sorted(error)))


def scalar(value, key):
    if type(value) not in (int, float) or not math.isfinite(value) or value < 0:
        raise ValueError(f"expected finite nonnegative {key}")
    return value


def stream(gas, spec):
    fields(spec, ("basis", "composition"))
    x = spec["composition"]
    if not isinstance(x, dict) or not x or x.keys() - set(gas.species_names):
        raise ValueError("invalid gas composition or unknown species: " + repr(x))
    if sum(scalar(v, k) for k, v in x.items()) <= 0:
        raise ValueError("empty gas stream")
    if spec["basis"] == "mole":
        gas.X = x
    elif spec["basis"] == "mass":
        gas.Y = x
    else:
        raise ValueError("basis must be mass or mole")
    return {k: float(v) for k, v in zip(gas.species_names, gas.Y) if v}


def prepare(args):
    root = args.case.resolve().parent
    spec = json.loads(args.case.read_bytes(), object_pairs_hook=unique)
    fields(spec, ("chemistry", "fuel", "oxidizer", "reactor"))
    ch = spec["chemistry"]
    fields(ch, ("mechanism", "phase"), ("backend", "rate_backend", "thermo_backend",
                                       "species", "mechanism_sha256"))
    for part in ("backend", "rate_backend", "thermo_backend"):
        backend = ch.get(part, ch.get("backend", "auto"))
        if backend not in ("auto", "generated"):
            raise ValueError(f"{part}={backend!r} has no verified YAML kernel here. "
                             "JL4 native uses the COAST input path. KinetiX is not enabled.")
    file = locate(ch["mechanism"], root)
    files = dependencies(file)
    if ch.get("mechanism_sha256", files[file]) != files[file]:
        raise ValueError("mechanism SHA-256 mismatch")
    if not ch["phase"]:
        raise ValueError("a named gas phase is required")
    gas = ct.Solution(str(file), ch["phase"], transport_model=None)
    gas.case_sensitive_species_names = True
    if gas.name != ch["phase"]:
        raise ValueError("gas phase mismatch")
    names = ch.get("species", sorted(gas.species_names))
    if not isinstance(names, list) or sorted(names) != sorted(gas.species_names):
        raise ValueError("species must be a permutation of the selected phase")
    order = [gas.species_index(name) for name in names]
    reac = spec["reactor"]
    fields(reac, ("temperature", "pressure", "phi", "dt", "steps"))
    t, p, phi, dt, steps = (scalar(reac[k], k) for k in
                           ("temperature", "pressure", "phi", "dt", "steps"))
    if not (gas.min_temp <= t <= gas.max_temp and p > 0 and phi > 0 and
            (dt > 0 or args.prepare) and type(steps) is int and 0 < steps <= 1000000):
        raise ValueError("reactor temperature, pressure, equivalence ratio, dt or steps out of range")
    lib = get_kernel(gas, files, args.cache, args.read_only)
    if any(digest(path.read_bytes()) != value for path, value in files.items()):
        raise ValueError("mechanism changed during generation")
    fuel = stream(gas, spec["fuel"])
    oxidizer = stream(gas, spec["oxidizer"])
    gas.TP = t, p
    gas.set_equivalence_ratio(phi, fuel, oxidizer, basis="mass")
    if abs(gas.equivalence_ratio(fuel, oxidizer, basis="mass") - phi) > 1e-10 * phi:
        raise ValueError("the supplied streams do not define the requested equivalence ratio")
    # The library identity excludes inlets. The continuation identity includes
    # the actual composition, thermodynamic controls and solver permutation.
    tag = identity([lib["key"], lib["sha256"], names, fuel, oxidizer, t, p, phi, dt,
                    "constant-pressure-adiabatic-dvode-mf22"])
    elapsed = 0
    if args.restart:
        old = json.loads(args.restart.read_bytes(), object_pairs_hook=unique)
        if old["identity"] != tag or old["p"] != p or set(old["y"]) != set(names):
            raise ValueError("gas checkpoint does not match kernel, layout or inlet conditions")
        elapsed = old["step"]
        if type(elapsed) is not int or elapsed < 0 or elapsed + steps > 2147483647:
            raise ValueError("invalid checkpoint step")
        t = scalar(old["t"], "checkpoint temperature")
        y = [scalar(old["y"][s], s) for s in names]
        if abs(sum(y)-1) > 2e-12 or not gas.min_temp <= t <= gas.max_temp:
            raise ValueError("invalid checkpoint composition or temperature")
        raw = tag.encode() + struct.pack(f"=i{2 + len(y)}d", elapsed, t, p, *y)
        if old.get("state_sha256") != digest(raw):
            raise ValueError("gas checkpoint payload mismatch")
        gas.set_unnormalized_mass_fractions([old["y"][s] for s in gas.species_names])
        gas.TP = t, p
    else:
        y = gas.Y[order].tolist()
    # Check the user's actual state too, including reverse mapping.
    return {**lib, "identity": tag, "mechanism": str(file), "phase": gas.name,
            "names": names, "weights": gas.molecular_weights[order].tolist(),
            "order": order, "gas_constant": ct.gas_constant, "n_reactions": gas.n_reactions,
            "min": gas.min_temp, "max": gas.max_temp, "pressure": p, "temperature": t,
            "fuel": fuel, "oxidizer": oxidizer, "phi": phi,
            "y": y, "dt": dt, "steps": steps, "step": elapsed, "prepare": args.prepare,
            "wdot": gas.net_production_rates[order].tolist(),
            "cp": (gas.partial_molar_cp / gas.molecular_weights)[order].tolist(),
            "h": (gas.partial_molar_enthalpies / gas.molecular_weights)[order].tolist(),
            "elements": [{s: gas.n_atoms(s, e) * gas.atomic_weight(e) / gas.molecular_weights[i]
                          for i, s in enumerate(gas.species_names) if gas.n_atoms(s, e)}
                         for e in gas.element_names]}


def prepare_rates(args):
    """The product solver owns the streams, material state and integration."""
    if args.restart or args.prepare:
        raise ValueError("the coupled solver owns restart and step preparation")
    path = args.case.resolve(strict=True)
    phase, expected = args.rates
    files = dependencies(path)
    if not phase or expected != files[path]:
        raise ValueError("mismatched product mechanism")
    gas = ct.Solution(str(path), phase, transport_model=None)
    if (gas.name != phase or "hundun-chemistry" in gas.input_data or
            any("hundun-order-regularization" in r.input_data for r in gas.reactions())):
        raise ValueError("generated rates require the unmodified gas-phase rate laws")
    if args.material:
        from gas_accel import build
        lib = build(gas, files, args.cache, args.read_only, *args.material)
    else:
        lib = get_kernel(gas, files, args.cache, args.read_only)
    if any(digest(file.read_bytes()) != sha for file, sha in files.items()):
        raise ValueError("mechanism changed during generation")
    return {**lib, "phase": phase, "mechanism_sha256": expected, "names": gas.species_names,
            "weights": gas.molecular_weights.tolist(), "n_reactions": gas.n_reactions}


def main():
    parser = argparse.ArgumentParser(prog="hundun gas")
    parser.add_argument("case", type=Path)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--read-only", action="store_true")
    parser.add_argument("--cache", type=Path, default=Path(os.environ.get(
        "HUNDUN_GAS_CACHE", "~/.cache/hundun/gas")))
    parser.add_argument("--restart", type=Path)
    parser.add_argument("--rates", nargs=2, metavar=("PHASE", "SHA256"), help=argparse.SUPPRESS)
    parser.add_argument("--material", nargs=2, metavar=("RATES", "THERMO"), help=argparse.SUPPRESS)
    parser.add_argument("--probe", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        with contextlib.redirect_stdout(sys.stderr):
            result = prepare_rates(args) if args.rates else prepare(args)
        print(json.dumps(result, allow_nan=False))
    except Exception as exc:
        # Only the coupled solver requests a machine-readable diagnostic.
        # Every attempted library is explicit; the MPI owner decides whether
        # a different implementation of either function is allowed.
        if args.probe and args.rates:
            print(json.dumps({"error": f"{type(exc).__name__}: {exc}"}))
        else:
            sys.exit(f"gas: {exc}")


if __name__ == "__main__":
    main()
