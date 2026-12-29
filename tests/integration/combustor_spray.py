# SPDX-License-Identifier: Apache-2.0
"""Prepare both native decks or inspect the accepted output of a dilute spray.

Run the two decks once on the same MPI rank count between prepare and inspect.
The constants below exercise data paths. They are not a liquid property fit.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil

from combustor import inputs, prepare


def mist(name):
    deck = inputs(name, "gas.yaml")
    deck["mechanism"]["phase"] = "gri30"
    del deck["streams"]["premix"]
    # Match the initial and supply states, to isolate the first droplet.
    deck["initial"].update(stream="air", temperature_k=1400., velocity_m_s=[10., 0., 0.])
    deck["boundaries"]["x-"]["state"] = dict(deck["initial"])
    deck["spray"] = dict(
        liquid=dict(vapor="CH3OH", density_kg_m3=780., heat_capacity_j_kg_k=2500.,
                    tension_n_m=.021, viscosity_pa_s=.00053, reference_k=320.,
                    latent_j_kg=1.1e6, saturation_pa=4.e4, temperature_range_k=[300., 450.]),
        evaporation="abramzon_sirignano", seed=42, block_cells=4,
        maximum_local_parcels=128, maximum_local_segments=2048,
        injectors=[dict(id=7, origin_m=[.0025, .0015, .0015], axis=[1., 0., 0.],
                        cone_half_angle_rad=.08, speed_m_per_s=19., mass_flow_rate_kg_per_s=8.e-6,
                        represented_mass_per_parcel_kg=5.e-13, droplet_diameter_m=8.e-6,
                        temperature_k=320.)])
    return deck


def wall_case(name):
    """The upstream face of the obstacle intersects the two-rank cut."""
    deck = mist(name)
    deck["mesh"] = dict(cells=[12, 8, 8], length_m=[.012, .008, .008])
    deck["obstacles"] = dict(type="no_slip",
                             boxes=[dict(lo_m=[.006, .002, .002], hi_m=[.008, .006, .006])])
    deck["spray"].pop("block_cells")
    deck["spray"]["grid"] = "fixed"
    deck["spray"]["injectors"][0].update(origin_m=[.0059996, .0035, .0035], cone_half_angle_rad=0.)
    deck["streams"]["gas"] = dict(basis="mole", composition=dict(CH3OH=1., O2=1.5, N2=5.64),
                                   combustibles=["CH3OH"])
    deck["initial"].update(stream="gas", temperature_k=1650.)
    deck["boundaries"]["x-"]["state"] = dict(deck["initial"])
    deck["run"]["diagnostics_interval"] = 1
    return deck


def build(work, exe, mechanism, wall=False):
    work.mkdir()
    shutil.copyfile(mechanism, work / "gas.yaml")
    for name in ("pressure", "density"):
        prepare(exe, work, wall_case(name) if wall else mist(name))


def collect(path, stem, step, partitions):
    for rank in range(partitions):
        with (path / f"{stem}{step}_{rank}.csv").open(encoding="ascii") as f:
            yield from csv.DictReader(f)


def wall_check(path, drops, step, ranks):
    assert all(0. < float(d["x_m"]) <= .006 and float(d["u_m_s"]) < 0. for d in drops.values())
    rows = list(collect(path, "exchange", step, ranks))
    assert len(rows) == 4 * ranks
    def total(channel, col):
        return math.fsum(float(x[col]) for x in rows if x["channel"] == channel)
    def state(s):
        mass = momentum = energy = 0.
        if s:
            for p in collect(path, "drops", s, ranks):
                m = float(p["mass_kg"]) * float(p["multiplicity"])
                mass += m
                momentum += m * float(p["u_m_s"])
                kinetic = .5 * sum(float(p[k+"_m_s"])**2 for k in "uvw")
                energy += m * (float(p["enthalpy_j_kg"]) + kinetic)
        return mass, momentum, energy
    def net(col):
        return total("injection", col) - sum(total(k, col) for k in ("wall", "gas", "outlet"))
    assert total("wall", "px_kg_m_s") > 0. and total("gas", "kg") > 0.
    change = [b-a for a, b in zip(state(step-1), state(step))]
    for measured, flux, tol in zip(change, (net("kg"), net("px_kg_m_s"),
                                            net("enthalpy_j")+net("kinetic_j")),
                                   (1.e-24, 1.e-22, 1.e-16)):
        assert abs(measured - flux) < tol, (measured, flux)
    with (path / "species_step.csv").open(encoding="ascii") as f:
        vapor, = [row for row in csv.DictReader(f)
                  if int(row["step"]) == step and row["species"] == "CH3OH"]
    assert math.isclose(float(vapor["phase_kg"]), total("gas", "kg"), rel_tol=1.e-12)
    assert float(vapor["reaction_kg"]) < 0.


def check_sources(case, reports):
    """Read a reacting spray prepared from named streams and accepted field reports."""
    read = lambda p: json.loads(p.read_text(encoding="utf-8"))
    meta = read(case / "material.json")
    vapor = meta["spray"]["vapor"]
    for path in reports:
        report = read(path)
        assert report["input_check"] == "matched"
        ex, transfer = report["exchange"], report["spray"]["balance"]
        assert all(ex[k] == transfer[k] for k in ("first_step", "last_step"))
        fuels = ex["reaction_fuels"]
        gas = set(ex.get("inlet_combustibles", {}).get("species", []))
        if "ports" in report:
            # The flux ledger, including the solid mask and patch priority,
            # independently identifies the streams that occupy open faces.
            actual = {f["stream"] for f in report["ports"]["faces"]
                      if f["type"] == "inlet" and f["area_m2"] > 0}
            assert gas == {k for name in actual for k in meta["combustibles"].get(name, [])}
            rates = report["ports"]["exchange"]
            names = rates["species_kg_s"]
            assert names.keys() == ex["species"].keys()
            assert all(math.isfinite(rates[k]) for k in ("x_N", "y_N", "z_N", "energy_W"))
            if ex["first_step"] == ex["last_step"]:
                for name, rate in names.items():
                    assert math.isclose(rate * report["ports"]["dt_s"],
                                        ex["species"][name]["net_transport_kg"],
                                        abs_tol=1.e-18, rel_tol=1.e-10)
        extra = ({vapor} if meta["spray"]["combustible"] else set()) - gas
        assert fuels["species"] == meta["reaction_fuels"] == sorted(gas | extra)
        if meta["solver"] == "pressure":
            native = read(case / "case.json")["reaction"].get("fuels", [])
            bound = [f for f in native if "face" in f or "patch" in f]
            assert {k for f in bound for k in f["combustibles"]} == gas
            free = [f for f in native if f not in bound]
            assert len(free) == len(extra)
            if extra:
                assert free[0]["composition"] == {vapor: 1}
                assert free[0]["combustibles"] == [vapor]
        consumed = -math.fsum(ex["species"][k]["reaction_kg"] for k in sorted(gas | extra))
        assert math.isclose(consumed, fuels["net_consumption_kg"], rel_tol=1.e-12)
        assert math.isclose(consumed / ex["duration_s"], fuels["mean_net_consumption_kg_s"],
                            rel_tol=1.e-12)
        actual = transfer["totals"]["gas"]["kg"]
        assert math.isclose(actual, ex["species"][vapor]["phase_kg"], rel_tol=1.e-12)
        print(meta["solver"], ex["last_step"], "phase_kg", actual, "fuel_consumed_kg", consumed)


def inspect(work, ranks):
    assert (work/"pressure/liquid.asset").read_bytes() == (work/"density/liquid.asset").read_bytes()
    for step, count in ((1, 1), (2, 3)):
        previous = {}
        for name in ("pressure", "density"):
            case = work / name
            path = work / (name + "-out")
            meta = json.loads((case/"material.json").read_text())
            assert meta["spray"]["evaporation"] == "abramzon_sirignano"
            feed, = collect(path, "feeds", step, ranks)
            assert int(feed["injector_id"]) == 7 and int(feed["next_ordinal"]) == count
            total = float(feed["injected_kg"]) + float(feed["residual_kg"])
            assert math.isclose(total, 8.e-6 * step * 1.e-7, rel_tol=1e-12)
            drops = {(d["id_high"], d["id_low"]): d for d in collect(path, "drops", step, ranks)}
            assert len(drops) == count
            retained = math.fsum(float(d["mass_kg"]) * float(d["multiplicity"])
                                 for d in drops.values())
            assert 0. < retained < float(feed["injected_kg"])
            wall = "obstacles" in json.loads((work/(name+".json")).read_text())
            if wall:
                assert meta["field_output"] == "visit"
                wall_check(path, drops, step, ranks)
            if previous:
                assert previous.keys() == drops.keys()
                if step == 1 and not wall:
                    for key, d in drops.items():
                        for field in ("mass_kg", "diameter_m", "temperature_k", "u_m_s"):
                            assert math.isclose(float(d[field]), float(previous[key][field]), rel_tol=1.e-9)
            previous = drops
            print(name, step, count, "evaporated_kg", float(feed["injected_kg"])-retained)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    task = cli.add_subparsers(dest="task")
    generate = task.add_parser("prepare")
    generate.add_argument("work", type=Path)
    generate.add_argument("exe", type=Path)
    generate.add_argument("mechanism", type=Path)
    generate.add_argument("--wall", action="store_true", help="fixed reactive gas and solid reflection")
    check = task.add_parser("inspect")
    check.add_argument("work", type=Path)
    check.add_argument("--ranks", type=int, default=2)
    sources = task.add_parser("sources", help="check phase and chemical increments per interval")
    sources.add_argument("case", type=Path)
    sources.add_argument("reports", type=Path, nargs="+", help="combustor_fields JSON with exchange and spray")
    args = cli.parse_args()
    if not args.task:
        cli.error("select prepare or inspect")
    if args.task == "prepare":
        build(args.work, args.exe.resolve(), args.mechanism, args.wall)
    elif args.task == "sources":
        check_sources(args.case, args.reports)
    else:
        inspect(args.work, args.ranks)
