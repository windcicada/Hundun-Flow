# SPDX-License-Identifier: Apache-2.0
"""Hot tilted duct, a ring near the partition and fuel in both phases."""
import argparse
import json
import math
from pathlib import Path
import sys

import combustor_block_diffusion as duct
from combustor_spray import wall_case, collect


def generate(work, mechanism, solver, single=False, number=False, condense=False):
    duct.generate(work, mechanism, "gri30", single, hot=True)
    path = work / "input.json"
    case = json.loads(path.read_bytes())
    case["solver"] = solver
    case["run"]["output_interval"] = 1
    # Keep the gaseous fuel and vapor identical to test the phase ledger.
    for k in ("gas", "rich"):
        mix = case["streams"][k]["composition"]
        mix["CH3OH"] = mix.pop("CH4")
    case["streams"]["rich"]["combustibles"] = ["CH3OH"]
    i, k, h, j = 3.35, 1.5, duct.channel.H, duct.channel.NY
    point = [h*(3*i-4*(j+k)), h*(4*i+3*(j+k)), 5*h*k]
    normal = [t/math.sqrt(2.) for t in (-.8, .6, -1.)]
    start = [x-2.55e-6*t for x, t in zip(point, normal)]
    case["initial_profile"]["center_m"] = point
    case["spray"] = spray = wall_case(solver)["spray"]
    spray.update(breakup="tab", maximum_local_segments=8192)
    spray["injectors"][0].update(
        origin_m=start, axis=normal, cone_half_angle_rad=.13,
        mass_flow_rate_kg_per_s=8.e-5, represented_mass_per_parcel_kg=3.1e-13,
        ring=dict(reference=[.6, .8, 0.], radius_m=2.2e-4, count=37))
    if condense:
        # Same liquid and inlet streams. The initial vapor partial pressure
        # is 65.86 kPa versus 40 kPa saturation at injection (320 K).
        spray["reversible"] = True
        vapor = .65
        assert spray["injectors"][0]["temperature_k"] == spray["liquid"]["reference_k"]
        assert vapor * case["initial"]["pressure_pa"] > spray["liquid"]["saturation_pa"]
        case["streams"]["wet"] = dict(basis="mole", composition=dict(CH3OH=vapor, O2=.0735, N2=.2765))
        case["initial"]["stream"] = "wet"
        case["initial_profile"].update(stream="wet", blend="mass_fraction")
    if number:
        j = spray["injectors"][0]
        del j["droplet_diameter_m"], j["represented_mass_per_parcel_kg"]
        j["number_distribution"] = dict(multiplicity=1.5,
                                        cdf_m=[[0., 0.], [6.e-6, .05], [8.e-6, .5], [1.e-5, 1.]])
    path.write_text(json.dumps(case, indent=2)+"\n", encoding="utf-8")


def check_tab(balance, parcels, liquid):
    """Reconstruct the terminal inventory independently of the partition work ledger."""
    surface, oscillation = [], []
    for drop in parcels:
        sigma, rho = liquid(float(drop["temperature_k"]))
        d, n, y, v = (float(drop[k]) for k in ("diameter_m", "multiplicity", "deformation", "rate_s"))
        surface.append(n * math.pi * sigma * d**2)
        oscillation.append(n * math.pi * (rho * d**5 * v**2 / 48 + 4 * sigma * d**2 * y**2 / 3))
    work = balance["tab"]
    assert math.isclose(math.fsum(surface), work["end_surface_j"], rel_tol=1.e-12)
    assert math.isclose(math.fsum(oscillation), work["end_deformation_j"], rel_tol=1.e-12)
    assert abs(work["flight_defect_j"]) < 1.e-21 and abs(work["residual_j"]) < 1.e-21
    assert abs(balance["energy_defect_j"]) < 1.e-16


def check(case, run, condense=False):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from tools.combustor_fields import inventory
    v = inventory(case, run, step=2, ports_run=run, spray_run=run,
                  exchange_run=run, balance_from=0)
    assert v["input_check"] == "matched"
    assert v["exchange"]["vapor"]["species"] == "CH3OH"
    s = v["spray"]
    b = s["balance"]
    assert s["partitions"] == 2 and s.get("reversible", False) is condense
    transfer = b["totals"]["gas"]["kg"]
    if condense:
        assert transfer < 0. and s["liquid_kg"] > s["injected_kg"]
        for step in (1, 2):
            rows = (run / "Restart" / f"s{step}" / "manifest").read_text().splitlines()
            assert [r.split()[4:] for r in rows if r.startswith("fixed_spray ")] == [["reversible"]]
    else:
        assert transfer > 0.
    assert abs(b["vapor_defect_kg"]) < 1.e-24
    assert abs(b["mass_defect_kg"]) < 1.e-23 and abs(b["energy_defect_j"]) < 1.e-16
    assert max(map(abs, b["momentum_defect_kg_m_s"])) < 1.e-21
    assert abs(s["injected_kg"]+s["residual_kg"]-8.e-5*v["time_s"]) < 1.e-24
    assert max(abs(q["defect_kg"]) for q in v["exchange"]["species"].values()) < 1.e-20

    def load(step):
        rows = list(collect(run, "drops", step, 2))
        by_id = {(r["id_high"], r["id_low"]): r for r in rows}
        assert len(rows) == len(by_id)
        return by_id

    first, last = load(1), load(2)
    check_tab(b, last.values(), lambda temperature: (.021, 780.))
    assert first.keys() < last.keys()
    assert abs(b["injection_defect_kg"]) < 1.e-24
    feed = s["injectors"]["7"]
    if feed["parcel_kg"] is None:
        assert feed["released"] == len(last) and s["residual_kg"] <= 0.
        assert all(float(p["multiplicity"]) == 1.5 for p in last.values())
        assert len({p["diameter_m"] for p in first.values()}) > 1
        assert abs(feed["injected_kg"] - b["totals"]["injection"]["kg"]) < 1.e-24
    assert all(d["rank"] == "0" and last[key]["rank"] == "1" for key, d in first.items())
    assert all(last[key]["rank"] == "0" for key in last.keys() - first.keys())
    for key, drop in last.items():
        elapsed = v["time_s"] - (0. if key in first else 1.e-7)
        assert abs(float(drop["age_s"])-elapsed) < 1.e-18
    print(v["solver"], "accepted s", v["time_s"], "crossed", len(first),
          "released", len(last), "vapor kg", b["totals"]["gas"]["kg"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="command", required=True)
    init = sub.add_parser("generate")
    init.add_argument("work", type=Path)
    init.add_argument("mechanism", type=Path)
    init.add_argument("solver", choices=["density", "pressure"])
    init.add_argument("--single", action="store_true")
    init.add_argument("--number", action="store_true", help="fixed multiplicity and a number CDF")
    verify = sub.add_parser("check")
    verify.add_argument("case", type=Path)
    verify.add_argument("run", type=Path)
    for parser in (init, verify):
        parser.add_argument("--condense", action="store_true", help="vapor-rich initial gas, expect net condensation")
    args = cli.parse_args()
    if args.command == "generate":
        generate(args.work, args.mechanism, args.solver, args.single, args.number, args.condense)
    else:
        check(args.case, args.run, args.condense)
