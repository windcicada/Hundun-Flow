# SPDX-License-Identifier: Apache-2.0
"""Exercise internal metered gas patches on two sides of one solid at an MPI cut."""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess

from combustor import inputs


def duct(root):
    setup = inputs("pressure", "hydrogen.yaml")
    nx, ny, nz = 32, 12, 8
    setup["mesh"] = dict(cells=[nx, ny, nz], length_m=[.032, .012, .008])
    mask = bytes(not (12 <= x < 16 and 4 <= y < 8 and 2 <= z < 6)
                 for z in range(nz) for y in range(ny) for x in range(nx))
    (root / "block.d").write_bytes(mask)
    setup["obstacles"] = dict(type="no_slip", file="block.d")
    setup["internal_walls"] = dict(temperature_k=850.)
    setup["streams"]["pilot"] = dict(basis="mole", composition=dict(H2=3., N2=1.),
                                    combustibles=["H2"])
    holes = [f"16 {y} {z} x- 41" for y in (5, 6, 7) for z in (3, 4)]
    holes += [f"15 8 {z} y- 41" for z in (3, 4)]
    holes += [f"11 {y} 2 x+ 42" for y in (4, 7)]
    (root / "holes.d").write_text("\n".join(holes) + "\n")
    gas = dict(stream="pilot", temperature_k=820., mass_flow_rate_kg_per_s=8.e-6,
               direction="normal")
    air = dict(stream="air", temperature_k=750., mass_flow_rate_kg_per_s=2.e-6,
               direction=[-1., .1, 0.])
    setup["internal_inlets"] = dict(file="holes.d", states={"41": gas, "42": air})
    setup["run"].update(output=dict(pressure="../pressure-out", density="../density-out"),
                        max_dt=4.e-8, diagnostics_interval=1)
    (root / "setup.json").write_text(json.dumps(setup, indent=2) + "\n")


def rows(run, name, step):
    with (run / (name + ".csv")).open(newline="") as stream:
        return [r for r in csv.DictReader(stream) if int(r["step"]) == step]


def check(case, run):
    meta = json.loads((case / "material.json").read_text())
    assert meta["fluid"]["cells"] == 3008
    assert math.isclose(meta["startup"]["metered_in_kg_s"], 1.e-5, rel_tol=1.e-12)
    groups = {p["id"]: p for p in meta["inlet_patches"] if p.get("internal")}
    targets = {(41, "x-"): 6.e-6, (41, "y-"): 2.e-6, (42, "x+"): 2.e-6}
    for step in (1, 2):
        wall, = rows(run, "walls", step)
        assert int(wall["faces"]) == 86 and math.isclose(float(wall["area_m2"]), 86.e-6)
        if meta["solver"] == "density":
            power = math.fsum(float(r["heat_W"]) for r in rows(run, "transport", step)
                              if r["side"].startswith("solid_"))
            assert math.isclose(power, float(wall["heat_into_gas_W"]), rel_tol=1.e-11)
        flows = {int(r["patch"]): r for r in rows(run, "ports", step) if int(r["patch"])}
        rates = {int(r["patch"]): r for r in rows(run, "port_exchange", step) if int(r["patch"])}
        assert set(groups) == set(flows) == set(rates)
        pending = targets.copy()
        for index, group in groups.items():
            row, face = rates[index], flows[index]
            target = pending.pop((group["zone"], group["side"]))
            assert row["face"] == face["face"] == group["side"]
            assert math.isclose(float(face["area_m2"]), target, rel_tol=1.e-12)  # 1 kg/(m² s)
            assert math.isclose(float(face["net_in_kg_s"]), target, rel_tol=1.e-12)
            assert math.isclose(float(row["mass_kg_s"]), target, rel_tol=1.e-12)
            gas = meta["streams"][group["stream"]]
            for species in meta["species"]:
                actual = float(row[f"Y_{species}_kg_s"])
                assert math.isclose(actual, gas[species]*target, rel_tol=1.e-10, abs_tol=1.e-18)
            force = float(row[group["side"][0] + "_N"])
            assert force > 0. if group["side"][1] == "-" else force < 0.
            assert float(row["energy_W"]) > 0.
        assert not pending


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    args = parser.parse_args()
    args.work.mkdir()
    shutil.copyfile(args.mechanism, args.work / "hydrogen.yaml")
    duct(args.work)
    for solver in ("pressure", "density"):
        target = args.work / solver
        subprocess.run([args.exe.resolve(), "prepare", args.work / "setup.json",
                        "--solver", solver, "--output", target], check=True)
        subprocess.run([args.launcher, "-n", "2", args.exe.resolve(), "start", target], check=True)
        check(target, args.work / (solver + "-out"))
