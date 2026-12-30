# SPDX-License-Identifier: Apache-2.0
"""Two streams and an insulated wall share a partially blocked end plane."""
import argparse
import json
import math
import re
from pathlib import Path
import shutil
import subprocess

from combustor_adapt import table
from combustor_mask_amr import channel


def setup(work, solver="density", refine=False, reacting=False, mixing_step=None, swirl=False):
    channel(work)
    deck = json.loads((work / "setup.json").read_text())
    deck["solver"] = solver
    if not refine:
        deck.pop("amr")
    staged = solver == "pressure" and refine
    if staged:
        deck["pressure"] = dict(time_integrator="gkc", resolve_frequency_hz=250000.)
        deck["amr"]["profile"] = True
    if reacting:
        deck["turbulence"] = dict(model="vreman")
        deck["chemistry"] = dict(model="pasr_algebraic_v1", c_z=1.)
        if mixing_step is not None:
            deck["chemistry"]["max_mixing_step_s"] = mixing_step
        deck["streams"]["premix"]["composition"]["H"] = .0004
    deck["run"].update(output="../run", steps=2, restart_interval=1 if reacting else 2, output_interval=1 if reacting else 2,
                       max_dt=2.e-7 if staged else 4.e-8)
    fuel = dict(stream="premix", temperature_k=1450., direction=[1., 0., 0.],
                mass_flow_rate_kg_per_s=4.2e-5)
    air = dict(stream="air", temperature_k=750., direction=[1., -.1, 0.],
               mass_flow_rate_kg_per_s=1.6e-5)
    deck["boundaries"]["x-"] = dict(type="no_slip", patches=[
        dict(zone=11, lo_m=[.001, .001], hi_m=[.005, .005], state=fuel),
        dict(zone=11, lo_m=[.005, .003], hi_m=[.007, .006], state=fuel),
        dict(zone=12, lo_m=[.001, .005], hi_m=[.003, .007], state=air)])
    if swirl:
        deck["run"]["max_dt"] = 4.e-8
        for p in deck["boundaries"]["x-"]["patches"]:
            p["state"]["direction"] = dict(type="solid_body", center_m=[.004, .004],
                                           radius_m=.004, tangential_to_normal=.8 if p["zone"] == 11 else -.6)
    (work / "setup.json").write_text(json.dumps(deck, indent=2) + "\n")


def backflow(work, solver):
    """Same open time and thermal update interval for both advances."""
    setup(work, solver, True, True, 2.e-7 / 6 if solver == "pressure" else None)
    path = work / "setup.json"
    deck = json.loads(path.read_text())
    outlet = deck["boundaries"]["x+"]
    outlet["response"] = "isentropic"
    outlet["backflow"].update(pressure_pa=105330., velocity_m_s=[-2., 2., 0.])
    steps = 1 if solver == "pressure" else 3
    if solver == "pressure":
        deck["pressure"]["resolve_frequency_hz"] = 200000.
    deck["run"].update(steps=steps, output_interval=steps, restart_interval=steps,
                       max_dt=3.e-7 if steps == 1 else 2.e-7 / steps)
    deck["amr"]["profile"] = True
    deck["amr"]["adapt"].update(period_s=2.e-7, interval=4)
    path.write_text(json.dumps(deck, indent=2) + "\n")


def check(work):
    meta = json.loads((work / "case/material.json").read_text())
    wall = meta["boundaries"]["x-"]
    assert wall["type"] == "no_slip" and "stream" not in wall
    for field, value in dict(area_m2=52.e-6, inlet_area_m2=18.e-6, wall_area_m2=34.e-6,
                             target_kg_s=58.e-6).items():
        assert math.isclose(wall[field], value, rel_tol=1.e-12)
    assert len(meta["inlet_patches"]) == 3
    setup_data = json.loads((work / "setup.json").read_text())
    staged = meta["solver"] == "pressure" and "amr" in setup_data
    steps = setup_data["run"]["steps"]
    reverse = setup_data["boundaries"]["x+"].get("response") == "isentropic"
    if setup_data.get("chemistry", {}).get("model") == "pasr_algebraic_v1":
        interval = setup_data["chemistry"].get("max_mixing_step_s")
        assert meta["mixing"].get("max_mixing_step_s") == interval
        native = json.loads((work / "case/supersonic.json").read_text())
        assert native["chemistry"].get("max_mixing_step_s") == interval
        mass = [r for r in table(work / "run/balance.csv") if r["quantity"] == "mass"]
        chem = table(work / "run/chemistry.csv")
        assert len(chem) == len(mass) == steps
        last = float(mass[0]["initial"])
        for step, (stats, ledger) in enumerate(zip(chem, mass), 1):
            # Both constant-volume half steps must count the fluid once,
            # using the pre-transport and post-transport mass respectively.
            after = float(ledger["current"])
            assert math.isclose(float(stats["sampled_mass_kg"]), last + after, rel_tol=1.e-11)
            assert 0. < float(stats["reacting_mass_kg"]) < last + after
            assert float(stats["max_element_error"]) < 1.e-12
            last = after
            if step % setup_data["run"]["output_interval"] == 0:
                header = (work / f"run/plt{step}/Header").read_text().splitlines()
                assert header[int(header[1]):int(header[1]) + 2] == [
                    "eddy_viscosity_Pa_s", "fluid_volume_fraction"]
    if staged:
        pressure = table(work / "run/pressure.csv")
        assert len(pressure) == steps
        assert all(float(row["eos_relative"]) <= 2.e-12 for row in pressure)
        assert all(abs(float(row["error"])) < 1.e-15 for row in table(work / "run/balance.csv"))
    entries = table(work / "run/port_exchange.csv")
    if reverse:
        assert meta["boundaries"]["x+"]["response"] == "isentropic"
        outlet = [r for r in entries if r["face"] == "x+"]
        assert len(outlet) == steps and math.isclose(float(outlet[-1]["time_s"]), 2.e-7)
        for row in outlet:
            rate = float(row["mass_kg_s"])
            assert rate > 0.
            assert abs(float(row["y_N"]) / rate - 2.) < 1.e-12
            assert abs(float(row["Y_O2_kg_s"]) / rate - .232) < 1.e-12
            assert abs(float(row["Y_N2_kg_s"]) / rate - .768) < 1.e-12
    for step in range(1, steps + 1):
        rows = {int(r["patch"]): r for r in entries if r["face"] == "x-" and int(r["step"]) == step}
        assert set(rows) == {0, 1, 2, 3}
        for idx, rate in enumerate((0., 24.e-6, 18.e-6, 16.e-6)):
            assert math.isclose(float(rows[idx]["mass_kg_s"]), rate, rel_tol=1.e-7, abs_tol=1.e-17)
        assert abs(float(rows[0]["energy_W"])) < 1.e-10
        assert all(abs(float(x)) < 1.e-16 for k, x in rows[0].items() if k.startswith("Y_"))
        assert float(rows[0]["x_N"]) > 0.
        if staged or meta["solver"] == "density":
            sheet, = (r for r in table(work / "run/surface.csv")
                      if r["location"] == "outer" and r["side"] == "x-" and int(r["step"]) == step)
            assert math.isclose(float(sheet["wall_area_m2"]), 34.e-6, rel_tol=1.e-11)
            assert math.isclose(float(sheet["mass_in_kg_s"]), 58.e-6, rel_tol=1.e-11)
    print(meta["solver"], "verified three feed windows and a stationary adiabatic background")


def moments(work, log):
    torque = {(int(s), int(j)): float(v) for s, j, v in re.findall(
        r"AMR swirl step=(\d+) patch=(\d+) axial_moment_N_m=(\S+)", log.read_text())}
    assert len(torque) == 6
    # Wet rectangles in mm after masking. Reconstruct the normal momentum
    # scale from both transverse loads, without using the inlet impedance.
    wet = [(1, 3, 1, 5), (5, 7, 3, 6), (1, 3, 5, 7)]
    for state in table(work / "run/port_exchange.csv"):
        j = int(state["patch"])
        if state["face"] != "x-" or not j:
            continue
        a, b, c, d = wet[j - 1]
        y, z = ((a + b) / 2 - 4) * .001, ((c + d) / 2 - 4) * .001
        slope = (y * float(state["z_N"]) - z * float(state["y_N"])) / (y*y + z*z)
        assert slope * (1 if j != 3 else -1) > 0
        # Apertures sit on the 2:1 protected inlet. The discrete second
        # moment is lower than the continuous integral by 2 dx_f^2 / 12.
        r2 = y*y + z*z + ((b-a)**2 + (d-c)**2 - .5) * 1.e-6 / 12
        actual = torque[int(state["step"]), j]
        assert math.isclose(actual, slope * r2, rel_tol=1.e-4)


def run(exe, work, mechanism, launcher, modes, mixing_step=None):
    work.mkdir()
    for mode in modes:
        root = work / mode
        root.mkdir()
        shutil.copyfile(mechanism, root / "hydrogen.yaml")
        swirl = mode.endswith("_swirl")
        solver = "pressure" if mode.startswith("pressure") else "density"
        if mode.endswith("_backflow"):
            backflow(root, solver)
        else:
            setup(root, solver, "amr" in mode, mode == "pressure_amr_pasr", mixing_step, swirl)
        with (root / "direct.log").open("w") as log:
            command = [launcher, "-n", "2", str(exe), "start", "setup.json", "--case", "case"]
            if swirl or mode == "pressure_amr_pasr":
                command.append("--trace-stages")
            subprocess.run(command, cwd=root, check=True, stdout=log, stderr=subprocess.STDOUT)
        check(root)
        if mode == "pressure_amr_pasr":
            counts = re.findall(r"shared_intervals=(\d+)", (root / "direct.log").read_text())
            assert sum(map(int, counts)) > 0
        if swirl:
            moments(root, root / "direct.log")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--modes", nargs="+", choices=(
        "pressure", "density", "amr", "pressure_amr", "pressure_amr_pasr",
        "pressure_amr_swirl", "amr_swirl", "pressure_amr_backflow", "amr_backflow"),
                        default=("pressure", "density"))
    parser.add_argument("--mixing-step", type=float, help="maximum PaSR update interval in seconds")
    args = parser.parse_args()
    if args.mixing_step is not None and "pressure_amr_pasr" not in args.modes:
        parser.error("--mixing-step needs --modes pressure_amr_pasr")
    run(args.exe.resolve(), args.work.resolve(), args.mechanism.resolve(), args.launcher, args.modes, args.mixing_step)
