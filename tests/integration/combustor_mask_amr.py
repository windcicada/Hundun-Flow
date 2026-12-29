# SPDX-License-Identifier: Apache-2.0
"""Fluid inventory, wall impulses and partially covered feeds across AMR regrids."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import shutil
import subprocess

from combustor import inputs
from combustor_adapt import table


def channel(work, solver="density"):
    deck = inputs(solver, "hydrogen.yaml")
    if solver == "pressure":
        deck["pressure"] = dict(time_integrator="gkc")
    nx, ny, nz = 48, 8, 8
    deck["mesh"] = dict(cells=[nx, ny, nz], length_m=[.048, .008, .008])
    # A feed rib and a one-cell baffle on a block boundary. Periodic transverse ends.
    blocked = {(x, y, z) for x in range(4) for y in (3, 4) for z in range(1, 7)}
    blocked.update((8, y, z) for y in range(2, 6) for z in range(2, 7))
    cells = [(x, y, z) for z in range(nz) for y in range(ny) for x in range(nx)]
    (work / "liner.d").write_bytes(bytes(c not in blocked for c in cells))
    deck["obstacles"] = dict(type="no_slip", file="liner.d")
    inlet = deck["boundaries"]["x-"]
    inlet["state"] = dict(stream="air", temperature_k=750., direction=[1., 0., 0.],
                          mass_flow_rate_kg_per_s=8.e-5)
    feed = dict(stream="premix", temperature_k=1450., direction=[1., 0., 0.],
                mass_flow_rate_kg_per_s=5.e-5)
    inlet["patches"] = [dict(zone=11, lo_m=[.001, .001], hi_m=[.005, .005], state=feed)]
    deck["initial_regions"] = [dict(lo_m=[.028, 0, 0], hi_m=[.032, .008, .008],
                                    stream="air", temperature_k=1000.)]
    deck["run"].update(steps=8, max_dt=8.e-8, diagnostics_interval=1, restart_interval=4,
                       output_interval=4)
    adapt = dict(interval=1, hold=0, refine=.004, coarsen=.002, species_scale={"OH": 2.e-5})
    deck["amr"] = dict(block_cells=4, adapt=adapt,
                       fine=dict(lo_m=[.002, 0, 0], hi_m=[.004, .008, .008], keep=True))
    (work / "setup.json").write_text(json.dumps(deck, indent=2) + "\n")
    area = Counter()
    for c in cells:
        if c in blocked:
            continue
        for axis, name in enumerate("xyz"):
            for sign, label in ((-1, "-"), (1, "+")):
                other = list(c)
                other[axis] += sign
                if other[0] not in range(nx):
                    area["outer", name + label] += 1
                elif tuple(other) in blocked:
                    area["solid", name + label] += 1
    return area, (len(cells) - len(blocked)) * 1.e-9


def verify(work, area, volume, checkpoint=4, solver="density"):
    end_step = 2 * checkpoint
    live, resumed = work / f"{solver}-out", work / "continued"
    material = json.loads((work / f"{solver}/material.json").read_text())
    assert material["fluid"]["field"] == "FluidFraction"
    startup = material["startup"]
    assert math.isclose(startup["fluid_volume_m3"], volume, rel_tol=1.e-12)
    assert len({r["coverage"] for r in table(live / "regrid.csv")[checkpoint:]}) > 1
    if solver == "pressure":
        rows = table(live / "pressure.csv")
        assert len(rows) == end_step and rows[checkpoint:] == table(resumed / "pressure.csv")
        assert max(float(r["eos_relative"]) for r in rows) <= 2.e-12
        assert all(int(r["cg_iterations"]) > 0 for r in rows)

    def select(rows, step):
        return [r for r in rows if int(r["step"]) == step]

    history = table(live / "balance.csv")
    faces = table(live / "surface.csv")
    transport = table(live / "transport.csv")
    previous = {}
    initial = startup["gas_mass_kg"]
    for step in range(1, end_step + 1):
        exposed = select(faces, step)
        assert len(exposed) == len(area)
        for r in exposed:
            count = area[r["location"], r["side"]]
            assert count and math.isclose(float(r["area_m2"]), count * 1.e-6, rel_tol=1.e-12)
            if r["location"] == "solid":
                assert float(r["wall_pressure_Pa"]) > 0. and abs(float(r["mass_in_kg_s"])) < 1.e-16
                if solver == "pressure":
                    assert float(r["energy_in_W"]) == 0.
            elif r["side"] == "x-":
                assert math.isclose(float(r["mass_in_kg_s"]), 1.3e-4, rel_tol=1.e-11)
        dt = float(exposed[0]["dt_s"])
        wet = math.fsum(float(r["leaf_volume_m3"]) for r in select(transport, step))
        assert math.isclose(wet, volume, rel_tol=1.e-11)
        ledger = {r["quantity"]: float(r["inward"]) for r in select(history, step)}
        for key, unit in (("mass", "kg_s"), ("momentum_x", "N"), ("momentum_y", "N"),
                          ("momentum_z", "N"), ("energy", "W")):
            delta = dt * math.fsum(float(r[key + "_in_" + unit]) for r in exposed)
            actual = ledger[key] - previous.get(key, 0.)
            assert math.isclose(actual, delta, rel_tol=1.e-10, abs_tol=1.e-19), (step, key)
        previous = ledger
    end = {r["quantity"]: r for r in select(history, end_step)}
    assert math.isclose(float(end["mass"]["initial"]), initial, rel_tol=1.e-11)
    assert float(end["H2"]["chemistry"]) < 0.
    for key, tol in (("mass", 1.e-17), ("momentum_x", 1.e-16), ("momentum_y", 1.e-16),
                     ("momentum_z", 1.e-16), ("energy", 1.e-11), ("H2", 1.e-17)):
        assert abs(float(end[key]["error"])) < tol, (key, end[key])
    if (work / "projection").exists():
        row, = table(work / "projection/sources.csv")
        assert math.isclose(float(row["volume_m3"]), volume, rel_tol=1.e-11)
        assert math.isclose(float(row["mass_kg"]), float(end["mass"]["current"]), rel_tol=1.e-11)
        assert math.isclose(float(row["species_mass_kg"]), float(end["H2"]["current"]), rel_tol=1.e-11)
    for subdir in (f"Restart/s{end_step}", f"plt{end_step}"):
        def entries(base):
            return {p.relative_to(base) for p in (base / subdir).rglob("*") if p.is_file()}

        files = entries(live)
        assert files and files == entries(resumed)
        for path in files:
            # MPI can reassign chemistry batches after restart. The rank
            # accounts contain partial sums, not individual physical states.
            if not path.name.startswith("account_"):
                assert (live / path).read_bytes() == (resumed / path).read_bytes(), path
    for name in ("balance.csv", "transport.csv", "surface.csv", "port_exchange.csv"):
        left = [r for r in table(live / name) if int(r["step"]) > checkpoint]
        right = table(resumed / name)
        assert left and len(left) == len(right)
        for a, b in zip(left, right):
            assert a.keys() == b.keys()
            for key in a:
                if key in ("chemistry", "error"):
                    assert math.isclose(float(a[key]), float(b[key]), rel_tol=1.e-12, abs_tol=1.e-27)
                else:
                    assert a[key] == b[key], (name, key, a[key], b[key])
    print("matched exposed area, accepted flux and restart after regrid", dict(area))


def run(exe, work, mechanism, launcher, subcells=False, solver="density"):
    work.mkdir(exist_ok=False)
    shutil.copyfile(mechanism, work / "hydrogen.yaml")
    area, volume = channel(work, solver)
    # Restart just before the first actual motion of the fine patch.
    checkpoint = 1 if subcells else 4
    if subcells:
        # A quarter-cell baffle spans two coarse parents. One square hole
        # removes two faces and exposes its four edges to the gas.
        path = work / "setup.json"
        deck = json.loads(path.read_text())
        deck["obstacles"]["subcells"] = "baffle.d"
        deck["amr"]["block_cells"] = 8
        deck["run"].update(steps=2*checkpoint, restart_interval=checkpoint, output_interval=checkpoint)
        plate = (2**64 - 1) ^ (0xffff << 32)
        (work / "baffle.d").write_text(
            f"HUNDUN_SUBCELLS 1 48 8 8 4 2\n23 3 3 {plate | 1 << 43:016x}\n24 3 3 {plate:016x}\n")
        path.write_text(json.dumps(deck))
        for d, count in zip("xyz", (5, 9, 31)):
            for sign in ("-", "+"):
                area["solid", d + sign] += count / 16
        volume -= 31 / 64 * 1.e-9

    def launch(name, *args):
        with (work / (name + ".log")).open("w") as log:
            subprocess.run([launcher, "-n", "2", str(exe), *args], cwd=work,
                           check=True, stdout=log, stderr=subprocess.STDOUT)

    launch("direct", "start", "setup.json", "--case", solver)
    launch("resume", "run", solver, "--restart", f"{solver}-out/Restart/s{checkpoint}",
           "--output", "continued", "--steps", str(checkpoint), "--max-dt", "8e-8",
           "--diagnostics-interval", "1", "--output-interval", str(checkpoint),
           "--restart-interval", str(checkpoint))
    view = exe.with_name("amr_view")
    if view.is_file():
        with (work / "view.log").open("w") as log:
            subprocess.run([launcher, "-n", "2", str(view), solver, "projection", "--finest",
                            "--rates", "H2", f"{solver}-out/plt{2*checkpoint}"], cwd=work, check=True,
                           stdout=log, stderr=subprocess.STDOUT)
        if subcells:
            (work / "points.txt").write_text(
                ".023875 .003625 .003625\n.023625 .003625 .003625\n.0443125 .0055 .0055\n")
            for name, flags in (("window", ["--finest", "--bounds-m", ".02025", ".00125",
                                            ".00275", ".028", ".006", ".005"]),
                                ("samples", ["--samples-only"])):
                subprocess.run([launcher, "-n", "2", str(view), "density", name, *flags,
                                "--rates", "H2", "--points", "points.txt", "density-out/plt2"],
                               cwd=work, check=True)
                assert ((work / name / "sources.csv").read_bytes() ==
                        (work / "projection/sources.csv").read_bytes())
            assert not (work / "samples/Visit").exists()
            assert ((work / "samples/probes.csv").read_bytes() ==
                    (work / "window/probes.csv").read_bytes())
            assert [float(r["FluidFraction"]) for r in table(work / "window/probes.csv")] == [1, 0, 1]
    verify(work, area, volume, checkpoint, solver)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--subcells", action="store_true")
    parser.add_argument("--solver", choices=("density", "pressure"), default="density")
    args = parser.parse_args()
    if args.subcells and args.solver == "pressure":
        parser.error("pressure uses parent-aligned marker walls")
    run(args.exe.resolve(), args.work.resolve(), args.mechanism.resolve(), args.launcher, args.subcells, args.solver)
