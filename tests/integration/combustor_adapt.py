# SPDX-License-Identifier: Apache-2.0
"""Regrid a reacting channel after an engineering-input restart (CPU AMReX)."""
import argparse
import csv
import json
import re
from pathlib import Path
import shutil
import subprocess

from combustor import inputs


def table(path):
    with path.open(newline="") as data:
        return list(csv.DictReader(data))


def check_pdf(live, resumed):
    samples = table(live / "pdf.csv")
    assert len(samples) == 8 and samples[4:] == table(resumed / "pdf.csv")
    for key in ("pdf_projection.csv", "pdf_remap.csv"):
        assert [x for x in table(live / key) if int(x["step"]) > 4] == table(resumed / key)
    assert any(int(x["cross_level"]) > 0 and int(x["continued"]) > 0 for x in samples)
    assert any(float(x["mixed_kg"]) < float(x["forced_kg"]) for x in samples)
    assert all(int(x["unresolved"]) == 0 and float(x["root_error"]) < 1e-11 for x in samples)


def run(exe, work, mechanism, launcher, solver="density", pdf=False, thermal=False):
    work.mkdir(exist_ok=False)
    shutil.copyfile(mechanism, work / "hydrogen.yaml")
    deck = inputs(solver, "hydrogen.yaml")
    if solver == "pressure":
        deck["pressure"] = dict(time_integrator="gkc")
        deck["run"]["diagnostics_interval"] = 1
    deck["mesh"] = dict(cells=[32, 4, 4], length_m=[.032, .004, .004])
    deck["initial_regions"] = [dict(lo_m=[.016, 0, 0], hi_m=[.020, .004, .004],
                                    stream="air", temperature_k=1000.)]
    if pdf:
        deck["initial_regions"][0]["hi_m"] = [.020, .002, .003]
        deck["turbulence"] = dict(model="vreman")
        deck["pdf"] = dict(fields=4, model="reactant_root_v1", seed=476,
                           fuel="H2", oxidizer="O2", c_phi="dynamic", pair_spread=.01,
                           initial_branch="lower", weak_kg_m3_s=1.e-12)
    deck["run"].update(steps=8, max_dt=8.e-8, restart_interval=4, output_interval=4)
    # Overlapping boxes form one upstream strip. A separate strip must
    # survive regrids downstream without refining the whole interval.
    adapt = dict(interval=1, hold=0, refine=.004, coarsen=.002, species_scale={"OH": 2.e-5})
    strips = [(2, 4), (3, 6), (30, 32)]
    deck["amr"] = dict(block_cells=4, adapt=adapt,
                       fine=[dict(lo_m=[lo/1000, 0, 0], hi_m=[hi/1000, .004, .004], keep=True)
                             for lo, hi in strips])
    if thermal:
        deck["amr"]["thermal_moment"] = True
    (work / "setup.json").write_text(json.dumps(deck))

    def launch(name, *args):
        with (work / (name + ".log")).open("w") as log:
            subprocess.run([launcher, "-n", "2", str(exe), *args], cwd=work,
                           check=True, stdout=log, stderr=subprocess.STDOUT)

    launch("direct", "start", "setup.json", "--case", solver)
    prepared = json.loads((work / solver / "supersonic.json").read_text())
    if solver == "pressure":
        assert prepared["solver"] == "pressure" and prepared["time_integrator"] == "gkc"
        assert prepared["chemistry"]["model"] == "constant_volume"
    native = prepared["amr"]
    assert native["adapt"] == adapt
    assert native.get("pdf") == deck.get("pdf")
    assert native.get("thermal_moment", False) == thermal
    assert native["fine"] == [dict(lower=[a, 0, 0], upper=[b, 4, 4], keep=True)
                              for a, b in strips]
    # At start each parent has eight children. Don't pay twice for the overlap.
    assert "fine_cells=768 " in (work / "direct.log").read_text()
    live = work / (solver + "-out")
    resumed = work / "continued"
    launch("resume", "run", solver, "--restart", f"{solver}-out/Restart/s4",
           "--output", "continued", "--steps", "4", "--max-dt", "8e-8",
           "--output-interval", "4", "--restart-interval", "4",
           *(["--diagnostics-interval", "1"] if solver == "pressure" else []))
    if pdf:
        check_pdf(live, resumed)
    if solver == "pressure":
        full = table(live / "pressure.csv")
        assert len(full) == 8 and full[4:] == table(resumed / "pressure.csv")
        assert all(float(row["eos_relative"]) <= 2.e-12 for row in full)
        if thermal and pdf:
            # At regrid the unused material trace alternated between feasible
            # and infeasible, changing the upwind energy flux every sweep.
            assert all(int(row["halvings"]) == 0 for row in full[4:])
        assert all(abs(float(row["error"])) < 1.e-15 for row in table(live / "balance.csv"))
        assert sum(int(row["active_half_steps"]) for row in table(live / "chemistry.csv")) > 0
    first = table(live / "regrid.csv")
    second = table(resumed / "regrid.csv")
    assert [int(r["step"]) for r in first] == list(range(9))
    assert [int(r["step"]) for r in second] == list(range(5, 9))
    assert len({r["coverage"] for r in second + [first[4]]}) > 1
    for a, b in zip(first[5:], second):
        for key in ("time_s", "coverage", "blocks", "revision"):
            assert a[key] == b[key], (key, a[key], b[key])
    for folder in (live, resumed):
        assert (folder / "plt8/Hundun").is_file()
        assert (folder / "Restart/s8/manifest").is_file()
        boxes = (folder / "Restart/s8/State_1_H").read_text().split("FabOnDisk:")[0]
        present = set()
        for a, b in re.findall(r"\(\(([\d,]+)\) \(([\d,]+)\) \(0,0,0\)\)", boxes):
            lo, hi = (list(map(int, values.split(","))) for values in (a, b))
            for x in range(lo[0], hi[0] + 1):
                for y in range(lo[1], hi[1] + 1):
                    for z in range(lo[2], hi[2] + 1):
                        assert (x, y, z) not in present
                        present.add((x, y, z))
        assert all((x, y, z) in present for a, b in strips for x in range(2*a, 2*b)
                   for y in range(8) for z in range(8))
        assert len(present) < 32*4*4*8
    states = sorted((live / "Restart/s8").glob("State_*_D_*"))
    assert states and any(p.name.startswith("State_1_") for p in states)
    for state in states:
        assert state.read_bytes() == (resumed / "Restart/s8" / state.name).read_bytes()
    print("matched", len(states), "AMReX state files across regrid and restart")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--solver", choices=("pressure", "density"), default="density")
    parser.add_argument("--pdf", action="store_true", help="include LES and four dynamic TCR samples")
    parser.add_argument("--thermal", action="store_true", help="transport signed thermal energy")
    args = parser.parse_args()
    run(args.exe.resolve(), args.work.resolve(), args.mechanism.resolve(), args.launcher, args.solver, args.pdf, args.thermal)
