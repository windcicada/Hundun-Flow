# SPDX-License-Identifier: Apache-2.0
"""Regrid a reacting channel after an engineering-input restart (CPU AMReX)."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess

from combustor import inputs


def table(path):
    with path.open(newline="") as data:
        return list(csv.DictReader(data))


def run(exe, work, mechanism, launcher):
    work.mkdir(exist_ok=False)
    shutil.copyfile(mechanism, work / "hydrogen.yaml")
    deck = inputs("density", "hydrogen.yaml")
    deck["mesh"] = dict(cells=[32, 4, 4], length_m=[.032, .004, .004])
    deck["initial_regions"] = [dict(lo_m=[.016, 0, 0], hi_m=[.020, .004, .004],
                                    stream="air", temperature_k=1000.)]
    deck["run"].update(steps=8, max_dt=8.e-8, restart_interval=4, output_interval=4)
    # Keep a small upstream strip and allow a distinct moving fine region.
    adapt = dict(interval=1, hold=0, refine=.004, coarsen=.002, species_scale={"OH": 2.e-5})
    deck["amr"] = dict(block_cells=4, adapt=adapt,
                       fine=dict(lo_m=[.002, 0, 0], hi_m=[.004, .004, .004], keep=True))
    (work / "setup.json").write_text(json.dumps(deck))

    def launch(name, *args):
        with (work / (name + ".log")).open("w") as log:
            subprocess.run([launcher, "-n", "2", str(exe), *args], cwd=work,
                           check=True, stdout=log, stderr=subprocess.STDOUT)

    launch("direct", "start", "setup.json", "--case", "density")
    native = json.loads((work / "density/supersonic.json").read_text())["amr"]
    assert native["adapt"] == adapt
    assert native["fine"] == dict(lower=[2, 0, 0], upper=[4, 4, 4], keep=True)
    live = work / "density-out"
    resumed = work / "continued"
    launch("resume", "run", "density", "--restart", "density-out/Restart/s4",
           "--output", "continued", "--steps", "4", "--max-dt", "8e-8",
           "--output-interval", "4", "--restart-interval", "4")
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
    args = parser.parse_args()
    run(args.exe.resolve(), args.work.resolve(), args.mechanism.resolve(), args.launcher)
