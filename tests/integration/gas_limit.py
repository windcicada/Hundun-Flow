# SPDX-License-Identifier: Apache-2.0
"""Trace independent acoustic and transport maxima on a reacting MPI mesh."""
import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess

from combustor import inputs, prepare


def run(exe, work, mechanism, launcher):
    work.mkdir(exist_ok=False)
    shutil.copyfile(mechanism, work / "hydrogen.yaml")
    deck = inputs("density", "hydrogen.yaml")
    deck["mesh"] = dict(cells=[24, 4, 4], length_m=[.024, .004, .004])
    deck["initial_regions"] = [
        dict(lo_m=[.002, 0, 0], hi_m=[.005, .004, .004], stream="air", temperature_k=650.),
        dict(lo_m=[.018, 0, 0], hi_m=[.020, .004, .004], stream="premix", temperature_k=1650.)]
    native = prepare(exe, work, deck) / "supersonic.json"
    state = json.loads(native.read_text())
    # Independent fast and hot regions on opposite sides of the partition.
    state["regions"][0]["state"]["velocity_m_s"] = [132., 0., 0.]
    native.write_text(json.dumps(state))

    def launch(name, ranks, steps, cap, *flags):
        path = work / (name + ".log")
        with path.open("w") as log:
            subprocess.run([launcher, "-n", str(ranks), str(exe), "run", "density",
                            "--output", name, "--steps", str(steps), "--max-dt", str(cap),
                            "--output-interval", "1", "--restart-interval", "1",
                            "--monitor-interval", "1", "--diagnostics-interval", "1", *flags],
                           cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)
        return [dict(t.split("=", 1) for t in line.split()[2:])
                for line in path.read_text().splitlines() if line.startswith("GAS limit ")]

    plain = launch("plain", 2, 2, 5e-7)
    assert not plain
    direct = launch("trace", 2, 2, 5e-7, "--trace-stages")
    short = launch("short", 1, 2, 5e-8, "--trace-stages", "--until", "7.5e-8")
    resumed = launch("continued", 2, 1, 5e-7, "--trace-stages", "--restart", "plain/Restart/s1")
    assert [r["first"] for r in direct + short] == ["cfl", "cfl", "input", "end"]
    assert resumed == direct[1:]
    for r in direct + short:
        rate = sum(float(r[k + "_per_s"]) for k in ("advective", "acoustic", "diffusion"))
        target = float(r["cfl_target"])
        assert math.isclose(rate * float(r["cfl_dt_s"]), target, rel_tol=1e-12)
        assert math.isclose(float(r["no_sound_per_s"]) * float(r["no_sound_dt_s"]),
                            target, rel_tol=1e-12)
        dt = min(float(r[k]) for k in ("cfl_dt_s", "input_s", "remaining_s"))
        assert float(r["dt_s"]) == math.ldexp(dt, -int(r["retries"]))
    for r in (direct[0], short[0]):
        assert r["cell"] == "18,0,0" and r["no_sound_cell"] == "2,0,0"
        assert math.isclose(float(r["advective_per_s"]), 12000., rel_tol=1e-12)
        assert float(r["no_sound_per_s"]) > 132000.
        assert float(r["diffusion_per_s"]) > 0.
    for k in ("cfl_dt_s", "no_sound_dt_s"):
        assert direct[0][k] == short[0][k]
    for folder in ("trace", "continued"):
        expected = work / "plain/Restart/s2"
        actual = work / folder / "Restart/s2"
        files = sorted(p.relative_to(expected) for p in expected.rglob("*") if p.is_file())
        assert files and files == sorted(p.relative_to(actual) for p in actual.rglob("*") if p.is_file())
        for p in files:
            assert (expected/p).read_bytes() == (actual/p).read_bytes(), p
        for rank in range(2):
            field = Path("Visit") / ("s2r%d.vtk" % rank)
            assert (work/"plain"/field).read_bytes() == (work/folder/field).read_bytes()
    print("Fixed-grid limits, MPI ownership, accepted steps and restart match")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    args = parser.parse_args()
    run(args.exe.resolve(), args.work.resolve(), args.mechanism.resolve(), args.launcher)
