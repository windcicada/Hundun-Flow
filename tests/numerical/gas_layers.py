# SPDX-License-Identifier: Apache-2.0
"""Exercise an isobaric contact through an AMR face, restart and legacy export."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile

# Zero closure on the cold side. Three partial densities can sum to one ulp above rho.
P = 3.*((8314.46261815324/21.)*450.)
U = 75.
NC = 48


def table():
    lines = ["HUNDUN_THERMOPHYSICS_V1", "temperature_bounds 100 4000",
             "temperature_inversion 1e-12 64", "closed_mass_newton 1e-12 32 0.2",
             "species_count 4"]
    for name, weight, heat in (("light_a", 21, 3.5), ("light_b", 21, 3.5),
                               ("light_c", 21, 3.5), ("heavy", 35, 4.25)):
        lines += [f"species {name}", f"molecular_weight {weight}", "temperature_switch 1000",
                  f"nasa7_low {heat} 0 0 0 0 0 0", f"nasa7_high {heat} 0 0 0 0 0 0",
                  "transport_constant 1.8e-5 0.026", "end_species"]
    return "\n".join(lines + ["end", ""])


def state(t, y):
    return dict(pressure_pa=P, temperature_k=t, velocity_m_s=[U, 0., 0.],
                mass_fractions={"light_a": .2*y, "light_b": .4*y,
                                "light_c": .4*y, "heavy": 1.-y})


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def check(folder):
    stats = rows(folder / "streams.csv")
    peak = max(abs(float(r[k])/P-1) for r in stats for k in ("p_min", "p_max"))
    require(peak < 1.e-10, "contact pressure")
    for r in stats:
        require(float(r["Y_min"]) >= 0 and float(r["Y_max"]) <= 1, "species bounds")
        require(float(r["volume_defect"]) <= 1.e-11, "volume partition")
        for side in ("min", "max"):
            require(abs(float(r["u_"+side])-U) < 1.e-8, "common velocity")
            for j, temp in enumerate((900., 450.)):
                require(abs(float(r[f"T{j}_{side}"])-temp) < 1.e-7, "thermal state")
        for j, temp, w in ((0, 900., 35.), (1, 450., 21.)):
            mass = .5*P*w/(8314.46261815324*temp)
            require(abs(float(r[f"m{j}_kg"])/mass-1) < 1.e-10, "phase inventory")
    budget = rows(folder / "balance.csv")
    require(budget and all(abs(float(r["error"])) < 1.e-10*max(1., abs(float(r["initial"])))
                           for r in budget), "global budget")
    return stats[-1], peak


def test(work, args):
    case, out, resume, view = (work / key for key in ("in", "out", "resume", "view"))
    case.mkdir()
    (case / "gas.d").write_text(table())
    setup = dict(solver="all_speed", units="SI", closure="heavy", thermo="gas.d",
                 cells=[NC, 1, 1], length_m=[1., 1., 1.], cfl=.4, scheme="muscl",
                 initial=state(900., 0.),
                 regions=[dict(lo_m=[.25, 0., 0.], hi_m=[.75, 1., 1.], state=state(450., 1.))],
                 boundaries={"x-": {"type": "periodic"}, "x+": {"type": "periodic"}},
                 amr=dict(block_cells=12, kapila=dict(regions=[0, 1]),
                          fine=dict(lower=[12, 0, 0], upper=[36, 1, 1])))
    (case / "supersonic.json").write_text(json.dumps(setup))
    binary, exporter = str(args.binary.resolve()), str(args.viewer.resolve())

    def run(ranks, target, steps, restart=None):
        cmd = [args.launcher, "-n", str(ranks), binary, "run", str(case), "--output", str(target),
               "--steps", str(steps), "--restart-interval", "0" if restart else "6",
               "--output-interval", "8", "--monitor-interval", "1", "--diagnostics-interval", "1"]
        if restart:
            cmd += ["--restart", str(restart)]
        subprocess.run(cmd, check=True)
        return check(target)

    a, peak = run(2, out, 8)
    b, _ = run(1, resume, 2, out / "Restart" / "s6")
    require(a["step"] == b["step"] == "8" and a["time_s"] == b["time_s"], "restart time")
    for k in a:
        require(math.isclose(float(a[k]), float(b[k]), abs_tol=1.e-12, rel_tol=1.e-12),
                "restart "+k)
    xyz = work / "xyz"
    xyz.write_text("0.251 0.5 0.5\n0.752 0.5 0.5\n0.5 0.5 0.5\n")
    subprocess.run([args.launcher, "-n", "2", exporter, str(case), str(view),
                    "--points", str(xyz), str(out / "plt8")], check=True)
    sample = rows(view / "probes.csv")
    require([int(r["AMRLevel"]) for r in sample] == [1, 0, 1], "probe levels")
    # This pure stream has three independent species and no heavy gas.
    for name, expected in (("light_a", .2), ("light_b", .4), ("light_c", .4), ("heavy", 0.)):
        value = float(sample[2]["Y_"+name])
        require(value >= 0. and abs(value-expected) < 1.e-13, "zero closure "+name)
    for r in sample[:2]:
        require(0. < float(r["Alpha0"]) < 1., "nontrivial transport through a level face")
        require(abs(float(r["Pressure"])/P-1.) < 1.e-10, "probe pressure")
    index = (view / "Visit" / "solution.visit").read_text().splitlines()
    require(len(index) == 4 and index[0] == "!NBLOCKS 2" and
            float(index[1].split()[1]) == float(a["time_s"]) and
            all((view / "Visit" / item).is_file() for item in index[2:]), "VisIt index")
    print(f"Gas layers: 8 steps, restart 2 to 1 rank, three probes, max abs(dp/p)={peak:.4e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("viewer", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    with tempfile.TemporaryDirectory() as folder:
        test(Path(folder), parser.parse_args())
