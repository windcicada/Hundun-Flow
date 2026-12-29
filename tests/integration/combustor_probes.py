# SPDX-License-Identifier: Apache-2.0
"""Verify online point samples against the tilted two-block cell fields."""
import argparse
import csv
import json
from pathlib import Path
import sys


# Two cell centres and a point on the join, counted by the lower rank.
CELLS = [(0, 1, 2, 1), (1, 1, 2, 1), (0, 2, 3, 1)]
POINTS = [[t/4096 for t in xyz] for xyz in
          [(-11.5, 18., 7.5), (-37.5, 37.5, 7.5), (-14.5, 26.5, 7.5)]]


def configure(path):
    s = json.loads(path.read_bytes())
    pressure = s["solver"] == "pressure"
    s["sampling"] = dict(points_m=POINTS, first_step=1 if pressure else 2,
                         output_interval=3 if pressure else 1)
    s["run"].update(steps=3, end_time_s=2.35e-7, max_dt=1.e-7, diagnostics_interval=1,
                    output_interval=1, restart_interval=2)
    path.write_text(json.dumps(s, indent=2)+"\n", encoding="utf-8")


def rows(p):
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def verify(case, run, resumed):
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from tools.combustor_fields import inventory
    material = json.loads((case / "material.json").read_bytes())
    plan = material["sampling"]
    assert plan["points_m"] == POINTS
    first = plan["first_step"]
    names = ["rho_kg_m3", "u_m_s", "v_m_s", "w_m_s", "p_pa", "T_K", "rhoE_J_m3"]
    species = material["species"]
    names.extend("Y_"+name for name in species)
    dt = [float(line["dt_s"]) for line in rows(run / "residual.csv")]
    assert len(dt) == 3 and dt[-1] < dt[0]
    history = []
    centres = {}
    for step in range(first, 4):
        values = {}

        def read(ijk, fields):
            for i, (owner, *cell) in enumerate(CELLS):
                if owner != fields["partition"]:
                    continue
                (p,) = np.flatnonzero(np.all(np.asarray(ijk).T == cell, axis=1))
                centres[i] = fields["xyz_m"][p]
                values[i] = [fields["density_kg_m3"][p], *fields["velocity_m_s"][p],
                             fields["pressure_pa"][p], fields["temperature_k"][p],
                             fields["total_energy_j_m3"][p],
                             *(fields["mass_fractions"][k][p] for k in species)]
        state = inventory(case, run, step, on_piece=read)
        assert state["input_check"] == "matched"
        history.append([values[i] for i in range(len(CELLS))])
    raw, stats = [rows(run / path) for path in ("probes.csv", "probe_stats.csv")]
    assert len(raw) == len(stats) == (1 if plan["output_interval"] == 3 else 2)*len(CELLS)
    seen = set()
    for point, moments in zip(raw, stats):
        i, step = int(point["id"]), int(point["step"])
        assert step == int(moments["step"]) and i == int(moments["id"])
        assert first <= step <= 3 and (step, i) not in seen
        seen.add((step, i))
        assert int(point["level"]) == 0
        assert tuple(int(point[k]) for k in ("rank", "i", "j", "k")) == CELLS[i]
        assert [float(point[d+"_m"]) for d in "xyz"] == POINTS[i]
        np.testing.assert_allclose([float(point["c"+d+"_m"]) for d in "xyz"],
                                   centres[i], rtol=0., atol=1e-16)
        assert float(point["dt_s"]) == dt[step-1]
        n = step+1-first
        assert int(moments["count"]) == n
        x = np.array(history[:n], dtype=np.longdouble)[:, i]
        np.testing.assert_array_equal([float(point[k]) for k in names], x[-1])
        w = np.array(dt[first-1:step], dtype=np.longdouble)
        for prefix, weights, key in [("", w, "elapsed_s"), ("favre_", w*x[:, 0], "rho_time_kg_s_m3")]:
            np.testing.assert_allclose(float(moments[key]), weights.sum(), rtol=5e-15)
            y = x[0] + np.average(x-x[0], axis=0, weights=weights)
            var = np.average((x-y)**2, axis=0, weights=weights)
            avg = "mean_" if not prefix else prefix
            np.testing.assert_allclose([float(moments[avg+k]) for k in names], y, rtol=5e-14)
            np.testing.assert_allclose([float(moments[prefix+"variance_"+k]) for k in names], var,
                                       rtol=1e-9, atol=1e-24)
    for path in ("probes.csv", "probe_stats.csv"):
        assert rows(resumed/path) == [r for r in rows(run/path) if r["step"] == "3"]
    filename = "Restart/s3/probes.dat"
    assert (run/filename).read_bytes() == (resumed/filename).read_bytes()
    print(material["solver"], len(raw), "samples written per table,", 4-first,
          "accepted states per point, dt(s)", dt[first-1:])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="command", required=True)
    commands.add_parser("configure").add_argument("input", type=Path)
    test = commands.add_parser("check")
    for key in ("case", "run", "resumed"):
        test.add_argument(key, type=Path)
    args = cli.parse_args()
    if args.command == "configure":
        configure(args.input)
    else:
        verify(args.case, args.run, args.resumed)
