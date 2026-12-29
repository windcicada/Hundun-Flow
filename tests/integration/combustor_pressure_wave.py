# SPDX-License-Identifier: Apache-2.0
"""Short standing wave with a separate near-grid-scale pressure component."""
import csv
import json
import math
from pathlib import Path
import sys

# N2 at 800 K in the h2o2 / ohmech table. One grid unit is exact in FP32.
N, H, T, P = 36, 1./1024., 800., 101325.
R = 8314.46261815324/28.014
CP = R*sum(c*T**i for i, c in enumerate((
    3.298677, 1.4082404e-3, -3.963222e-6, 5.641515e-9, -2.444854e-12)))
C = math.sqrt(R*T*CP/(CP-R))
RHO = P/(R*T)
Y = "AR N2 H2O H O H2 O2 HO2 H2O2 OH".split()


def generate(where, mechanism):
    where.mkdir()
    blocks = []
    for rank in range(2):
        name = f"block{rank}.vtk"
        blocks.append(dict(file=name))
        nx = N//2
        with (where/name).open("w") as f:
            print("# vtk DataFile Version 3.0\nPressure modes\nASCII\nDATASET STRUCTURED_GRID", file=f)
            print("DIMENSIONS", nx+1, 4, 4, "\nPOINTS", (nx+1)*16, "double", file=f)
            for k in range(4):
                for j in range(4):
                    for i in range(nx+1):
                        print((rank*nx+i)*H, 8*j*H, 8*k*H, file=f)
            print("CELL_DATA", nx*9, file=f)
            x = [math.pi*(rank*nx+i+.5)/N for i in range(nx)]*9
            dp = [10.*math.cos(3*t)+.25*math.cos((N-1)*t) for t in x]

            def scalar(key, seq):
                print("SCALARS", key, "double 1\nLOOKUP_TABLE default", file=f)
                print(*seq, file=f)

            scalar("P", (P+p for p in dp))
            scalar("T", (T+p/(CP*RHO) for p in dp))
            print("VECTORS U double", file=f)
            print("0 0 0\n"*len(x), end="", file=f)
            for key in Y:
                scalar("Y_"+key, [int(key == "N2")]*len(x))
    mesh = dict(length_unit="m", all_fluid=True, blocks=blocks, interfaces=[
        [dict(block=0, side="i+"), dict(block=1, side="i-")]])
    (where/"mesh.json").write_text(json.dumps(mesh, indent=2))
    cols = dict(pressure_pa="P", temperature_k="T", velocity_m_s="U",
                mass_fractions={k: "Y_"+k for k in Y})
    setup = dict(units="SI", solver="pressure", mesh=dict(blocks_file="mesh.json"),
                 mechanism=dict(file=str(mechanism.resolve()), phase="ohmech", closure="N2"),
                 streams=dict(gas=dict(basis="mass", composition=dict(N2=1.))),
                 initial=dict(stream="gas", pressure_pa=P, temperature_k=T, velocity_m_s=[0.,0.,0.]),
                 initial_field=dict(cell_data=cols), reconstruction="linear",
                 boundaries=dict(remainder="slip", zones=[]),
                 chemistry=dict(model="none"), transport=dict(model="inviscid"),
                 run=dict(output="../result", steps=12, max_dt=.3*H/C,
                          diagnostics_interval=1, restart_interval=12, output_interval=12))
    (where/"original.json").write_text(json.dumps(setup, indent=2))
    setup["pressure"] = dict(time_integrator="midpoint")
    (where/"midpoint.json").write_text(json.dumps(setup, indent=2))
    setup["pressure"] = dict(time_integrator="gkc")
    (where/"gkc.json").write_text(json.dumps(setup, indent=2))
    setup["pressure"]["resolve_frequency_hz"] = .05/(3*setup["run"]["max_dt"])
    setup["run"].update(steps=4, max_dt=2.e-6, output_interval=4, restart_interval=2)
    (where/"band.json").write_text(json.dumps(setup, indent=2)+"\n")


def inspect(where):
    import numpy as np
    from combustor_fields import inventory
    names = ["original", "midpoint", "gkc"]
    if (where/"band.json").exists():
        names.append("band")
    for name in names:
        steps = 4 if name == "band" else 12
        q = where/name
        run = q/"start"
        coords, pressure, u = [], [], []

        def save(_, values):
            coords.extend(values["xyz_m"][:, 0])
            pressure.extend(values["pressure_pa"]-P)
            u.extend(values["velocity_m_s"][:, 0]*RHO*C)

        end = inventory(q/"plan", run, step=steps, on_piece=save)
        assert end["cells"] == 9*N and end["input_check"] == "matched"
        with (run/"balance.csv").open() as f:
            for row in csv.DictReader(f):
                if row["quantity"] in ("mass", "energy"):
                    assert abs(float(row["error"])) < 1.e-12*abs(float(row["initial"]))
        phase = 3*math.pi*end["time_s"]*C/(H*N)
        x = np.asarray(coords)*math.pi/(N*H)
        p = 2.*np.mean(pressure*np.cos(3*x))
        v = 2.*np.mean(u*np.sin(3*x))
        short = 2.*np.mean(pressure*np.cos((N-1)*x))
        amplitude = math.hypot(p, v)/10
        shift = math.atan2(v, p)-phase
        print(name, "time [s]", end["time_s"], "reference phase [rad]", phase,
              "amplitude ratio", amplitude, "phase shift [rad]", shift,
              "short pressure [Pa]", short)
        assert abs(phase-.3*math.pi) < 1.e-12
        assert abs(shift) < .03 and abs(amplitude-1.) < .05
        assert abs(short) < .25
        if name != "original":
            assert abs(amplitude-1.) < .005 and abs(shift) < .015
        if name in ("gkc", "band"):
            deck = json.loads((q/"plan"/"material.json").read_bytes())
            assert deck["pressure"]["time_integrator"] == "gkc"
            if name == "band":
                frequency = deck["pressure"]["resolve_frequency_hz"]
                assert abs(frequency*end["time_s"]-.2) < 1.e-12
            with (run/"pressure.csv").open() as f:
                rows = list(csv.DictReader(f))
            assert len(rows) == steps
            if name == "band":
                for row in rows:
                    dt = float(row["dt_s"])
                    assert math.isclose(dt, .05/frequency, rel_tol=1.e-12)
                    assert 1. < 1.25*C*dt/H < .5/(1.-math.sqrt(.5))
            for row in rows:
                assert int(row["updates"]) >= 2
                for key in ("conserved_relative", "velocity_over_sound", "eos_relative"):
                    assert 0. <= float(row[key]) <= 2.e-12
                assert abs(float(row["max_cell_continuity_kg_s"])) < 1.e-14


if __name__ == "__main__":
    if sys.argv[1] == "check":
        inspect(Path(sys.argv[2]))
    else:
        generate(Path(sys.argv[1]), Path(sys.argv[2]))
