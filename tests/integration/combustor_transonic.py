# SPDX-License-Identifier: Apache-2.0
"""One pulse crossing the throat of a smooth planar nozzle."""
import csv
import math
import json
from pathlib import Path
import sys
from combustor_shock import Y, G, P, V, T

N, H, D = 48, 1./1024., .08
STEPS = 120
PI = math.pi
SOUND = math.sqrt(G)*V
DT = D*H/SOUND


def area(x):
    return 1.+.04*math.cos(PI*x)**2


def point(x, y):
    # Isentropic area law on the subsonic branch, with a compact
    # pressure disturbance. The actual gas evolves in 3D curved cells.
    def flow(m):
        return m*(1.+(G-1.)*.5*m*m)**(-.5*(G+1.)/(G-1.))

    lo, hi = 0., .91
    target = flow(hi)/area(x)
    for _ in range(60):
        m = (lo+hi)/2.
        if flow(m) < target:
            lo = m
        else:
            hi = m
    te = 1./(1.+.5*(G-1.)*m*m)
    u = SOUND*math.sqrt(te)*m
    uy = -u*y*.04*PI*math.sin(2*PI*x)/N
    r = (x-.32)/.1
    pulse = 1.+1.8*math.cos(PI*.5*r)**2 if abs(r)<1. else 1.
    return (P*te**(G/(G-1.))*pulse, T*te*pulse**((G-1.)/G), u, uy)


def generate(where, mechanism, *, initial=point):
    where.mkdir()
    blocks = []
    nx = N//2
    for rank in range(2):
        name = f"part{rank}.vtk"
        blocks.append(dict(file=name, faces={"i-": -5} if not rank else {"i+": -7}))
        with (where/name).open("w") as f:
            print("# vtk DataFile Version 3.0\nCurved nozzle\nASCII\nDATASET STRUCTURED_GRID", file=f)
            print("DIMENSIONS", nx+1, 5, 3, "\nPOINTS", (nx+1)*15, "double", file=f)
            for k in range(3):
                for j in range(5):
                    for i in range(nx+1):
                        x = (rank*nx+i)/N
                        print(x*N*H, area(x)*1.5*(j-2)*H, 8*k*H, file=f)
            cells = [initial((rank*nx+i+.5)/N, 1.5*(j-1.5)) for j in range(4) for i in range(nx)]*2
            assert max(math.hypot(u, v)/(SOUND*math.sqrt(t/T)) for _,t,u,v in cells) < 1.
            print("CELL_DATA",len(cells), file=f)

            def scalar(key, seq):
                print("SCALARS", key, "double 1\nLOOKUP_TABLE default\n", *seq, file=f)

            scalar("P", (v[0] for v in cells))
            scalar("T", (v[1] for v in cells))
            print("VECTORS U double", file=f)
            for _, _, u, v in cells:
                print(u, v, 0., file=f)
            for key in Y:
                scalar("Y_"+key, [int(key == "AR")]*len(cells))
    mesh = dict(length_unit="m", all_fluid=True, blocks=blocks, interfaces=[
        [dict(block=0, side="i+"), dict(block=1, side="i-")]])
    (where/"mesh.json").write_text(json.dumps(mesh, indent=2))
    cols = dict(pressure_pa="P", temperature_k="T", velocity_m_s="U",
                mass_fractions={k: "Y_"+k for k in Y})
    p, t, u, _ = initial(0.,0.)
    gas = dict(stream="gas", pressure_pa=p, temperature_k=t, velocity_m_s=[u,0.,0.])
    end = dict(stream="gas", pressure_pa=p, temperature_k=t)
    setup = dict(units="SI", solver="pressure", mesh=dict(blocks_file="mesh.json"),
                 mechanism=dict(file=str(mechanism.resolve()), phase="ohmech", closure="AR"),
                 streams=dict(gas=dict(basis="mass", composition=dict(AR=1.))),
                 initial=gas, initial_field=dict(cell_data=cols), reconstruction="linear",
                 boundaries=dict(remainder="slip", zones=[
                     dict(name="left", markers=[-5], type="inlet", state=gas),
                     dict(name="right", markers=[-7], type="pressure_outlet", backflow=end)]),
                 chemistry=dict(model="none"), transport=dict(model="inviscid"),
                 pressure=dict(time_integrator="gkc", flux="hybrid"),
                 run=dict(output="../result", steps=STEPS, max_dt=DT,
                          diagnostics_interval=10, restart_interval=60, output_interval=10))
    (where/"pulse.json").write_text(json.dumps(setup, indent=2)+"\n")


def inspect(case, run):
    import numpy as np
    from combustor_fields import inventory
    profile = []
    at = (N//2-.5)*H
    for step in range(10, STEPS+1, 10):
        mach = []
        ends = []

        def collect(_, fields):
            x = fields["xyz_m"][:, 0]
            temp = fields["temperature_k"]
            ma = fields["velocity_m_s"][:, 0]/(SOUND*np.sqrt(temp/T))
            mach.extend(ma[np.abs(x-at) < .05*H])
            ends.extend(ma[(x < H) | (x > (N-1)*H)])

        frame = inventory(case, run, step=step, on_piece=collect)
        assert frame["cells"] == 8*N and frame["input_check"] == "matched"
        assert len(mach) == 8 and len(ends) == 16
        assert math.isclose(frame["time_s"], DT*step, rel_tol=2.e-13)
        profile.append((min(mach), sum(mach)/8, max(mach)))
        print(step, "throat [min,mean,max]", *(round(float(v),6) for v in profile[-1]),
              "peak boundary Mach", round(float(max(ends)),6))
        assert min(ends) > 0. and max(ends) < 1.
    lo, mean, hi = np.asarray(profile).T
    assert hi[0] < 1. and lo.max() > 1. and hi[-1] < 1.
    assert np.count_nonzero(np.diff(mean > 1.)) == 2
    with (run/"balance.csv").open() as f:
        end = [r for r in csv.DictReader(f) if r["quantity"] in ("mass","energy","momentum_x")]
    assert len(end) == 3*len(profile)
    print("max relative balance", max(abs(float(r["error"])/float(r["initial"])) for r in end))
    for row in end:
        assert abs(float(row["error"])) < 2.e-12*abs(float(row["initial"]))


if __name__ == "__main__":
    if sys.argv[1] == "check":
        inspect(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        generate(Path(sys.argv[1]), Path(sys.argv[2]))
