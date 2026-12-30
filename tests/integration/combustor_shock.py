# SPDX-License-Identifier: Apache-2.0
"""Translated Sod wave. SI units, calorically perfect argon from ohmech."""
import csv
import json
import math
from pathlib import Path
import sys

N, LENGTH, T, P = 64, .125, 1100., 101325.
Y = "AR N2 H2O H O H2 O2 HO2 H2O2 OH".split()
V = math.sqrt(T*8314.46261815324/39.95)
SHIFT, X0, END = .65, .375, .1
G = 5./3.


def generate(where, mechanism):
    where.mkdir()
    dx = LENGTH/N
    blocks = []
    for rank in range(2):
        name = f"part{rank}.vtk"
        blocks.append(dict(file=name, faces={"i-": -5} if not rank else {"i+": -7}))
        nx = N//2
        with (where/name).open("w") as f:
            print("# vtk DataFile Version 3.0\nShock tube\nASCII\nDATASET STRUCTURED_GRID", file=f)
            print("DIMENSIONS", nx+1, 3, 3, "\nPOINTS", (nx+1)*9, "double", file=f)
            for k in range(3):
                for j in range(3):
                    for i in range(nx+1):
                        print((rank*nx+i)*dx, 16*j*dx, 16*k*dx, file=f)
            left = [(rank*nx+i+.5)/N < X0 for i in range(nx)]*4
            print("CELL_DATA", len(left), file=f)

            def scalar(key, seq):
                print("SCALARS", key, "double 1\nLOOKUP_TABLE default\n", *seq, file=f)

            scalar("P", (P if v else .1*P for v in left))
            scalar("T", (T if v else .8*T for v in left))
            print("VECTORS U double", file=f)
            for _ in left:
                print(SHIFT*V, 0, 0, file=f)
            for key in Y:
                scalar("Y_"+key, [int(key == "AR")]*len(left))
    mesh = dict(length_unit="m", all_fluid=True, blocks=blocks, interfaces=[
        [dict(block=0, side="i+"), dict(block=1, side="i-")]])
    (where/"mesh.json").write_text(json.dumps(mesh, indent=2))
    cols = dict(pressure_pa="P", temperature_k="T", velocity_m_s="U",
                mass_fractions={k: "Y_"+k for k in Y})
    gas = dict(stream="gas", pressure_pa=P, temperature_k=T, velocity_m_s=[SHIFT*V,0.,0.])
    end = dict(stream='gas', pressure_pa=.1*P, temperature_k=.8*T)
    steps = 64
    setup = dict(units="SI", solver="pressure", mesh=dict(blocks_file="mesh.json"),
                 mechanism=dict(file=str(mechanism.resolve()), phase="ohmech", closure="AR"),
                 streams=dict(gas=dict(basis="mass", composition=dict(AR=1.))),
                 initial=gas, initial_field=dict(cell_data=cols), reconstruction="linear",
                 boundaries=dict(remainder="slip", zones=[
                     dict(name="left", markers=[-5], type="inlet", state=gas),
                     dict(name="right", markers=[-7], type="pressure_outlet", backflow=end)]),
                 chemistry=dict(model="none"), transport=dict(model="inviscid"),
                 pressure=dict(time_integrator="gkc", flux="hybrid"),
                 run=dict(output="../result", steps=steps, max_dt=END*LENGTH/(steps*V),
                          diagnostics_interval=1, restart_interval=steps, output_interval=steps))
    (where/"tube.json").write_text(json.dumps(setup, indent=2)+"\n")


def riemann(x, time):
    """Rarefaction on left, shock on right. Return p/p_L and locations of shock and contact."""
    import numpy as np
    cr = math.sqrt(.8*G)
    cl = math.sqrt(G)
    exponent = (G-1.)/(2*G)
    lo, hi = .1, 1.
    for _ in range(72):
        p = (lo+hi)/2
        ul = 2*cl/(G-1.)*(1.-p**exponent)
        ur = (p-.1)*math.sqrt((2./(.125*(G+1.)))/(p+.1*(G-1.)/(G+1.)))
        if ul > ur:
            lo = p
        else:
            hi = p
    w = cr*math.sqrt(1.+(G+1.)/(2.*G)*(p/.1-1.))
    s = (x-X0)/time-SHIFT
    star = ul-cl*p**exponent
    p_exact = np.where(s > w, .1, p)
    fan = np.clip(s, -cl, star)
    p_exact = np.where(s < star, ((2.-(G-1.)*fan/cl)/(G+1.))**(1/exponent), p_exact)
    return p_exact, X0+time*(w+SHIFT), X0+time*(ul+SHIFT)


def inspect(case, run):
    import numpy as np
    from combustor_fields import inventory
    states = []

    def save(_, f):
        for y in f["mass_fractions"].values():
            assert np.all((y >= 0.) & (y <= 1.))
        states.append(np.column_stack((f["xyz_m"][:, 0]/LENGTH, f["pressure_pa"]/P,
                                       f["velocity_m_s"][:, 0]/V, f["temperature_k"]/T,
                                       f["density_kg_m3"]*V**2/P)))

    frame = inventory(case, run, step=64, on_piece=save)
    assert frame["cells"] == N*4 and frame["input_check"] == "matched"
    t = frame["time_s"]*V/LENGTH
    assert abs(t-END) < 1.e-12
    a = np.concatenate(states)
    centres = a[a[:, 0].argsort()].reshape(N, 4, -1)
    assert np.max(np.ptp(centres, axis=1)) < 1.e-9
    x, p, u, temp, rho = centres.mean(axis=1).T
    assert min(temp.min(), p.min(), rho.min()) > 0.
    np.testing.assert_allclose(p, rho*temp, rtol=2.e-11)
    mach = u/np.sqrt(G*temp)
    expected, shock, contact = riemann(x, t)
    drop = p[:-1]-p[1:]
    # Restrict to the downstream side of the analytical contact.
    # Large cell differences also occur inside the expansion on coarse grids.
    stations = np.arange(1, N)/N
    front = stations[np.argmax(np.where(stations > contact, drop, -np.inf))]
    delta = N*(front-shock)
    err = np.abs(p-expected).mean()
    crossings = np.count_nonzero(np.diff(mach > 1.))
    print(run, "s", frame["time_s"], "front error [dx]", delta, "L1", err,
          "peak Mach", mach.max(), "crossings", crossings, "pmin", p.min(), "rho_min", rho.min())
    assert crossings == 2 and mach.max() > 1. and abs(delta) < 2. and err < .05
    with (run/"balance.csv").open() as f:
        end = {r["quantity"]: r for r in csv.DictReader(f) if int(r["step"]) == 64}
    for key in ("mass", "momentum_x", "energy"):
        assert abs(float(end[key]["error"])) < 2.e-12*abs(float(end[key]["initial"]))
    info = json.loads((case/"material.json").read_bytes())
    if info["solver"] == "pressure":
        assert info["pressure"]["flux"] == "hybrid"
        with (run/"pressure.csv").open() as f:
            rows = list(csv.DictReader(f))
        assert int(rows[-1]["step"]) == 64
        for r in rows:
            for key in ("conserved_relative", "velocity_over_sound", "eos_relative"):
                assert 0. <= float(r[key]) <= 2.e-12


if __name__ == "__main__":
    if sys.argv[1] == "check":
        inspect(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        generate(Path(sys.argv[1]), Path(sys.argv[2]))
