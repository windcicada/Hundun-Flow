# SPDX-License-Identifier: Apache-2.0
"""Two tilted, unequal-area native blocks sharing one mass inlet and outlet."""
import csv
import json
from pathlib import Path
import sys

NX, NY, NZ = 6, 4, 3
H = 1.0 / 4096
U = 20.
T = 800.
P = 101325.
# Pure N2 with the standard elemental weight. The square root of the
# transverse Gram determinant is 25 H^2 (block 1 doubles the j spacing).
AREA = 25 * H**2 * NY * NZ * (1 + 2)
RHO = P * 28.014 / (8314.46261815324 * T)
RATE = RHO * U * AREA


def generate(work, gas_file, phase, joined=False):
    src = work / "grid"
    src.mkdir(parents=True)
    ranks = 1 if joined else 2
    ny = 2*NY if joined else NY
    with (src / "config").open("w") as f:
        for depth in (1, 2):
            print(f"Globals: {ranks} : {NX} {2 * NY} {NZ} 0 {depth} 1", file=f)
            for r in range(ranks):
                print(f"Domains: {r} : 2 {NX+1} 2 {ny+1} 2 {NZ+1}", file=f)
            for r in range(0 if joined else 2):
                send = (2, 1+depth) if r else (NY+2-depth, NY+1)
                recv = (NY+2, NY+1+depth) if r else (2-depth, 1)
                print("Updates: 1", r, "->", 1-r, ": 2", NX+1, *send, 2, NZ+1,
                      "-> 2", NX+1, *recv, 2, NZ+1, "ijk", file=f)
            print("Done:", file=f)
    n = (NX+2, ny+2, NZ+2)
    for r in range(ranks):
        xyz = []
        for k in range(-1, n[2]):
            for j in range(-1, n[1]):
                b = j+max(j-NY, 0) if joined else NY*r + j*(1+r)
                for i in range(-1, n[0]):
                    xyz.append((H*(3*i-4*(b+k)), H*(4*i+3*(b+k)), 5*H*k))
        with (src / f"grid_vv.{r:03d}").open("w") as f:
            print("geometry file for domain:", r, *n, 1., 0., file=f)
            for v in zip(*xyz):
                print(*v, file=f)
            sizes = []
            for i, name in enumerate(("NORTH","SOUTH","EAST","WEST","RIGHT","LEFT")):
                d = i//2
                sizes.append(n[(d+1)%3]*n[(d+2)%3])
                marker = -100 if not joined and i == 2+r else (-7, -5-r)[i] if i < 2 else 0
                print(name, file=f)
                if joined and i == 1:
                    print(*[-5-int(j>NY) for k in range(n[2]) for j in range(n[1])], file=f)
                else:
                    print(*([marker]*sizes[-1]), file=f)
            print(*([0.]*(3*(1+sum(sizes)))), file=f)
    streams = {"gas": dict(basis="mass", composition=dict(N2=1.))}
    state = dict(pressure_pa=P, temperature_k=T, stream="gas")
    metered = dict(temperature_k=T, stream="gas", direction="normal",
                   mass_flow_rate_kg_per_s=RATE)
    zones = [dict(name="inlet", markers=[-5,-6], type="inlet", state=metered),
             dict(name="outlet", markers=[-7], type="pressure_outlet", backflow=state)]
    spec = dict(solver="density", units="SI", mesh=dict(decomp="grid", all_fluid=True),
                mechanism=dict(file=str(gas_file.resolve()), phase=phase, closure="N2"),
                streams=streams, initial=dict(state, velocity_m_s=[12.,16.,0.]),
                boundaries=dict(remainder="slip",zones=zones),
                chemistry=dict(model="none"), transport=dict(model="inviscid"),
                run=dict(output="../result", steps=2, max_dt=1e-7,
                         diagnostics_interval=1, restart_interval=2, output_interval=2))
    (work / "input.json").write_text(json.dumps(spec, indent=2), encoding="utf-8")


def inspect(path):
    def rows(name):
        with (path / (name+".csv")).open() as f:
            return list(csv.DictReader(f))
    def equal(a,b,tol):
        assert abs(float(a)-b) <= tol, (a,b,tol)
    p = rows("ports")
    assert len(p) == 6
    for q in p:
        key = q["face"]
        if key != "walls":
            equal(q["area_m2"],AREA,1e-16)
        equal(q["net_in_kg_s"],{"inlet": RATE, "outlet": -RATE, "walls": 0.}[key],2e-14)
    for q in rows("port_exchange"):
        direction = {"inlet": 1., "outlet": -1., "walls": 0.}[q["face"]]
        for key, cos in zip(("x_N","y_N","z_N"),(.6,.8,0.)):
            equal(q[key],direction*cos*(P*AREA+RATE*U),5e-11)
        equal(q["Y_N2_kg_s"],direction*RATE,2e-14)
    for q in rows("balance"):
        scale = abs(float(q["initial"]))
        equal(q["current"],float(q["initial"]),1e-18 + 2e-12*scale)
    with (path/"screen").open() as f:
        keys = f.readline().split()
        end = dict(zip(keys, f.readlines()[-1].split()))
    for side in ("min","max"):
        equal(end[f"p_{side}_Pa"],P,3e-6)
        equal(end[f"T_{side}_K"],T,3e-8)
    equal(end["mass_kg"],RHO*AREA*5*H*NX,1e-18)
    assert int(end["retries"])==0
    assert int(end["shared"]) == 2*3*NX*NZ
    assert all(int(r["rank"]) in (0,1) for r in rows("transport"))
    print("PASS tilted native throughflow", "mass flow",RATE, "area",AREA,
          "pressure range",end["p_min_Pa"],end["p_max_Pa"])


if __name__ == "__main__":
    if sys.argv[1]=="generate":
        generate(Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4])
    else:
        inspect(Path(sys.argv[2]))
