# SPDX-License-Identifier: Apache-2.0
"""Metered rotation across a tilted plane and a recessed, oblique side jet."""
import csv
import json
import math
from pathlib import Path
import sys

from combustor_blocks import H, NX, NY, NZ
from combustor_inner import setup


def generate(root, mechanism):
    setup(root, mechanism)
    # Opposite radial offsets on the same tilted supply plane.
    path = root / "block0.vtk"
    labels = [-5] * (NX * NY * NZ)
    labels[NX], labels[2*NX] = 51, 52
    with path.open("a", encoding="ascii") as f:
        print("SCALARS Ring int 1\nLOOKUP_TABLE default", file=f)
        print(*labels, file=f)
    path = root / "mesh.json"
    mesh = json.loads(path.read_bytes())
    mesh["blocks"][0]["faces"]["i-"] = "Ring"
    path.write_text(json.dumps(mesh, indent=2), encoding="utf-8")
    case = json.loads((root / "input.json").read_bytes())
    zones = case["boundaries"]["zones"]
    main = zones[0]["state"]
    rate = main["mass_flow_rate_kg_per_s"] / 33
    main["mass_flow_rate_kg_per_s"] -= 2 * rate
    law = dict(type="solid_body", center_m=[-10*H, 7.5*H, 2.5*H], axis=[3., 4., 0.],
               radius_m=2.5*H, tangential_to_normal=.75)
    jet = next(z["state"] for z in zones if z["name"] == "cross")
    # Side j+ at (3,3,2). The twist -z projects onto (-e-z)/2,
    # where e=(-.8,.6,0). This face is opposite a remote solid.
    jet["direction"] = dict(law, center_m=[-17.5*H, 35*H, 12.5*H])
    feed = dict(main, mass_flow_rate_kg_per_s=2*rate, direction=law)
    zones.append(dict(name="ring", markers=[51, 52], type="inlet", state=feed))
    (root / "input.json").write_text(json.dumps(case, indent=2), encoding="utf-8")

    # Independent constant directions. Split the ring so equal and
    # opposite transverse impulses can be checked individually.
    zones.pop()
    for sign, name, marker in ((-1, "lo", 51), (1, "hi", 52)):
        fixed = dict(main, mass_flow_rate_kg_per_s=rate, direction=[.48, .64, sign*.60])
        zones.append(dict(name=name, markers=[marker], type="inlet", state=fixed))
    k = math.sqrt(.5)
    jet["direction"] = [.8*k + .3, -.6*k - .225, k - .375]
    (root / "fixed.json").write_text(json.dumps(case, indent=2), encoding="utf-8")


def check(run, fixed):
    # Split and merged regions have different port IDs. Compare accepted
    # fluxes, including the stage averages of kinetic energy, by face name.
    def rates(folder):
        with (folder / "port_exchange.csv").open() as f:
            return {(int(r["step"]), r["face"]): r for r in csv.DictReader(f)}

    active, ref = rates(run), rates(fixed)
    for step in (1, 2):
        ring, lo, hi = active[step, "ring"], ref[step, "lo"], ref[step, "hi"]
        assert float(lo["z_N"]) < 0. < float(hi["z_N"])
        angular = 2.5*H*(float(hi["z_N"]) - float(lo["z_N"]))
        assert angular > 0.
        for field in ("mass_kg_s", "x_N", "y_N", "z_N", "energy_W", "Y_O2_kg_s", "Y_H2_kg_s"):
            assert math.isclose(float(ring[field]), float(lo[field]) + float(hi[field]),
                                rel_tol=5.e-13, abs_tol=1.e-17)
            assert math.isclose(float(active[step, "cross"][field]), float(ref[step, "cross"][field]),
                                rel_tol=5.e-13, abs_tol=1.e-17)
        assert abs(float(ring["mass_kg_s"]) - 8.e-4/33) < 1.e-17
        if ring["sample"] == "pressure_step":
            # Only for a single accepted trace. <u^2> need not equal <u>^2.
            rt = 8314.46261815324 * 600. * (.23/31.998 + .77/28.014)
            for face in (lo, hi):
                m = float(face["mass_kg_s"])
                un = abs(float(face["z_N"])) / (.75*m)
                thrust = .6*float(face["x_N"]) + .8*float(face["y_N"])
                assert math.isclose(un*(thrust - m*un), m*rt, rel_tol=1.e-12)
        for rank in (0, 1):
            name = f"Visit/s{step}r{rank}.vtk"
            assert (run/name).read_bytes() == (fixed/name).read_bytes()
        print("PASS", ring["sample"], step, "axial angular momentum rate N m", angular)


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "check":
        check(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        generate(Path(sys.argv[1]), Path(sys.argv[2]))
