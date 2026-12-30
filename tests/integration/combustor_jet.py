# SPDX-License-Identifier: Apache-2.0
"""Reacting channel with transverse injection, resolved ribs and an isothermal wall."""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess

from combustor import inputs


def channel(root, scheme):
    spec = inputs("density", "hydrogen.yaml")
    nx, ny, nz = 64, 24, 16
    spec["mesh"] = dict(cells=[nx, ny, nz], length_m=[.064, .024, .016])
    wet = bytes(not ((24 <= x < 29 and y < 3) or (44 <= x < 48 and y < 2))
                for z in range(nz) for y in range(ny) for x in range(nx))
    (root / "ribs.d").write_bytes(wet)
    spec["obstacles"] = dict(type="no_slip", file="ribs.d")
    spec["internal_walls"] = dict(temperature_k=825.)
    spec["streams"] = dict(
        air=dict(basis="mass", composition=dict(O2=.24, H2O=.1, N2=.66)),
        fuel=dict(basis="mass", composition=dict(H2=1.), combustibles=["H2"]),
        pilot=dict(basis="mass", composition=dict(H2=.013, O2=.23, H2O=.1, N2=.657),
                   combustibles=["H2"]))
    air = dict(stream="air", temperature_k=960., pressure_pa=101325.,
               velocity_m_s=[1140., 0., 0.])
    spec["initial"] = air
    spec["initial_regions"] = [
        dict(lo_m=[.012, 0., .005], hi_m=[.020, .004, .011],
             temperature_k=1500., stream="pilot")]
    jet = dict(stream="fuel", mass_flow_rate_kg_per_s=1.6e-4, temperature_k=720.,
               direction=[0., 1., 0.])
    window = dict(zone=17, lo_m=[.012, .006], hi_m=[.016, .010], state=jet)
    spec["boundaries"].update({
        "x-": dict(type="inlet", state=air),
        "x+": dict(type="pressure_outlet", backflow=dict(air, velocity_m_s=[-1., 0., 0.])),
        "y-": dict(type="no_slip", patches=[window]),
        "y+": dict(type="no_slip", temperature_k=850.)})
    spec["turbulence"] = dict(model="vreman", turbulent_prandtl=.9)
    spec["transport"] = dict(model="mixture", species_diffusion="mixture_averaged",
                             turbulent_schmidt=.7)
    if scheme:
        spec["density"] = dict(scheme=scheme)
    spec["run"].update(steps=6, max_dt=4.e-8, diagnostics_interval=1,
                       restart_interval=3, output_interval=3, output="../out")
    (root / "setup.json").write_text(json.dumps(spec, indent=2) + "\n")


def rows(name):
    with name.open(newline="") as fp:
        return list(csv.DictReader(fp))


def verify(root):
    case, output = root / "case", root / "out"
    native = json.loads((case / "supersonic.json").read_bytes())
    meta = json.loads((case / "material.json").read_bytes())
    assert native["scheme"] == "teno" and native["solver"] == "supersonic"
    assert meta["density"]["scheme"] == native["scheme"]
    assert meta["turbulence"]["model"] == "vreman" and meta["fluid"]["cells"] == 24208
    assert math.isclose(meta["startup"]["metered_in_kg_s"], 1.6e-4)
    apertures = [r for r in rows(output / "port_exchange.csv") if r["face"] == "y-"]
    assert len(apertures) == 12
    for row in apertures:
        expected = 1.6e-4 if int(row["patch"]) else 0.
        assert math.isclose(float(row["mass_kg_s"]), expected, rel_tol=1.e-11, abs_tol=1.e-17)
        assert math.isclose(math.fsum(float(v) for k, v in row.items() if k.startswith("Y_")),
                            expected, rel_tol=1.e-10, abs_tol=1.e-17)
        if not expected:
            assert abs(float(row["energy_W"])) < 1.e-12
    for row in rows(output / "surface.csv"):
        if row["wall_pressure_Pa"]:
            assert float(row["wall_pressure_Pa"]) >= 0.
        if row["location"] == "solid":
            assert abs(float(row["mass_in_kg_s"])) < 1.e-17
    for row in rows(output / "balance.csv"):
        scale = sum(abs(float(row[k])) for k in ("initial", "current", "inward", "chemistry"))
        assert abs(float(row["error"])) <= 1.e-10 * max(1.e-12, scale)
    report = rows(output / "teno.csv")
    assert len(report) == 6
    assert all(int(row["smooth"]) > int(row["integrated"]) > 0 for row in report)
    assert any(int(row["shared"]) > int(row["shared_lower"]) > 0 for row in report)
    assert any(float(r["max_mu_t_Pa_s"]) > 0 for r in rows(output / "kinetic.csv"))
    assert any(float(r["rhs"]) > 0 for r in rows(output / "chemistry.csv"))
    print("Resolved ribs, metered jet, high-order stencils and reacting LES verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    args = parser.parse_args()
    args.work.mkdir()
    shutil.copyfile(args.mechanism, args.work / "hydrogen.yaml")
    channel(args.work, "teno")
    with (args.work / "start.log").open("w") as log:
        subprocess.run([args.launcher, "-n", "8", str(args.exe.resolve()), "start", "setup.json",
                        "--case", "case"], cwd=args.work, stdout=log, stderr=subprocess.STDOUT, check=True)
    verify(args.work)
