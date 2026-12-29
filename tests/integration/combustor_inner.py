# SPDX-License-Identifier: Apache-2.0
"""Two sides of one vane and a jet facing solid across a conformal join."""
import hashlib
import json
from pathlib import Path
import sys

from combustor_blocks import H, NX, NY, NZ


def mask(rank):
    # The two strips run in i. The middle of the join is blocked on
    # block 0, the upper part on block 1. The low part is open.
    return bytes(int((j, k) != ((0 if rank else NY-1), 1+rank))
                 for k in range(NZ) for j in range(NY) for _ in range(NX))


def generate(root):
    root.mkdir(parents=True, exist_ok=True)
    blocks = []
    for rank in range(2):
        path = root / f"block{rank}.vtk"
        blocks.append(dict(file=path.name, faces={"i-": -5-rank, "i+": -7}))
        wet = mask(rank)
        fields = {name: [0]*len(wet) for name in ("VaneLow", "Jet", "VaneHigh")}
        if rank == 0:
            # VTK numbers cells with i fastest. The jet points into
            # block 1, where i=3, j=0, k=2 is solid.
            fields["VaneLow"][2 + NX*(NY-1)] = 31
            fields["VaneHigh"][2 + NX*(NY-1 + 2*NY)] = 32
            fields["Jet"][3 + NX*(NY-1 + 2*NY)] = -8
        with path.open("w", encoding="ascii", newline="\n") as out:
            print("# vtk DataFile Version 3.0", file=out)
            print("Internal ports\nASCII\nDATASET STRUCTURED_GRID", file=out)
            print("DIMENSIONS", NX+1, NY+1, NZ+1, file=out)
            print("POINTS", (NX+1)*(NY+1)*(NZ+1), "double", file=out)
            for k in range(NZ+1):
                for j in range(NY+1):
                    b = rank*NY + (rank+1)*j
                    for i in range(NX+1):
                        print(H*(3*i-4*(b+k)), H*(4*i+3*(b+k)), 5*H*k, file=out)
            print("CELL_DATA", len(wet), file=out)
            print("SCALARS Fluid unsigned_char 1\nLOOKUP_TABLE default", file=out)
            print(*wet, file=out)
            for name, values in fields.items():
                print("SCALARS", name, "int 1\nLOOKUP_TABLE default", file=out)
                print(*values, file=out)
    spec = dict(length_unit="m", blocks=blocks, fluid_field="Fluid",
                internal_faces={"k+": "VaneLow", "j+": "Jet", "k-": "VaneHigh"},
                interfaces=[[dict(block=0, side="j+"), dict(block=1, side="j-")]])
    (root / "mesh.json").write_text(json.dumps(spec, indent=2), encoding="utf-8")


def setup(root, mechanism):
    """Write a complete reacting case without generated grid_vv paths."""
    import os

    generate(root)
    fuel = dict(basis="mass", composition=dict(H2=.1, N2=.9), combustibles=["H2"])
    air = dict(basis="mass", composition=dict(O2=.23, N2=.77))
    pilot = dict(fuel_stream="fuel", oxidizer_stream="air", equivalence_ratio=.85)
    initial = dict(pressure_pa=101325., temperature_k=750., stream="air")
    zones = []
    for name, stream, rate, markers in (("main", "air", 4.e-4, [-5, -6]),
                                        ("lower", "air", 7.e-6, [31]),
                                        ("upper", "fuel", 1.e-6, [32]),
                                        ("cross", "fuel", 1.5e-6, [-8])):
        inlet = dict(stream=stream, temperature_k=600., direction="normal",
                     mass_flow_rate_kg_per_s=rate)
        zones.append(dict(name=name, markers=markers, type="inlet", state=inlet))
    zones.append(dict(name="exit", markers=[-7], type="pressure_outlet",
                      response="isentropic", backflow=initial))
    profile = dict(center_m=[-13*H, 28.5*H, 7.5*H], axis=[3., 4., 0.],
                   radius_m=.0014, width_m=.00185, temperature_k=1900.,
                   stream="pilot", blend="equivalence_ratio")
    spec = dict(solver="density", units="SI", mesh=dict(blocks_file="mesh.json"),
                mechanism=dict(file=os.path.relpath(mechanism, root), phase="ohmech", closure="N2"),
                streams=dict(air=air, fuel=fuel, pilot=pilot),
                initial=dict(initial, velocity_m_s=[12., 16., 0.]), initial_profile=profile,
                boundaries=dict(remainder=dict(type="no_slip", temperature_k=750.), zones=zones),
                chemistry=dict(model="finite_rate"),
                transport=dict(model="mixture", species_diffusion="mixture_averaged",
                               turbulent_schmidt=.7),
                turbulence=dict(model="vreman", turbulent_prandtl=.85),
                run=dict(output="../result", steps=2, max_dt=1.e-8,
                         diagnostics_interval=1, restart_interval=1, output_interval=1))
    (root / "input.json").write_text(json.dumps(spec, indent=2), encoding="utf-8")


def inspect(dest):
    meta = json.loads((dest / "source_blocks.json").read_bytes())
    assert len(meta["blocks"]) == 2 and meta["paired_faces"] == NX*NZ
    assert meta["internal_faces"] == 3
    for rank, block in enumerate(meta["blocks"]):
        assert (dest / f"fluid.{rank:03d}").read_bytes() == mask(rank)
        assert block["markers"] == {str(-5-rank): NY*NZ, "-7": NY*NZ, "-100": NX*NZ,
                                    "0": NX*(NZ+2*NY)}
        raw = (dest / f"internal.{rank:03d}").read_bytes()
        rows = [tuple(map(int, s.split())) for s in raw.decode("ascii").splitlines()]
        expected = [] if rank else [(2, 3, 0, 5, 31), (2, 3, 2, 4, 32), (3, 3, 2, 3, -8)]
        assert sorted(rows) == expected
        assert block["internal_faces"] == len(expected)
        assert block["internal_markers"] == {str(r[-1]): 1 for r in expected}
        assert block["internal_sha256"] == hashlib.sha256(raw).hexdigest()
        if rank:
            assert raw == b""
    print("PASS vane faces and seam jet", meta["internal_faces"], "empty second block")


def check_run(case, run):
    import csv
    import math
    from combustor_fields import inventory

    inspect(case / "Decomp")
    deck = json.loads((case / "supersonic.json").read_bytes())["blocks"]
    assert all(deck[key] == "Decomp" for key in ("decomp", "cell_masks", "internal_faces"))
    end = inventory(case, run, step=2, ports_run=run, exchange_run=run,
                    balance_from=0, wall_heat=True)
    assert end["input_check"] == "matched" and end["cells"] == 132
    assert end["phase"] == "ohmech" and len(end["species"]) == 10
    accepted = end["exchange"]
    assert accepted["inlet_combustibles"]["species"] == ["H2"]
    assert accepted["inlet_combustibles"]["net_consumption_kg"] > 0.
    assert accepted["species"]["HO2"]["reaction_kg"] > 0.
    assert max(abs(v["defect_kg"]) for v in accepted["elements"].values()) < 1.e-21
    expected = dict(lower=7.e-6, upper=1.e-6, cross=1.5e-6, main=4.e-4)
    with (run / "port_exchange.csv").open() as f:
        ports = list(csv.DictReader(f))
    for name, value in expected.items():
        rows = [r for r in ports if r["face"] == name]
        assert len(rows) == 2
        h2 = .1 if name in ("upper", "cross") else 0.
        for row in rows:
            assert abs(float(row["mass_kg_s"]) - value) < 1.e-17
            assert abs(float(row["Y_H2_kg_s"]) - h2*value) < 1.e-18

    with (run / "balance.csv").open() as f:
        start = {r["quantity"]: float(r["initial"]) for r in csv.DictReader(f)}
    final = [end["mass_kg"], *end["momentum_kg_m_s"], end["total_energy_j"]]
    errors = []
    for key, col, val in zip(("mass", "momentum_x", "momentum_y", "momentum_z", "energy"),
                             ("mass_kg_s", "x_N", "y_N", "z_N", "energy_W"), final):
        flux = math.fsum(float(r["dt_s"])*float(r[col]) for r in ports)
        errors.append(val - start[key] - flux)
    assert max(map(abs, errors[:4])) < 1.e-19 and abs(errors[4]) < 1.e-15
    print("PASS", end["solver"], "reacting internal feeds", "balance", errors)


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "check-run":
        check_run(Path(sys.argv[2]), Path(sys.argv[3]))
    elif len(sys.argv) == 3 and sys.argv[1] == "check":
        inspect(Path(sys.argv[2]))
    elif len(sys.argv) == 3:
        setup(Path(sys.argv[1]), Path(sys.argv[2]))
    elif len(sys.argv) == 2:
        generate(Path(sys.argv[1]))
    else:
        raise SystemExit("usage: combustor_inner.py DIR [h2o2.yaml] | check GRID | check-run CASE RUN")
