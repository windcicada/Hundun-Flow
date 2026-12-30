# SPDX-License-Identifier: Apache-2.0
"""Read the native cell layout without assuming a Cartesian process grid."""
from pathlib import Path
import json
import math
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from combustor_fields import inventory
from combustor_record import digest


def write_piece(path, rank, wet):
    # A tilted slab with unequal widths. Adjacent pieces share a face.
    xyz = [(i + j/4 + k/2 + 4*rank, 3*j-k, 4*k)
           for k in range(2) for j in range(2) for i in (0, 1, 4)]
    with path.open("wb") as out:
        out.write(b"# vtk DataFile Version 3.0\nHundun finite volumes; SI\n"
                  b"BINARY\nDATASET STRUCTURED_GRID\nDIMENSIONS 3 2 2\nPOINTS 12 double\n")
        np.asarray(xyz, dtype=">f8").tofile(out)
        out.write(b"\nCELL_DATA 2\nSCALARS FluidMask unsigned_char 1\nLOOKUP_TABLE default\n")
        out.write(bytes(wet))
        for key, values in (("CellVolume", (12., 36.)), ("Temperature", (320., 1100.)),
                            ("Pressure", (101300., 101350.)), ("Density", (2., 1.)),
                            ("TotalEnergyDensity", (-100., 400.)), ("Y_F", (.2, .4)),
                            ("Y_B", (.8, .6))):
            out.write(f"\nSCALARS {key} double 1\nLOOKUP_TABLE default\n".encode())
            (np.array(values)*wet).astype(">f8").tofile(out)
        out.write(b"\nVECTORS Velocity double\n")
        np.array([[1., -2., 3.], [-1., 4., 2.]], dtype=">f8").tofile(out)
        out.write(b"\n")


def check(root):
    grid = dict(type="grid_vv", partitions=3, data="cell", volume_m3="CellVolume", fluid="FluidMask")
    fields = dict(pressure_pa="Pressure", temperature_k="Temperature", velocity_m_s="Velocity",
                  density_kg_m3="Density", total_energy_j_m3="TotalEnergyDensity",
                  mass_fractions={"F": "Y_F", "B": "Y_B"})
    meta = dict(grid=grid, phase="gas", closure="B", species=["F", "B"], visit=fields)
    visit = root / "Visit"
    visit.mkdir()
    paths = [visit / f"s3r{i}.vtk" for i in range(3)]
    for rank, mask in enumerate(([1, 0], [0, 1], [0, 0])):
        write_piece(paths[rank], rank, mask)
    (visit / "solution.visit").write_text("!NBLOCKS 3\n!TIME .5\n" +
                                          "".join(p.name+"\n" for p in paths), encoding="ascii")
    (root / "mechanism.yaml").write_text("phase: gas\n", encoding="ascii")
    meta.update(mechanism_sha256=digest(root / "mechanism.yaml"),
                streams={"fuel": {"F": 1., "B": 0.}, "air": {"F": 0., "B": 1.}},
                oxygen_demand_kmol_atoms_kg=[1., -1.],
                boundaries={"remainder": "slip", "zones": [{"name": "feed", "type": "inlet"}]})
    for method in ("density", "pressure"):
        meta["solver"] = method
        pieces = []

        def capture(ijk, data):
            pieces.append((data["partition"], ijk[0].item(), data["xyz_m"][0].tolist(),
                           data["volume_m3"].item(), data["bilger_z"].item()))

        (root / "material.json").write_text(json.dumps(meta), encoding="utf-8")
        sample = "pressure_step" if method == "pressure" else "rk_mean"
        (root / "ports.csv").write_text(
            "step,time_s,dt_s,sample,face,patch,area_m2,in_kg_s,out_kg_s,net_in_kg_s\n"
            f"3,.5,.1,{sample},feed,1,12,2,0,2\n3,.5,.1,{sample},walls,0,56,0,0,0\n",
            encoding="ascii")
        s = inventory(root, root, 3, ports_run=root, on_piece=capture, mixture=("fuel", "air"))
        assert s["ports"]["sample"] == sample and s["ports"]["net_in_kg_s"] == 2.
        assert s["input_check"] == "unrecorded"
        assert s["solver"] == method and s["cells"] == 2 and s["solid_cells"] == 4
        assert s["volume_m3"] == 48. and s["mass_kg"] == 60. and s["total_energy_j"] == 13200.
        assert s["momentum_kg_m_s"] == [-12., 96., 144.]
        assert math.isclose(s["species"]["B"]["mass_kg"], 40.8)
        assert math.isclose(s["mixture_fraction"]["mass_weighted_mean"], .32)
        assert [p[:2] for p in pieces] == [(0, 0), (1, 1)]
        np.testing.assert_allclose([p[2] for p in pieces], [[.875, 1., 2.], [6.875, 1., 2.]])
        np.testing.assert_allclose([p[3:] for p in pieces], [[12., .2], [36., .4]])
        json.dumps(s, allow_nan=False)
    print("PASS native wet cells, skewed centres, dry partition, species, momentum and total energy")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as temp:
        check(Path(temp))
