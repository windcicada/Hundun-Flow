# SPDX-License-Identifier: Apache-2.0
"""Attach one accepted gas frame to its calibrated VTK grid, in grid cell order."""
import argparse
import json
import math
import os
from pathlib import Path
import tempfile

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk
from vtkmodules.vtkCommonCore import vtkStringArray
from vtkmodules.vtkIOXML import (vtkXMLImageDataWriter, vtkXMLRectilinearGridWriter, vtkXMLPolyDataWriter,
                                 vtkXMLStructuredGridWriter, vtkXMLUnstructuredGridWriter)

if __package__:
    from .combustor_fields import axes, inventory, mixture_options
    from .combustor_vtk import digest, load_mesh
else:
    from combustor_fields import axes, inventory, mixture_options
    from combustor_vtk import digest, load_mesh


def original_mesh(case, source, meta):
    if meta["grid"].get("type") == "grid_vv":
        raise ValueError("block results are already native CELL_DATA, open Visit/solution.visit")
    spec = json.loads((case / "source_mesh.json").read_text(encoding="utf-8"))
    if spec.get("schema") != 1 or digest(case / "material.json") != spec["material_sha256"]:
        raise ValueError("case material does not match the mesh import")
    if digest(source) != spec["sha256"]:
        if "cartesian" in spec:
            raise ValueError("use the case computational.vti; no inverse interpolation to the source cells")
        raise ValueError("supply the original VTK file used to prepare this case")
    mesh = load_mesh(source, spec)
    if digest(source) != spec["sha256"] or mesh.grid.GetNumberOfCells() != spec["input_cells"]:
        raise ValueError("source changed while reading")
    if mesh.shape != tuple(meta["grid"]["cells"]):
        raise ValueError("input and solver grid dimensions differ")
    for raw, actual in zip(mesh.nodes, axes(case, meta["grid"])):
        # Image files describe an origin and a spacing. The uniform native
        # grid stores the same extent as a length. Allow rounding of the sum.
        tol = 32 * np.finfo(float).eps * np.abs(raw).max() if mesh.uniform else 0.
        if not np.allclose(raw, actual, rtol=0., atol=tol):
            raise ValueError("solver faces differ from the source mesh")
    return mesh, spec


def attach(attributes, name, value):
    name = "HF_" + name
    if attributes.HasArray(name):
        raise ValueError(f"source already contains {name}")
    if isinstance(value, str):
        array = vtkStringArray()
        array.InsertNextValue(value)
    else:
        # The NumPy arrays remain live until Write returns.
        array = numpy_to_vtk(np.atleast_1d(value), deep=np.isscalar(value))
    array.SetName(name)
    attributes.AddArray(array)


def write_mesh(grid, output):
    writers = (("vtkPolyData", ".vtp", vtkXMLPolyDataWriter),
               ("vtkImageData", ".vti", vtkXMLImageDataWriter),
               ("vtkStructuredGrid", ".vts", vtkXMLStructuredGridWriter),
               ("vtkRectilinearGrid", ".vtr", vtkXMLRectilinearGridWriter),
               ("vtkUnstructuredGrid", ".vtu", vtkXMLUnstructuredGridWriter))
    ext, cls = next((ext, cls) for kind, ext, cls in writers if grid.IsA(kind))
    if output.suffix.lower() != ext:
        raise ValueError(f"choose {ext} for this input mesh")
    with tempfile.TemporaryDirectory(dir=output.parent) as folder:
        stage = Path(folder) / ("export" + ext)
        writer = cls()
        errors = []
        writer.AddObserver("ErrorEvent", lambda *_: errors.append(True))
        writer.SetFileName(str(stage))
        writer.SetInputData(grid)
        writer.SetHeaderTypeToUInt64()
        if not writer.Write() or writer.GetErrorCode() or errors:
            raise OSError("could not write output mesh")
        # Publish only the completed file. A concurrent run cannot clobber it.
        os.link(stage, output)


def export(case, run, source, output, step=None, species=(), *, mixture=None):
    if output.exists():
        raise FileExistsError(output)
    meta = json.loads((case / "material.json").read_text(encoding="utf-8"))
    names = meta["species"] if species is None else species
    if len(set(names)) != len(names) or set(names).difference(meta["species"]):
        raise ValueError("select distinct species by exact mechanism name")
    mesh, info = original_mesh(case, source, meta)
    n = info["input_cells"]
    inverse = None
    if mesh.target is not None:
        # Missing solids have no source cell. They must never receive a value.
        inverse = np.full(math.prod(mesh.shape), -1, dtype=np.intp)
        inverse[mesh.target] = np.arange(n)
    fluid = np.zeros(n, dtype=np.uint8)
    fields = {key: np.full((n, 3) if key == "velocity_m_s" else n, np.nan)
              for key in meta["visit"] if key != "mass_fractions"}
    if mixture is not None:
        fields["bilger_z"] = np.full(n, np.nan)
    fractions = {name: np.full(n, np.nan) for name in names}

    def collect(ijk, part):
        ids = np.ravel_multi_index(ijk, mesh.shape, order="F")
        if inverse is not None:
            ids = inverse[ids]
            if (ids < 0).any():
                raise ValueError("output fluid cell missing in the source")
        fluid[ids] = 1
        for key, dst in fields.items():
            dst[ids] = part[key]
        for name, dst in fractions.items():
            dst[ids] = part["mass_fractions"][name]

    stats = inventory(case, run, step, on_piece=collect, mixture=mixture)
    if int(fluid.sum()) != stats["cells"]:
        raise ValueError("incomplete cell assignment")
    cell = mesh.grid.GetCellData()
    attach(cell, "fluid", fluid)
    for key, values in fields.items():
        attach(cell, key, values)
    for name, values in fractions.items():
        attach(cell, "Y_" + name, values)
    data = mesh.grid.GetFieldData()
    for key in ("solver", "phase", "step", "time_s", "input_check"):
        attach(data, key, stats[key])
    for key in ("length_unit", "material_sha256"):
        attach(data, key, info[key])
    attach(data, "mesh_sha256", info["sha256"])
    if "cartesian" in info:
        attach(data, "geometry_method", info["cartesian"]["method"])
        shell = info["cartesian"].get("locator") == "closed_surface_rays"
        attach(data, "source_surface_sha256" if shell else "source_volume_sha256",
               info["cartesian"]["source_sha256"])
    attach(data, "mechanism_sha256", meta["mechanism_sha256"])
    if mixture is not None:
        pair = stats["mixture_fraction"]
        if pair["reference"] is not None:
            attach(data, "bilger_reference", pair["reference"])
        for key in ("fuel_stream", "oxidizer_stream"):
            attach(data, key, pair[key])
    write_mesh(mesh.grid, output)
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="directory prepared by combustor_mesh.py")
    parser.add_argument("run", type=Path, help="output directory containing Visit/")
    parser.add_argument("source", type=Path, help="direct input mesh or the prepared computational.vti")
    parser.add_argument("--output", type=Path, required=True, help="new VTK XML file")
    parser.add_argument("--step", type=int, help="defaults to the last indexed frame")
    mixture_options(parser)
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--species", nargs="+", default=[], help="gas species, in mechanism spelling")
    select.add_argument("--all-species", action="store_true")
    args = parser.parse_args()
    result = export(args.case, args.run, args.source, args.output, args.step,
                    None if args.all_species else args.species, mixture=args.mixture)
    print(args.output, json.dumps({k: result[k] for k in
          ("solver", "step", "time_s", "input_check", "cells", "volume_m3", "mass_kg")}, allow_nan=False))


if __name__ == "__main__":
    main()
