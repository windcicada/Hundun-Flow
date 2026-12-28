# SPDX-License-Identifier: Apache-2.0
"""Round-trip the Cartesian example through a shuffled hexahedral VTU file."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid
from vtkmodules.vtkIOXML import vtkXMLRectilinearGridReader, vtkXMLUnstructuredGridWriter


def volume(reference, out, fluid_only=False):
    r = vtkXMLRectilinearGridReader()
    r.SetFileName(str(reference / "liner.vtr"))
    r.Update()
    grid = r.GetOutput()
    active = (np.flatnonzero(vtk_to_numpy(grid.GetCellData().GetArray("Fluid")))
              if fluid_only else np.arange(grid.GetNumberOfCells()))
    # Permute both cell numbering and node numbering. Use two different
    # right-handed orders for a hex, plus native voxel ordering.
    rng = np.random.default_rng(56)
    rng.shuffle(active)
    raw = np.array([[grid.GetCell(int(i)).GetPointId(j) for j in range(8)] for i in active])
    used = np.unique(raw)
    rng.shuffle(used)
    new = np.full(grid.GetNumberOfPoints(), -1, dtype=int)
    new[used] = np.arange(len(used))
    pts = vtkPoints()
    pts.SetData(numpy_to_vtk(np.array([grid.GetPoint(int(i)) for i in used]), deep=True))
    data = vtkUnstructuredGrid()
    data.SetPoints(pts)
    data.Allocate(len(active))
    for i, ids in enumerate(new[raw]):
        if i % 3 == 0:
            data.InsertNextCell(11, 8, ids)
        else:
            order = [0, 1, 3, 2, 4, 5, 7, 6] if i % 3 == 1 else [3, 2, 0, 1, 7, 6, 4, 5]
            data.InsertNextCell(12, 8, ids[order])
    for i in range(grid.GetCellData().GetNumberOfArrays()):
        src = grid.GetCellData().GetArray(i)
        if fluid_only and src.GetName() == "Fluid":
            continue
        field = numpy_to_vtk(vtk_to_numpy(src)[active], deep=True)
        field.SetName(src.GetName())
        data.GetCellData().AddArray(field)
    original = numpy_to_vtk(active, deep=True)
    original.SetName("OriginalCell")
    data.GetCellData().AddArray(original)
    target = out / "volume.vtu"
    writer = vtkXMLUnstructuredGridWriter()
    writer.SetInputData(data)
    writer.SetFileName(str(target))
    if writer.Write() != 1:
        raise IOError(str(target))
    return len(active)


def verify(exe, adapter, reference, out):
    out.mkdir()
    count = volume(reference, out)
    shutil.copyfile(reference / "gas.yaml", out / "gas.yaml")
    for solver in ("pressure", "density"):
        setup = json.loads((reference / (solver + ".json")).read_text())
        setup["mesh"] = dict(file="volume.vtu", length_unit="mm", fluid_field="Fluid")
        deck = out / (solver + ".json")
        deck.write_text(json.dumps(setup, indent=2) + "\n", encoding="utf-8")
        case = out / solver
        subprocess.run([sys.executable, "-B", adapter, deck, "--hundun", exe,
                        "--output", case], check=True)
        matches = 0
        for p in case.iterdir():
            if p.name == "source_mesh.json":
                continue
            assert p.read_bytes() == (reference / solver / p.name).read_bytes(), p.name
            matches += 1
        source = json.loads((case / "source_mesh.json").read_text())
        assert source["input_cells"] == count
        assert source["sha256"] == hashlib.sha256((out / "volume.vtu").read_bytes()).hexdigest()
        assert source["material_sha256"] == hashlib.sha256((case / "material.json").read_bytes()).hexdigest()
        print(solver, "cells", count, "identical files", matches, flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("usage: combustor_volume.py EXE ADAPTER.py GRID_CASES NEW_DIR")
    verify(*[Path(v).resolve() for v in sys.argv[1:]])
