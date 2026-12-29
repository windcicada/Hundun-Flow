# SPDX-License-Identifier: Apache-2.0
"""Check a labelled VTP against its tetrahedral source without advancing the solver.

Usage: combustor_shell_check.py SURFACE.vtp SURFACE_CASE VOLUME_CASE [STL_PREVIEW]
"""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkFiltersCore import vtkMassProperties, vtkTriangleFilter
from vtkmodules.vtkIOXML import vtkXMLImageDataReader, vtkXMLPolyDataReader


def check(surface, case, original, preview=None):
    def metadata(path):
        return json.loads((path / "source_mesh.json").read_bytes())["cartesian"]

    def mask(path):
        reader = vtkXMLImageDataReader()
        reader.SetFileName(str(path / "computational.vti"))
        reader.Update()
        return vtk_to_numpy(reader.GetOutput().GetCellData().GetArray("GasCell")).copy()

    shell, volume = metadata(case), metadata(original)
    assert shell["locator"] == "closed_surface_rays" and volume["locator"] == "linear_barycentric"
    assert shell["source_sha256"] == hashlib.sha256(surface.read_bytes()).hexdigest()
    reader = vtkXMLPolyDataReader()
    reader.SetFileName(str(surface))
    tri = vtkTriangleFilter()
    tri.SetInputConnection(reader.GetOutputPort())
    prop = vtkMassProperties()
    prop.SetInputConnection(tri.GetOutputPort())
    scale = {"m": 1., "mm": .001, "cm": .01, "um": 1.e-6}[shell["source_length_unit"]]
    actual = prop.GetVolume() * scale**3
    for r in (shell, volume):
        assert not r["errors"] and math.isclose(actual, r["volume_m3"]["source"], rel_tol=1.e-10)
    wet = mask(original)
    for p in (case, preview):
        if p is None:
            continue
        report = metadata(p)
        assert not report["errors"] and np.array_equal(wet, mask(p))
        assert report["cells"] == volume["cells"]
        for axis in report["rays"].values():
            assert not (axis["different_from_x"] or axis["on_centre"] or axis["leaking_links"])
        for side, port in report["openings"].items():
            assert port["area_m2"]["grid"] == volume["openings"][side]["area_m2"]["grid"]
    for file in ("fluid.d", "material.json", "case_inputs.json"):
        assert (case / file).read_bytes() == (original / file).read_bytes(), file
    print(case.name, "source m3", actual, "centres", len(wet), "fluid", int(wet.sum()),
          "internal faces", sum(z["internal_faces"] for z in shell["rays"].values()))


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
