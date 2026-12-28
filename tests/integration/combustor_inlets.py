# SPDX-License-Identifier: Apache-2.0
"""Check a GRI gas split using metered faces and the exported elemental composition."""
import json
import math
from pathlib import Path
import sys

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from combustor_vtk import read_mesh


def verify(case, fields, output):
    m = json.loads((case / "material.json").read_text(encoding="utf-8"))
    report = json.loads(fields.read_text(encoding="utf-8"))
    mesh = read_mesh(output)
    key = mesh.GetFieldData().GetAbstractArray("HF_bilger_reference").GetValue(0)
    mix = m["premixes"][key]
    gas = report["ports"]["split_inlets"][key]
    assert report["input_check"] == "matched" and gas["reverse_kg_s"] == 0.
    assert math.isclose(gas["net_in_kg_s"], mix["split_target_kg_s"], rel_tol=1.e-12)

    # Independent of the stored species demand table. The monatomic
    # species of this mechanism give its C, H and O atomic weights.
    ids = m["species"]
    mw = dict(zip(ids, m["molecular_weights_kg_kmol"]))
    weights = np.zeros(len(ids))
    for element, factor in (("C", 2.), ("H", .5), ("O", -1.)):
        weights += factor * np.asarray(m["element_mass_fractions"][element]) / mw[element]

    def endpoint(k):
        state = m["streams"][mix[k]]
        return math.fsum(w * state[name] for w, name in zip(weights, ids))

    f, o = endpoint("fuel_stream"), endpoint("oxidizer_stream")
    phi = -f * gas["fuel_net_in_kg_s"] / (o * gas["oxidizer_net_in_kg_s"])
    assert math.isclose(phi, mix["equivalence_ratio"], rel_tol=1.e-12)
    assert math.isclose(phi, gas["equivalence_ratio"], rel_tol=1.e-12)

    def field(name):
        return vtk_to_numpy(mesh.GetCellData().GetArray("HF_" + name))

    keep = field("fluid").astype(bool)
    z = field("bilger_z")
    assert np.isnan(z[~keep]).all() and keep.sum() == report["cells"]
    beta = np.zeros(keep.sum())
    for name, w in zip(ids, weights):
        beta += w * field("Y_" + name)[keep]
    err = np.max(np.abs(z[keep] - (beta - o)/(f - o)))
    assert err < 5.e-15
    print(output.name, "phi", phi, "max_dZ", err, "net_error_kg_s", gas["error_kg_s"])


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("usage: combustor_inlets.py PREPARED FIELDS_JSON EXPORTED_VTU")
    verify(*map(Path, sys.argv[1:]))
