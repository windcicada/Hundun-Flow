# SPDX-License-Identifier: Apache-2.0
"""Expand a signed swirl input into independent, constant-direction inlet cells.

Use a small external grid with one split stream on the x- plane, zone zero as
background, and up to 255 other open face cells. The output path must be new.
"""
import copy
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from combustor_vtk import load_mesh


def expand(source, output):
    cfg = json.loads(source.read_text(encoding="utf-8-sig"))
    spec = cfg["mesh"]
    assert output.parent.resolve() == source.parent.resolve()
    mesh = load_mesh(source.parent / spec["file"], spec)
    _, y, z = mesh.nodes
    plan = cfg["boundaries"]["x-"]
    zones = plan.pop("zones")
    labels = mesh.cell_array(zones["cell_field"])[0]
    opened = mesh.fluid(spec)[0].astype(bool)
    areas = np.outer(np.diff(y), np.diff(z))
    rows = {0: plan["state"], **{int(k): s for k, s in zones["states"].items()}}
    patches = []
    base = None
    for code, state in rows.items():
        mask = opened & (labels == code)
        total = areas[mask].sum()
        assert total > 0. and "split_from" in state
        for j, k in zip(*np.nonzero(mask)):
            q = copy.deepcopy(state)
            d = q.pop("direction")
            assert d["type"] == "solid_body"
            cy, cz = d["center_m"]
            slope = d["tangential_to_normal"] / d["radius_m"]
            q["direction"] = [1., -slope*((z[k]+z[k+1])*.5-cz), slope*((y[j]+y[j+1])*.5-cy)]
            q["share"] = q.get("share", 1.) * (areas[j, k] / total)
            if code == 0 and base is None:
                base = q
            else:
                patches.append({"state": q, "lo_m": [y[j], z[k]], "hi_m": [y[j+1], z[k+1]]})
    assert base and len(patches) < 256 and len(patches)+1 == opened.sum()
    plan.update(state=base, patches=patches)
    with output.open("x", encoding="utf-8") as f:
        json.dump(cfg, f, allow_nan=False, indent=2)
    print(source.name, "open_faces", len(patches)+1, "area_m2", areas[opened].sum())


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: combustor_swirl.py CASE_JSON NEW_REFERENCE_JSON")
    expand(*map(Path, sys.argv[1:]))
