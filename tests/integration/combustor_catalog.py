# SPDX-License-Identifier: Apache-2.0
"""Check a widened gas catalog against a matching run, by species name.

Both directories must hold results from the same grid and equations. The
second chemistry input permutes the gas, moves an active fuel past slot 64
and adds only inert species of zero abundance. No particular gas is assumed.
"""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from combustor_fields import axes, cell_indices, frame, read_piece


def state(case, run, step=None):
    meta = json.loads((case / "material.json").read_text())
    nodes = axes(case, meta["grid"])
    number, time, parts = frame(run, step)
    shape = tuple(meta["grid"]["cells"])
    fields = {}
    for part in parts:
        data = read_piece(part, meta)
        indices, _ = cell_indices(data.pop("xyz_m"), nodes)
        if not len(indices[0]):
            continue
        data.pop("sum_y_error")
        fractions = data.pop("mass_fractions")
        for name, values in fractions.items():
            data["Y_" + name] = values
        for name, values in data.items():
            if name not in fields:
                fields[name] = np.full(shape + values.shape[1:], np.nan)
            fields[name][indices] = values
    assert fields and np.isfinite(fields["pressure_pa"]).any()
    return meta, number, time, fields


def check(case, run, wide_case, wide_run, resumed):
    old, k, t, ref = state(case, run)
    meta, m, time, wide = state(wide_case, wide_run)
    _, step, end, restored = state(wide_case, resumed)
    assert k == m == step and t == time == end
    assert meta["solver"] == old["solver"] and meta["grid"] == old["grid"]
    assert meta.get("fluid") == old.get("fluid")
    assert meta["species"][-1] == old["closure"] == meta["closure"]
    new = set(meta["species"]) - set(old["species"])
    assert set(meta["species"]) > set(old["species"])
    fuel = {name for stream in meta["combustibles"].values() for name in stream}
    assert fuel.intersection(meta["species"][64:-1])
    assert wide.keys() == restored.keys()
    assert set(wide) - set(ref) == {"Y_" + name for name in new}
    active = np.isfinite(ref["pressure_pa"])
    assert int(active.sum()) == meta.get("fluid", {}).get("cells", active.size)
    for name in new:
        np.testing.assert_array_equal(wide["Y_" + name][active], 0.)
    for label, left, right in (("order", ref, wide), ("resume", wide, restored)):
        for name, expected in left.items():
            # Absolute tolerances at 75 ns for the open duct. Energy uses
            # the solver's native units. Include the dependent species.
            atol = {"pressure_pa": 1.e-4, "gauge_pa": 1.e-4, "temperature_k": 1.e-6,
                    "density_kg_m3": 1.e-9, "velocity_m_s": 1.e-7, "enthalpy_j_kg": 1.e-3,
                    "total_energy_j_m3": 1.e-3}.get(name, 1.e-9)
            np.testing.assert_allclose(right[name], expected, atol=atol, rtol=0.,
                                       equal_nan=True, err_msg=f"{label} {name}")
        print(meta["solver"], label, len(left), "fields at step", k, "time", t)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        raise SystemExit("usage: combustor_catalog.py REFERENCE RUN WIDE WIDE_RUN RESUMED")
    check(*map(Path, sys.argv[1:]))
