# SPDX-License-Identifier: Apache-2.0
"""Compare the same fluid domain with exterior or interior Cartesian walls."""
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

from combustor_volume import volume


def prepare(exe, adapter, full, trim):
    """Drop all solid cells, including the outer layers of the example."""
    trim.mkdir()
    count = volume(full, trim, fluid_only=True)
    deck = json.loads((full / "pressure.json").read_text())
    shutil.copyfile(full / "gas.yaml", trim / "gas.yaml")
    deck["mesh"] = dict(file="volume.vtu", length_unit="mm", missing_cells="solid")
    setup = trim / "pressure.json"
    setup.write_text(json.dumps(deck, indent=2) + "\n", encoding="utf-8")
    subprocess.run([sys.executable, "-B", adapter, setup, "--hundun", exe,
                    "--output", trim / "pressure"], check=True)
    print("fluid cells", count)


def compare(full, trim):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
    from combustor_fields import axes, cell_indices, frame, read_piece

    def material(folder):
        return json.loads((folder / "pressure/material.json").read_text())

    ref = material(full)
    alt = material(trim)
    assert ref["mechanism_sha256"] == alt["mechanism_sha256"]
    assert ref["startup"] == alt["startup"]
    shape = ref["grid"]["cells"]
    nodes = axes(full / "pressure", ref["grid"])
    mask = np.fromfile(full / "pressure/fluid.d", dtype=np.uint8).reshape(shape, order="F")
    assert mask.shape[1] > alt["grid"]["cells"][1]
    assert mask.shape[2] > alt["grid"]["cells"][2]

    def values(folder, meta, step):
        _, time, paths = frame(folder / "pressure-out", step)
        fields = np.full(mask.shape + (5,), np.nan)
        count = 0
        for path in paths:
            part = read_piece(path, meta)
            index, vol = cell_indices(part["xyz_m"], nodes)
            fields[index] = np.column_stack([part[k] for k in
                                             ("velocity_m_s", "pressure_pa", "temperature_k")])
            count += len(vol)
        assert count == np.count_nonzero(mask)
        assert np.array_equal(np.isfinite(fields).all(axis=-1), mask)
        return time, fields[mask != 0]

    # These absolute bounds cover the two start-up steps of the open duct
    # only. The two viscous wall stencils are not algebraically identical.
    for step in (1, 2):
        t0, x = values(full, ref, step)
        t1, y = values(trim, alt, step)
        assert t0 == t1
        error = np.max(abs(x-y), axis=0)
        print(step, "seconds", t0, "max |du| [m/s], |dp| [Pa], |dT| [K]", error, flush=True)
        assert max(error[:3]) < 1.e-3 and error[3] < .1 and error[4] < .001


if __name__ == "__main__":
    if sys.argv[1:2] == ["prepare"] and len(sys.argv) == 6:
        prepare(*[Path(x).resolve() for x in sys.argv[2:]])
    elif sys.argv[1:2] == ["compare"] and len(sys.argv) == 4:
        compare(*[Path(x).resolve() for x in sys.argv[2:]])
    else:
        raise SystemExit("prepare EXE ADAPTER.py GRID_CASES NEW_DIR | compare GRID_CASES NEW_DIR")
