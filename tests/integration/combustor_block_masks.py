# SPDX-License-Identifier: Apache-2.0
"""Throughflow past oblique solids on either side of a partition seam."""
import csv
import json
from pathlib import Path
import sys

import combustor_blocks as base


def generate(root, mechanism, phase):
    base.generate(root, mechanism, phase)
    folder = root / "cells"
    folder.mkdir()
    for rank in (0, 1):
        # Both obstructions run parallel to the prescribed velocity. Across
        # the seam, k=0 is open, k=1 and k=2 have opposite solid neighbours.
        raw = bytes(int((j, k) != ((0 if rank else base.NY-1), 1+rank))
                    for k in range(base.NZ) for j in range(base.NY) for _ in range(base.NX))
        (folder / f"fluid.{rank:03d}").write_bytes(raw)
    path = root / "input.json"
    spec = json.loads(path.read_bytes())
    spec["mesh"] = dict(decomp="grid", cell_masks="cells")
    spec["boundaries"]["zones"][0]["state"]["mass_flow_rate_kg_per_s"] *= 11/12
    spec["run"].update(output_interval=1, restart_interval=1)
    path.write_text(json.dumps(spec, indent=2), encoding="utf-8")


def inspect(root, run):
    from combustor_fields import inventory

    area = base.AREA * 11 / 12
    rate = base.RATE * 11 / 12
    result = inventory(root, run, step=2, ports_run=run)
    assert result["input_check"] == "matched"
    assert (result["cells"], result["solid_cells"]) == (132, 12)
    assert abs(result["volume_m3"] - area * 5 * base.H * base.NX) < 1.e-20
    assert abs(result["mass_kg"] - result["volume_m3"] * base.RHO) < 1.e-18
    with (run / "ports.csv").open() as f:
        ports = list(csv.DictReader(f))
    assert len(ports) == 6
    for p in ports:
        face = p["face"]
        if face != "walls":
            assert abs(float(p["area_m2"]) - area) < 1.e-16
        expected = {"inlet": rate, "outlet": -rate, "walls": 0}[face]
        assert abs(float(p["net_in_kg_s"]) - expected) < 2.e-14
    assert max(abs(p - base.P) for p in result["ranges"]["pressure_pa"]) < 3.e-6
    print("PASS", result["solver"], "masked tilted grid", result["cells"], area, rate)


if __name__ == "__main__":
    if sys.argv[1] == "generate":
        generate(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4])
    else:
        inspect(Path(sys.argv[2]), Path(sys.argv[3]))
