# SPDX-License-Identifier: Apache-2.0
"""Export a fresh, fixed-grid gas initial condition. Never convert a restart."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import tempfile

import numpy as np

if __package__:
    from .combustor_fields import axes, cell_indices, check_inputs, frame, read_piece
else:
    from combustor_fields import axes, cell_indices, check_inputs, frame, read_piece


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as fp:
        for block in iter(lambda: fp.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def export(case, run, step, output):
    """One record per base cell, x-fast, SI. Solids are empty, never interpolated."""
    meta = json.loads((case / "material.json").read_bytes())
    if meta["grid"].get("type") == "grid_vv":
        raise ValueError("use initial_field.case and initial_field.checkpoint on the same block grid")
    if meta["field_output"] != "visit" or "spray" in meta or (run / "PROJECTION.txt").exists():
        raise ValueError("requires a direct, fixed-grid gas frame without spray")
    if check_inputs(case, meta, [run]) != "matched":
        raise ValueError("an input record is required for state exchange")
    if sha(case / "mechanism.yaml") != meta["mechanism_sha256"]:
        raise ValueError("mechanism does not match material.json")
    if output.exists():
        raise FileExistsError(output)
    index, t, paths = frame(run, step)
    grid = meta["grid"]
    nodes = axes(case, grid)
    species = meta["species"]
    if (meta["units"] != "SI" or len(species) < 2 or species[-1] != meta["closure"] or
            meta["solver"] not in ("pressure", "density") or t < 0):
        raise ValueError("unsupported gas identity")
    cells = math.prod(grid["cells"])
    mask_digest = "-"
    active = np.ones(cells, dtype=bool)
    if "fluid" in meta:
        mask_digest = meta["fluid"]["sha256"]
        data = (case / "fluid.d").read_bytes()
        active = np.frombuffer(data, dtype=np.uint8)
        if (len(active) != cells or np.any(active > 1) or int(active.sum()) != meta["fluid"]["cells"]
                or hashlib.sha256(data).hexdigest() != mask_digest):
            raise ValueError("fluid mask does not match material.json")
        active = active.astype(bool)
    seen = np.zeros(cells, dtype=bool)
    mass = energy = volume = 0.
    momentum = np.zeros(3)
    outward = np.zeros(6)
    species_kg = np.zeros(len(species))
    with tempfile.TemporaryDirectory(dir=output.parent) as scratch:
        stage = Path(scratch) / "field"
        stage.mkdir()
        binary = stage / "gas.bin"
        records = np.memmap(binary, dtype="<f8", mode="w+", shape=(cells, len(species)+6))
        # Write zeros explicitly on platforms that do not zero extended files.
        if not active.all():
            records[~active] = 0.
        for path in paths:
            q = read_piece(path, meta)
            ijk, v = cell_indices(q["xyz_m"], nodes)
            if not len(v):
                continue
            loc = np.ravel_multi_index(ijk, grid["cells"], order="F")
            if not np.all(active[loc]) or np.any(seen[loc]) or len(np.unique(loc)) != len(loc):
                raise ValueError("overlap or incorrect fluid ownership")
            seen[loc] = True
            p, temp, rho = (q[key] for key in ("pressure_pa", "temperature_k", "density_kg_m3"))
            u = q["velocity_m_s"]
            if any(np.any(a <= 0.) for a in (p, temp, rho)) or np.max(q["sum_y_error"]) > 1.e-12:
                raise ValueError("invalid thermodynamic state")
            e = (rho * (q["enthalpy_j_kg"] + .5*np.sum(u*u, axis=1)) - p
                 if meta["solver"] == "pressure" else q["total_energy_j_m3"])
            records[loc, 0] = p
            records[loc, 1] = temp
            records[loc, 2:5] = u
            records[loc, 5] = rho
            records[loc, 6] = e
            m = rho * v
            mass += float(m.sum())
            volume += float(v.sum())
            energy += float(np.sum(e*v))
            momentum += np.sum(m[:, None]*u, axis=0)
            for axis, coordinate in enumerate(ijk):
                for high in (0, 1):
                    side = coordinate == (grid["cells"][axis]-1 if high else 0)
                    width = np.diff(nodes[axis])[-1 if high else 0]
                    outward[2*axis+high] += (2*high-1)*np.sum(m[side]*u[side, axis])/width
            for i, name in enumerate(species):
                yi = q["mass_fractions"][name]
                if np.any(yi < 0.) or np.any(yi > 1.):
                    raise ValueError(f"unbounded {name}, refusing to clip the source field")
                species_kg[i] += np.sum(m*yi)
                if i < len(species)-1:
                    records[loc, 7+i] = yi
        if not np.array_equal(seen, active):
            raise ValueError("incomplete fluid coverage")
        records.flush()
        del records
        info = dict(schema="gas-si-le64-1", solver=meta["solver"], step=index, time_s=t,
                    input_sha256=sha(case / "case_inputs.json"), sha256=sha(binary),
                    mechanism_sha256=meta["mechanism_sha256"], phase=meta["phase"],
                    species=species, cells=grid["cells"], origin_m=grid["origin_m"],
                    length_m=grid["length_m"], axes_sha256=grid.get("axes_sha256", "-"),
                    mask_sha256=mask_digest, fluid_cells=int(seen.sum()), volume_m3=volume,
                    mass_kg=mass, total_energy_j=energy, momentum_kg_m_s=momentum.tolist(),
                    species_kg=species_kg.tolist(), outward_kg_s=outward.tolist())
        (stage / "field.json").write_text(json.dumps(info, allow_nan=False, indent=2)+"\n",
                                          encoding="utf-8")
        stage.rename(output)
    return info


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case", type=Path)
    cli.add_argument("run", type=Path)
    cli.add_argument("--step", type=int)
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    result = export(args.case, args.run, args.step, args.output)
    print(json.dumps({k: result[k] for k in (
        "solver", "step", "time_s", "fluid_cells", "mass_kg", "total_energy_j", "sha256")}))
