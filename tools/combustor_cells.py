# SPDX-License-Identifier: Apache-2.0
"""Attach SI primitive states to the same oriented cells, with no resampling."""
import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

if __package__:
    from .combustor_vtk import digest, read_mesh, unit_scale
else:
    from combustor_vtk import digest, read_mesh, unit_scale


def column(grid, name, count, width=1):
    field = grid.GetCellData().GetArray(name)
    if (field is None or field.GetNumberOfComponents() != width
            or field.GetNumberOfTuples() != count):
        raise ValueError(f"expected {width} CELL_DATA values per cell for {name}")
    return vtk_to_numpy(field)


class CellData:
    """A rank at a time. Keep the target mechanism's EOS in the native reader."""

    def __init__(self, spec, parent):
        self.parent = parent
        self.files = spec.get("files")
        if set(spec) == {"cell_data", "files", "fluid_field", "length_unit"}:
            if (not isinstance(self.files, list) or not self.files
                    or not all(isinstance(p, str) and p for p in self.files)
                    or not isinstance(spec["fluid_field"], str) or not spec["fluid_field"]):
                raise ValueError("provide one source per block and its fluid_field")
            self.scale = unit_scale(spec["length_unit"])
            self.fluid = spec["fluid_field"]
        elif set(spec) != {"cell_data"}:
            raise ValueError("use embedded CELL_DATA or specify files, length_unit and fluid_field")
        c = spec["cell_data"]
        keys = {"pressure_pa", "temperature_k", "velocity_m_s", "mass_fractions"}
        pair = {"density_kg_m3", "total_energy_j_m3"}
        if not isinstance(c, dict) or set(c) not in (keys, keys | pair):
            raise ValueError("cell_data requires p, T, velocity, species and optionally both rho and rhoE")
        self.checked = "density_kg_m3" in c
        self.species = c["mass_fractions"]
        if not isinstance(self.species, dict) or not self.species or not all(self.species):
            raise ValueError("map named species to mass fraction arrays")
        self.columns = [(c["pressure_pa"], 1), (c["temperature_k"], 1), (c["velocity_m_s"], 3)]
        if self.checked:
            self.columns.extend([(c["density_kg_m3"], 1), (c["total_energy_j_m3"], 1)])
        self.columns.extend((name, 1) for name in self.species.values())
        names = [name for name, _ in self.columns]
        if not all(isinstance(n, str) and n for n in names) or len(set(names)) != len(names):
            raise ValueError("use distinct non-empty CELL_DATA names")

    def plan(self):
        return dict(block_values=dict(species=list(self.species), check_conserved=self.checked))

    def store(self, dest, rank, grid, xyz, wet):
        info = {}
        mask = wet.ravel(order="F").astype(bool)
        if self.files:
            source = self.parent / self.files[rank]
            grid = read_mesh(source)
            dims = np.asarray(grid.GetExtent()).reshape(3, 2) if grid.IsA("vtkStructuredGrid") else None
            if dims is None or tuple(dims[:, 1]-dims[:, 0]) != wet.shape:
                raise ValueError(f"block {rank}: expected the same structured cell dimensions")
            # Accept the original vertices or the exact vertices of the
            # float32 native mesh, in identical local order. No nearest cells.
            points = vtk_to_numpy(grid.GetPoints().GetData()).astype(np.float64)*self.scale
            target = xyz.transpose(2, 1, 0, 3).reshape(-1, 3)
            if not (np.array_equal(points, target) or np.array_equal(points, target.astype(np.float32))):
                raise ValueError(f"block {rank}: initial vertices or their order differ")
            if not np.array_equal(mask, column(grid, self.fluid, mask.size)):
                raise ValueError(f"block {rank}: initial wet cells differ")
            info["field_sha256"] = digest(source)
        arrays = [column(grid, name, mask.size, width) for name, width in self.columns]
        file = dest / f"gas.{rank:03d}"
        with file.open("xb") as out:
            for start in range(0, mask.size, 65536):
                slab = slice(start, start+65536)
                rows = np.column_stack([x[slab] for x in arrays])[mask[slab]].astype("<f8", copy=False)
                y = rows[:, 7 if self.checked else 5:]
                bad = (~np.isfinite(rows).all(axis=1) | (rows[:, :2] <= 0.).any(axis=1)
                       | (y < 0.).any(axis=1) | (y > 1.).any(axis=1)
                       | (np.abs(y.sum(axis=1)-1.) > 1.e-12))
                if self.checked:
                    bad |= rows[:, 5] <= 0.
                if bad.any():
                    cell = start + int(np.flatnonzero(mask[slab])[np.argmax(bad)])
                    ijk = tuple(map(int, np.unravel_index(cell, wet.shape, order="F")))
                    raise ValueError(f"block {rank} cell {ijk}: invalid SI gas state or mass fractions")
                rows.tofile(out)
        return dict(gas_sha256=digest(file), **info)
