# SPDX-License-Identifier: Apache-2.0
"""Use one accepted tilted-duct snapshot as a new physical gas field."""
import csv
import json
import math
from pathlib import Path
import sys

import combustor_block_swirl as duct


def generate(work, gas, source):
    duct.generate(work, gas)
    case = json.loads((work / "input.json").read_bytes())
    del case["initial_profile"]
    # Deliberately different from mechanism and transport order.
    columns = dict(pressure_pa="Pressure", temperature_k="Temperature", velocity_m_s="Velocity",
                   mass_fractions={k: "Y_"+k for k in "AR N2 H2O H O H2 O2 HO2 H2O2 OH".split()})
    files = [str((source / f"Visit/s1r{rank}.vtk").resolve()) for rank in range(2)]
    cols = dict(columns, density_kg_m3="Density", total_energy_j_m3="TotalEnergyDensity")
    case["initial_field"] = dict(cell_data=cols, files=files, length_unit="m", fluid_field="FluidMask")
    (work / "checked.json").write_text(json.dumps(case, indent=2), encoding="utf-8")

    variant = dict(case, reconstruction="linear", pressure={"time_integrator": "midpoint"},
                   chemistry={"model": "pasr_algebraic_v1", "c_z": 1.},
                   transport={"model": "mixture", "species_diffusion": "mixture_averaged",
                              "turbulent_schmidt": .7},
                   turbulence={"model": "vreman", "turbulent_prandtl": .85})
    (work / "pasr.json").write_text(json.dumps(variant, indent=2), encoding="utf-8")
    nested = dict(variant, solver="pressure", run=dict(variant["run"], max_dt=3.e-7),
                  pressure=dict(time_integrator="gkc", resolve_frequency_hz=2.e5, coupling="nested"))
    (work / "nested.json").write_text(json.dumps(nested, indent=2), encoding="utf-8")

    samples = dict(model="reactant_root_v1", fields=4, seed=1677729, weak_kg_m3_s=1.e-12,
                   initial_branch="upper", c_phi=2, pair_spread=.1, fuel="H2", oxidizer="O2")
    fields = dict(variant, chemistry={"model": "finite_rate"}, pdf=samples,
                  pressure={"time_integrator": "gkc", "flux": "hybrid"})
    (work / "tcr.json").write_text(json.dumps(fields, indent=2), encoding="utf-8")
    samples.update(model="iem")
    del samples["weak_kg_m3_s"], samples["initial_branch"]
    (work / "iem.json").write_text(json.dumps(fields, indent=2), encoding="utf-8")

    # One file per volume with embedded primitive fields, no donor energy required.
    # Retain the physical apertures and stream assignments from the original grid.
    from combustor_vtk import read_mesh
    from vtkmodules.util.numpy_support import vtk_to_numpy
    for rank, filename in enumerate(files):
        data = read_mesh(Path(filename))
        with (work / f"block{rank}.vtk").open("a", encoding="ascii") as out:
            for name in ("Pressure", "Temperature", "Velocity", *columns["mass_fractions"].values()):
                if name == "Velocity":
                    print("VECTORS Velocity double", file=out)
                else:
                    print("SCALARS", name, "double 1\nLOOKUP_TABLE default", file=out)
                print(*vtk_to_numpy(data.GetCellData().GetArray(name)).ravel(), file=out)
    case["initial_field"] = dict(cell_data=columns)
    (work / "primitives.json").write_text(json.dumps(case, indent=2), encoding="utf-8")


def check(source, trial):
    import numpy as np
    from combustor_fields import inventory

    def data(root, step):
        cells = {}

        def save(_, values):
            y = values.pop("mass_fractions")
            cells[values["partition"]] = dict(values, **{"Y_" + k: v for k, v in y.items()})

        summary = inventory(root / "plan", root / "start", step=step, on_piece=save)
        assert summary["cells"] == 132 and summary["input_check"] == "matched"
        endpoint = summary.get("endpoint", {})
        if "fuel_variance_kg" in endpoint:
            with (root / "start" / "samples.csv").open() as src:
                row = next(r for r in csv.DictReader(src) if int(r["step"]) == step)
            assert math.isclose(endpoint["fuel_variance_kg"], float(row["reacted_kg"]), rel_tol=1.e-13)
            if row["model"] == "reactant_root_v1":
                assert endpoint["valid_root_cells"] == sum(int(row[k]) for k in ("single", "seeded", "continued"))
        return cells

    before = data(source, 1)
    plan, run = trial / "plan", trial / "start"
    meta = json.loads((plan / "material.json").read_bytes())
    initial = meta["initial_field"]
    assert initial["type"] == "cell_data" and initial["time_s"] == 0.
    for rank, frame in before.items():
        columns = ["pressure_pa", "temperature_k", "velocity_m_s"]
        if initial["check_conserved"]:
            columns += ["density_kg_m3", "total_energy_j_m3"]
        columns += ["Y_" + name for name in initial["species"]]
        expected = np.column_stack([frame[k] for k in columns])
        raw = np.fromfile(plan / f"Decomp/gas.{rank:03d}", "<f8")
        np.testing.assert_array_equal(raw.reshape(expected.shape), expected)

    def balance(path, key):
        with (path / "balance.csv").open() as stream:
            return {r["quantity"]: float(r[key]) for r in csv.DictReader(stream) if r["step"] == "1"}

    old = balance(source / "start", "current")
    new = balance(run, "initial")
    assert old.keys() == new.keys()
    for key, value in old.items():
        assert math.isclose(new[key], value, rel_tol=1.e-9, abs_tol=1.e-26), key

    first = data(trial, 1)
    if "pdf" in meta:
        assert all("fuel_variance" in v and "mean_state_heat_release_w_m3" in v for v in first.values())
        from combustor_vtk import read_mesh
        from vtkmodules.util.numpy_support import vtk_to_numpy
        with (run / "samples.csv").open() as stream:
            samples = list(csv.DictReader(stream))
        with (run / "chemistry.csv").open() as stream:
            reports = list(csv.DictReader(stream))
        assert len(samples) == len(reports) == 2
        for i, (row, report) in enumerate(zip(samples, reports), 1):
            assert int(report["active"]) == 2 * 132 * 4
            assert int(row["draw"]) == i and row["model"] == meta["pdf"]["model"]
            assert float(row["min_Y"]) >= -2.e-13 and float(row["max_center_error"]) < 1.e-13
            assert 0. < float(row["mixed_kg"]) < float(row["forced_kg"])
            assert float(row["max_variance_error"]) < 1.e-18
            # Trace radicals in this particular hot start must not erase
            # the independently sampled fuel and energy deviations.
            assert int(row["balanced"]) > 0 and int(row["contracted"]) == 0
            assert float(row["variance_loss_kg"]) < 1.e-26
            assert int(row["noisy"]) > 0 and int(row["two_way_faces"]) > 0
            if row["model"] == "reactant_root_v1":
                assert int(row["seeded" if i == 1 else "continued"]) > 0
                assert int(row["unresolved"]) == 0
            total = peak = 0.
            for rank in before:
                mesh = read_mesh(run / f"Visit/s{i}r{rank}.vtk")
                def col(key):
                    return vtk_to_numpy(mesh.GetCellData().GetArray(key))
                wet = col("FluidMask") > 0
                total += np.sum((col("Density") * col("CellVolume") * col("PdfFuelVariance"))[wet])
                peak = max(peak, np.max(np.abs(col("HeatReleaseRate") - col("MeanStateHeatReleaseRate"))))
            assert math.isclose(total, float(row["reacted_kg"]), rel_tol=1.e-13)
            assert peak > 1.e-3
    elif meta["chemistry"] == "pasr_algebraic_v1":
        assert meta["reactor"] == "constant_volume" and meta["mixing"]["c_z"] == 1.
        assert all("finite_rate_w_m3" in v and "pasr_fraction" in v for v in first.values())
        with (run / "chemistry.csv").open() as stream:
            reports = list(csv.DictReader(stream))
        assert len(reports) == 2
        from combustor_vtk import read_mesh
        from vtkmodules.util.numpy_support import vtk_to_numpy
        for report in reports:
            assert int(report["active"]) == 2 * 132
            assert 0. < float(report["reacting_mass_kg"]) < float(report["sampled_mass_kg"])
            assert abs(float(report["heat_estimate_J"]) -
                       float(report["complete_heat_estimate_J"])) > 1.e-12
            values = []
            for rank in before:
                frame = read_mesh(run / "Visit" / f"s{report['step']}r{rank}.vtk")
                def column(name):
                    return vtk_to_numpy(frame.GetCellData().GetArray(name))
                wet = column("FluidMask") != 0
                fraction = column("PaSRFraction")[wet]
                values.extend(fraction)
                np.testing.assert_allclose(column("HeatReleaseRate")[wet],
                                           fraction * column("FiniteRateHeatReleaseRate")[wet],
                                           rtol=3.e-15, atol=1.e-30)
            assert len(values) == 132 and 0. <= min(values) < .999 and max(values) <= 1.
    elif meta["solver"] == "pressure":
        target = data(source, 2)
        # Original pressure run s1 to s2 against import of s1 and one step.
        for key in ("temperature_k", "pressure_pa", "velocity_m_s", "density_kg_m3",
                    "total_energy_j_m3", *("Y_" + name for name in meta["species"])):
            diff = max(float(np.max(np.abs(first[r][key] - target[r][key]))) for r in target)
            peak = max(float(np.max(np.abs(target[r][key]))) for r in target)
            print(key, "max difference", diff)
            assert diff < 1.e-8 * max(1., peak), key
    end = inventory(plan, run, step=2, ports_run=run, exchange_run=run, balance_from=0, wall_heat=True)
    err = max(abs(v["defect_kg"]) for v in end["exchange"]["elements"].values())
    nested = meta.get("pressure", {}).get("coupling") == "nested"
    assert end["time_s"] == (5.e-7 if nested else 2.e-8) and err < 1.e-21
    if nested:
        with (run / "pressure.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 2
        for row in rows:
            assert float(row["bicgstab_true_relative"]) <= 1.e-9 and int(row["halvings"]) == 0
            assert max(float(row[k]) for k in
                       ("eos_relative", "velocity_over_sound", "conserved_relative")) <= 2.e-12
    print(meta["solver"], "max element defect kg", err, "initial deltas",
          {k: new[k]-v for k, v in old.items() if v != new[k]})


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
    if sys.argv[1] == "check":
        check(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        generate(*(Path(p) for p in sys.argv[1:]))
