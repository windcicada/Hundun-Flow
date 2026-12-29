# SPDX-License-Identifier: Apache-2.0
"""A droplet crosses an inlet before its free endpoint leaves the aperture."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess

from combustor import inputs


def setup(work, solver, exchange=False):
    deck = inputs(solver, "hydrogen.yaml")
    deck["mesh"] = dict(cells=[16, 4, 4], length_m=[.016, .004, .004])
    deck["amr"] = dict(block_cells=4, fine=[dict(lo_m=[0., 0., 0.], hi_m=[.004, .004, .004])])
    deck["run"].update(output="../run", max_dt=4.e-8, diagnostics_interval=1)
    if solver == "pressure":
        deck["pressure"] = dict(time_integrator="gkc")
    jet = dict(stream="premix", temperature_k=1450., direction=[1., 0., 0.],
               mass_flow_rate_kg_per_s=24.e-6)
    deck["boundaries"]["x-"] = dict(type="no_slip", patches=[
        dict(zone=1, lo_m=[0., 0.], hi_m=[.002, .004], state=jet)])
    deck["spray"] = dict(
        grid="amr", evaporation="abramzon_sirignano", seed=42,
        liquid=dict(vapor="H2O", density_kg_m3=990., heat_capacity_j_kg_k=4180.,
                    tension_n_m=.07, viscosity_pa_s=.00055, reference_k=320.,
                    latent_j_kg=2.4e6, saturation_pa=10500., temperature_range_k=[300., 450.]),
        maximum_local_parcels=128, max_cfl=.45,
        injectors=[dict(id=i, origin_m=[1.6e-6, y, .00125], axis=[-.8, .6, 0.],
                        cone_half_angle_rad=0., speed_m_per_s=100., mass_flow_rate_kg_per_s=11.e-6,
                        represented_mass_per_parcel_kg=4.e-13, droplet_diameter_m=8.e-6,
                        temperature_k=320.) for i, y in enumerate([.0019982, .00325], 1)])
    if exchange:
        deck["amr"]["profile"] = True
        deck["pressure"]["resolve_frequency_hz"] = 250000.
        deck["run"].update(max_dt=2.e-7, steps=2, output_interval=1, restart_interval=1)
        deck["spray"]["max_exchange_step_s"] = 4.e-8
    (work / "setup.json").write_text(json.dumps(deck, indent=2) + "\n")


def read(folder, name):
    with (folder / name).open() as f:
        return list(csv.DictReader(f))


def check(folder, exchange=False):
    spray = read(folder, "spray.csv")
    assert len(spray) == 10
    for step in (1, 2):
        ledger = {r["quantity"]: r for r in spray if int(r["step"]) == step}
        mass = ledger["density"]
        count = (5 if step == 1 else 11) if exchange else step
        assert int(mass["feed_count"]) == 2 * count
        assert int(mass["departed"]) == int(mass["parcels"]) == count
        assert int(mass["fine"]) == count
        parcels = [r for rank in (0, 1) for r in read(folder, f"drops{step}_{rank}.csv")]
        assert len(parcels) == count
        # The first injector crosses x=0 at y=1.9994 mm near 20 ns.
        # Completing the free flight would put it outside the 2 mm cut.
        # Only reflected parcels from the second injector remain.
        assert all(float(r["u_m_s"]) > 79. and float(r["y_m"]) > .00325 for r in parcels)
        ages = sorted(round(float(r["age_s"]) * 1.e9) for r in parcels)
        if exchange:
            assert ages == ([40] if step == 2 else []) + list(range(40, 200 * step + 1, 40))
            feed = [r for rank in (0, 1) for r in read(folder, f"feeds{step}_{rank}.csv")]
            assert sorted(int(r["injector_id"]) for r in feed) == [1, 2]
            for r in feed:
                assert int(r["next_ordinal"]) == count
                charge = float(r["injected_kg"]) + float(r["residual_kg"])
                assert abs(charge - 11.e-6 * 2.e-7 * step) < 1.e-26
        else:
            assert ages == [40, 80][:step]
        if step == 1 and not exchange:
            assert 1.59e-6 < float(parcels[0]["x_m"]) < 1.61e-6
            start = .5 * float(mass["injected"])
            # The escaped droplet evaporates for about half the time.
            ratio = (start - float(mass["escaped"])) / (start - float(mass["liquid"]))
            assert .47 < ratio < .55
        x = ledger["momentum_x"]
        assert 6.35e-11 * count < float(x["wall_impulse"]) < 6.4e-11 * count
        assert abs(float(x["to_gas"])) < (1.e-13 if not exchange else .01 * float(x["wall_impulse"]))
        for name, values in ledger.items():
            assert abs(float(values["total_error"])) < (1.e-16 if name == "energy" else 1.e-19)
        sheet, = (r for r in read(folder, "surface.csv")
                  if r["side"] == "x-" and int(r["step"]) == step)
        assert abs(float(sheet["wall_area_m2"]) - 8.e-6) < 1.e-16
        assert abs(float(sheet["mass_in_kg_s"]) - 24.e-6) < 1.e-16
    assert max(abs(float(r["gas_liquid_error_kg"])) for r in read(folder, "elements.csv")) < 1.e-19


def run(args):
    args.work.mkdir()
    for solver in (("pressure",) if args.exchange else ("pressure", "density")):
        path = args.work / solver
        path.mkdir()
        shutil.copyfile(args.mechanism, path / "hydrogen.yaml")
        setup(path, solver, args.exchange)
        prefix = [args.launcher, "-n", "2", str(args.exe.resolve())]
        with (path / "case.log").open("w") as log:
            subprocess.run([*prefix, "start", "setup.json", "--case", "case"],
                           cwd=path, stdout=log, stderr=subprocess.STDOUT, check=True)
        check(path / "run", args.exchange)
        if solver == "pressure":
            with (path / "resume.log").open("w") as log:
                subprocess.run([*prefix, "resume", "case", "--from", "run", "--from-step", "1",
                                "--steps", "1", "--output", "r"],
                               cwd=path, stdout=log, stderr=subprocess.STDOUT, check=True)
            for group in ("Restart/s2", "plt2"):
                files = [p.relative_to(path / "run") for p in (path / "run" / group).rglob("*") if p.is_file()]
                assert files
                for f in files:
                    assert (path / "run" / f).read_bytes() == (path / "r" / f).read_bytes(), f


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--exchange", action="store_true", help="five spray intervals per GKC fluid step")
    run(parser.parse_args())
