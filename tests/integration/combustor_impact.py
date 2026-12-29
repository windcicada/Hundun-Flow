# SPDX-License-Identifier: Apache-2.0
"""A droplet crosses an inlet before its free endpoint leaves the aperture."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess

from combustor import inputs


def setup(work, solver, exchange=False, baffle=False, heated=False):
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
    if baffle or heated:
        # A third drop crosses x=8 mm at 20 ns and y=3 mm at 30 ns.
        # Its free endpoint would already be gas again. A fourth one
        # crosses the same level boundary through the neighbouring gap.
        blocked = {(7, 2, 1)}
        if heated:
            blocked.add((13, 2, 1))
            (work / "zones.txt").write_text("6 2 1 x+ 11\n8 2 1 x- 12\n13 1 1 y+ 13\n")
            deck["internal_walls"] = dict(file="zones.txt", states={
                "11": {"temperature_k": 1900.}, "12": {"temperature_k": 600.},
                "13": {"temperature_k": 1000.}})
        (work / "baffle.d").write_bytes(bytes((x, y, z) not in blocked
                                              for z in range(4) for y in range(4)
                                              for x in range(16)))
        deck["obstacles"] = dict(type="no_slip", file="baffle.d")
        deck["amr"].update(fine=dict(lo_m=[0., 0., 0.], hi_m=[.004, .004, .004], keep=True),
                           adapt=dict(interval=1, hold=0, refine=.004, coarsen=.002,
                                      species_scale={"OH": 2.e-5}))
        if heated:
            deck["amr"]["fine"]["hi_m"][0] = .010
            deck["amr"]["adapt"]["protect_walls"] = False
        jets = deck["spray"]["injectors"]
        for i, y in enumerate([.0029982, .00125], 3):
            jets.append(dict(jets[0], id=i, origin_m=[.0080016, y, .00125]))
        if solver == "pressure":
            deck["pressure"]["resolve_frequency_hz"] = 250000.
    (work / "setup.json").write_text(json.dumps(deck, indent=2) + "\n")


def read(folder, name):
    with (folder / name).open() as f:
        return list(csv.DictReader(f))


def check(folder, exchange=False, baffle=False, heated=False):
    baffle = baffle or heated
    spray = read(folder, "spray.csv")
    assert len(spray) == 10
    for step in (1, 2):
        ledger = {r["quantity"]: r for r in spray if int(r["step"]) == step}
        mass = ledger["density"]
        count = (5 if step == 1 else 11) if exchange else step
        assert int(mass["feed_count"]) == (4 if baffle else 2) * count
        assert int(mass["departed"]) == count
        assert int(mass["parcels"]) == (3 if baffle else 1) * count
        if not baffle:
            assert int(mass["fine"]) == count
        parcels = [r for rank in (0, 1) for r in read(folder, f"drops{step}_{rank}.csv")]
        if baffle:
            free = [r for r in parcels if float(r["u_m_s"]) < -79.0 and float(r["x_m"]) < .008]
            hit = [r for r in parcels if float(r["u_m_s"]) > 79.0 and float(r["x_m"]) > .008]
            assert len(free) == len(hit) == count and len(parcels) == 3 * count
            for sign, group in ((1., hit), (-1., free)):
                assert sorted(round(float(r["age_s"]) * 1.e9) for r in group) == [40, 80][:step]
                for r in group:
                    age = float(r["age_s"])
                    assert abs(float(r["x_m"]) - .008 - sign * (80. * age - 1.6e-6)) < 1.e-8
                    assert float(r["y_m"]) > (.003 if sign > 0. else .00125)
            parcels = [r for r in parcels if float(r["x_m"]) < .001]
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
        if step == 1 and not exchange and not baffle:
            assert 1.59e-6 < float(parcels[0]["x_m"]) < 1.61e-6
            start = .5 * float(mass["injected"])
            # The escaped droplet evaporates for about half the time.
            ratio = (start - float(mass["escaped"])) / (start - float(mass["liquid"]))
            assert .47 < ratio < .55
        x = ledger["momentum_x"]
        impacts = count * (2 if baffle else 1)
        assert 6.35e-11 * impacts < float(x["wall_impulse"]) < 6.4e-11 * impacts
        assert abs(float(x["to_gas"])) < (1.e-13 if not exchange else .01 * float(x["wall_impulse"]))
        for name, values in ledger.items():
            assert abs(float(values["total_error"])) < (1.e-16 if name == "energy" else 1.e-19)
        sheet, = (r for r in read(folder, "surface.csv")
                  if r["location"] == "outer" and r["side"] == "x-" and int(r["step"]) == step)
        if baffle:
            walls = [r for r in read(folder, "surface.csv")
                     if r["location"] == "solid" and int(r["step"]) == step]
            area = 2.e-6 if heated else 1.e-6
            assert len(walls) == 6 and all(abs(float(r["area_m2"]) - area) < 1.e-18 for r in walls)
            if heated:
                heat = {int(z["zone"]): z for z in read(folder, "walls.csv") if int(z["step"]) == step}
                assert set(heat) == {11, 12, 13}
                power = {r["side"]: float(r["energy_in_W"]) for r in walls}
                for z, face in ((11, "x+"), (12, "x-"), (13, "y+")):
                    row = heat[z]
                    assert int(row["faces"]) == 1 and abs(float(row["area_m2"]) - 1.e-6) < 1.e-18
                    q = float(row["heat_into_gas_W"])
                    assert q * (1 if z == 11 else -1) > 0. and abs(q - power[face]) < 1.e-12
                assert all(abs(power[f]) < 1.e-14 for f in ("y-", "z-", "z+"))
        assert abs(float(sheet["wall_area_m2"]) - 8.e-6) < 1.e-16
        assert abs(float(sheet["mass_in_kg_s"]) - 24.e-6) < 1.e-16
    assert max(abs(float(r["gas_liquid_error_kg"])) for r in read(folder, "elements.csv")) < 1.e-19


def run(args):
    args.work.mkdir()
    for solver in (("pressure",) if args.exchange else ("pressure", "density")):
        path = args.work / solver
        path.mkdir()
        shutil.copyfile(args.mechanism, path / "hydrogen.yaml")
        setup(path, solver, args.exchange, args.baffle, args.heated)
        prefix = [args.launcher, "-n", "2", str(args.exe.resolve())]
        with (path / "case.log").open("w") as log:
            subprocess.run([*prefix, "start", "setup.json", "--case", "case"],
                           cwd=path, stdout=log, stderr=subprocess.STDOUT, check=True)
        check(path / "run", args.exchange, args.baffle, args.heated)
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
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--heated", action="store_true", help="three directed wall temperatures on two levels")
    mode.add_argument("--baffle", action="store_true", help="include an internal one-cell wall and a gap")
    mode.add_argument("--exchange", action="store_true", help="five spray intervals per GKC fluid step")
    run(parser.parse_args())
