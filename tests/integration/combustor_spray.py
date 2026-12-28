# SPDX-License-Identifier: Apache-2.0
"""Prepare both native decks or inspect the accepted output of a dilute spray.

Run the two decks once on the same MPI rank count between prepare and inspect.
The constants below exercise data paths. They are not a liquid property fit.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil

from combustor import inputs, prepare


def mist(name):
    deck = inputs(name, "gas.yaml")
    deck["mechanism"]["phase"] = "gri30"
    del deck["streams"]["premix"]
    # Match the initial and supply states, to isolate the first droplet.
    deck["initial"].update(stream="air", temperature_k=1400., velocity_m_s=[10., 0., 0.])
    deck["boundaries"]["x-"]["state"] = dict(deck["initial"])
    deck["spray"] = dict(
        liquid=dict(vapor="CH3OH", density_kg_m3=780., heat_capacity_j_kg_k=2500.,
                    tension_n_m=.021, viscosity_pa_s=.00053, reference_k=320.,
                    latent_j_kg=1.1e6, saturation_pa=4.e4, temperature_range_k=[300., 450.]),
        evaporation="abramzon_sirignano", seed=42, block_cells=4,
        maximum_local_parcels=128, maximum_local_segments=2048,
        injectors=[dict(id=7, origin_m=[.0025, .0015, .0015], axis=[1., 0., 0.],
                        cone_half_angle_rad=.08, speed_m_per_s=19., mass_flow_rate_kg_per_s=8.e-6,
                        represented_mass_per_parcel_kg=5.e-13, droplet_diameter_m=8.e-6,
                        temperature_k=320.)])
    return deck


def build(work, exe, mechanism):
    work.mkdir()
    shutil.copyfile(mechanism, work / "gas.yaml")
    for name in ("pressure", "density"):
        prepare(exe, work, mist(name))


def collect(path, stem, step, partitions):
    for rank in range(partitions):
        with (path / f"{stem}{step}_{rank}.csv").open(encoding="ascii") as f:
            yield from csv.DictReader(f)


def inspect(work, ranks):
    assert (work/"pressure/liquid.asset").read_bytes() == (work/"density/liquid.asset").read_bytes()
    for step, count in ((1, 1), (2, 3)):
        previous = {}
        for name in ("pressure", "density"):
            case = work / name
            path = work / (name + "-out")
            meta = json.loads((case/"material.json").read_text())
            assert meta["spray"]["evaporation"] == "abramzon_sirignano"
            feed, = collect(path, "feeds", step, ranks)
            assert int(feed["injector_id"]) == 7 and int(feed["next_ordinal"]) == count
            total = float(feed["injected_kg"]) + float(feed["residual_kg"])
            assert math.isclose(total, 8.e-6 * step * 1.e-7, rel_tol=1e-12)
            drops = {(d["id_high"], d["id_low"]): d for d in collect(path, "drops", step, ranks)}
            assert len(drops) == count
            retained = math.fsum(float(d["mass_kg"]) * float(d["multiplicity"])
                                 for d in drops.values())
            assert 0. < retained < float(feed["injected_kg"])
            if previous:
                assert previous.keys() == drops.keys()
                if step == 1:
                    for key, d in drops.items():
                        for field in ("mass_kg", "diameter_m", "temperature_k", "u_m_s"):
                            assert math.isclose(float(d[field]), float(previous[key][field]), rel_tol=1.e-9)
            previous = drops
            print(name, step, count, "evaporated_kg", float(feed["injected_kg"])-retained)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    task = cli.add_subparsers(dest="task")
    generate = task.add_parser("prepare")
    generate.add_argument("work", type=Path)
    generate.add_argument("exe", type=Path)
    generate.add_argument("mechanism", type=Path)
    check = task.add_parser("inspect")
    check.add_argument("work", type=Path)
    check.add_argument("--ranks", type=int, default=2)
    args = cli.parse_args()
    if not args.task:
        cli.error("select prepare or inspect")
    if args.task == "prepare":
        build(args.work, args.exe.resolve(), args.mechanism)
    else:
        inspect(args.work, args.ranks)
