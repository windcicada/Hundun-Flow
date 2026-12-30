# SPDX-License-Identifier: Apache-2.0
"""Unequal tilted blocks, two distinct feeds, one gas mechanism and one MPI join."""
import csv
import json
import sys
from pathlib import Path

import combustor_blocks as channel


def generate(work, mechanism, phase, joined=False, hot=False):
    channel.generate(work, mechanism, phase, joined)
    path = work / "input.json"
    spec = json.loads(path.read_text())
    spec["streams"]["lean"] = dict(basis="mass", composition=dict(O2=.23, N2=.77))
    spec["streams"]["rich"] = dict(basis="mass", composition=dict(CH4=.16, N2=.84))
    spec["streams"]["gas"]["composition"] = dict(CH4=.02, O2=.15, N2=.83)
    zones = spec["boundaries"]["zones"]
    zones.pop(0)
    for k, (name, temp) in enumerate([("lean", 950.), ("rich", 600.)]):
        gas = dict(stream=name, temperature_k=temp, direction="normal",
                   mass_flow_rate_kg_per_s=channel.RATE*(k+1)/3)
        zones.append(dict(name=name, markers=[-5-k], type="inlet", state=gas))
    spec["transport"] = dict(model="mixture", species_diffusion="mixture_averaged",
                             turbulent_schmidt=.7)
    spec["run"]["restart_interval"] = 1
    if hot:
        spec["initial"].update(stream="lean", temperature_k=750.)
        spec["streams"]["rich"]["combustibles"] = ["CH4"]
        spec["streams"]["pilot"] = dict(fuel_stream="rich", oxidizer_stream="lean",
                                         equivalence_ratio=.88)
        # Axis follows the tilted duct. The ring straddles the MPI join.
        spec["initial_profile"] = dict(center_m=[-13/4096, 28.5/4096, 7.5/4096],
                                       axis=[3., 4., 0.], radius_m=.0014, width_m=.00185,
                                       temperature_k=1900., stream="pilot", blend="equivalence_ratio")
        spec["chemistry"] = dict(model="finite_rate")
        spec["turbulence"] = dict(model="vreman", turbulent_prandtl=.85)
    path.write_text(json.dumps(spec, indent=2))


def inspect(work):
    def rows(name):
        with (work / (name+".csv")).open() as f:
            return list(csv.DictReader(f))
    flux = rows("transport")
    assert len(flux) == 2
    for data in flux:
        assert float(data["diffusion_per_s"]) > 0
        assert float(data["max_hJ_W_m2"]) > 1.e-3
        assert float(data["max_sum_J_kg_m2_s"]) < 1.e-14
    for data in rows("ports"):
        name = data["face"]
        if name != "outlet":
            share = dict(walls=0., lean=1/3, rich=2/3)[name]
            assert abs(float(data["net_in_kg_s"])-share*channel.RATE) < 1.e-14
    for data in rows("balance"):
        scale = abs(float(data["initial"])) + abs(float(data["inward"]))
        assert abs(float(data["error"])) <= 1.e-19 + scale*1.e-11
    if (work / "chemistry.csv").is_file():
        assert any(float(r["heat_estimate_J"]) > 0. for r in rows("chemistry"))
        assert any(float(r["max_mu_t_Pa_s"]) > 0. for r in rows("kinetic"))
        original = {r["quantity"]: float(r["initial"]) for r in rows("balance")}
        assert original["CH4"] > 0. and original["O2"] > 0.
        assert abs(original["momentum_x"] / original["mass"] - 12.) < 1.e-12
        assert abs(original["momentum_y"] / original["mass"] - 16.) < 1.e-12
    print("PASS mixture diffusion", flux[-1])


def compare_seed(source, new):
    """Starting from the hot case's s1, repeat its second physical step."""
    def balance(path, step):
        with (path / "balance.csv").open() as f:
            return {r["quantity"]: r for r in csv.DictReader(f) if int(r["step"]) == step}
    start, end, first = balance(source, 1), balance(source, 2), balance(new, 1)
    assert len(start) > 5 and start.keys() == end.keys() == first.keys()
    for key, row in first.items():
        assert row["time_s"] == start[key]["time_s"]
        assert row["initial"] == start[key]["current"]
        assert row["current"] == end[key]["current"]
    for name in ("chemistry", "kinetic", "transport"):
        def last(folder):
            with (folder / (name + ".csv")).open() as f:
                return list(csv.reader(f))[-1][2:]
        assert last(source) == last(new)
    print("PASS new initial inventory and step diagnostics", len(first))


if __name__ == "__main__":
    if sys.argv[1] == "compare-seed":
        compare_seed(Path(sys.argv[2]), Path(sys.argv[3]))
    elif sys.argv[1] in ("generate", "joined", "hot", "hot-joined"):
        generate(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], sys.argv[1].endswith("joined"),
                 sys.argv[1].startswith("hot"))
    else:
        inspect(Path(sys.argv[2]))
