# SPDX-License-Identifier: Apache-2.0
"""Unequal tilted blocks, two distinct feeds, one gas mechanism and one MPI join."""
import csv
import json
import sys
from pathlib import Path

import combustor_blocks as channel


def generate(work, mechanism, phase, joined=False):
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
    print("PASS mixture diffusion", flux[-1])


if __name__ == "__main__":
    if sys.argv[1] in ("generate", "joined"):
        generate(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], sys.argv[1]=="joined")
    else:
        inspect(Path(sys.argv[2]))
