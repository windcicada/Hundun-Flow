# SPDX-License-Identifier: Apache-2.0
"""Check the first gas step and one native continuation after a physical state import.

Arguments are the prepared case, start log, start output and resume output.
Each segment must include the respective accepted frame and species_step.csv.
"""
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from combustor_balance import exchange
from combustor_fields import inventory


def validate(case, log, first, resumed):
    meta = json.loads((case / "material.json").read_bytes())
    source = meta["initial_field"]
    initial, = (s for s in log.read_text().splitlines() if s.startswith("INITIAL_GAS "))
    values = dict(q.split("=") for q in initial.split()[1:])
    start = inventory(case, first, 1, ports_run=first, exchange_run=first, balance_from=0)
    before = start["initial_inventory"]
    ref = dict(mass_kg=before["mass_kg"], total_energy_j=before["total_energy_j"])
    for k, v in zip("xyz", before["momentum_kg_m_s"]):
        ref[f"p{k}_kg_m_s"] = v
    diff = {k: abs(float(values[k])-v) for k, v in ref.items()}
    scale = max(abs(ref[k]) for k in ref if "_kg_m_s" in k)
    assert diff["mass_kg"] <= 1.e-10*ref["mass_kg"]
    assert diff["total_energy_j"] <= 1.e-10*abs(ref["total_energy_j"])+1.e-6*ref["mass_kg"]
    assert max(diff[k] for k in diff if k.startswith("p")) <= 1.e-10*max(scale,ref["mass_kg"])
    end = inventory(case, resumed, 2, ports_run=resumed)
    end["exchange"] = exchange(resumed, meta, end, start)
    print(meta["solver"], "source", source["solver"], source["source_time_s"], "errors", diff)
    for a, b in ((before, start), (start, end)):
        assert b["input_check"] == "matched" and b["sum_y_max_error"] < 1.e-12
        ledger = b["exchange"]
        dt = b["time_s"] - a["time_s"]
        assert dt > 0. and math.isclose(dt, ledger["duration_s"], rel_tol=1.e-12)
        residual = b["mass_kg"]-a["mass_kg"]-dt*b["ports"]["net_in_kg_s"]
        bound = a["mass_kg"]*1.e-10
        groups = [rows.values() for rows in (ledger["species"], ledger["elements"])]
        peak = max(abs(q["defect_kg"]) for rows in groups for q in rows)
        assert max(abs(residual), peak, abs(ledger["mass"]["defect_kg"])) < bound
        print("step", b["step"], b["time_s"], "mass residual", residual, "max species/element", peak,
              "reference heat (J)", ledger["reaction_heat_at_reference_j"])


if __name__ == "__main__":
    validate(*(Path(a) for a in sys.argv[1:]))
