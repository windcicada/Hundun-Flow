# SPDX-License-Identifier: Apache-2.0
"""Check a chemistry-off interval beginning at t=0, without re-running the solver.

Run combustor_fields.py with --exchange-run, --balance-from 1 and, for a
no-loss spray window, --spray-run. Pass CASE RUN and the JSON report here.
"""
import argparse
import csv
import json
import math
from pathlib import Path


def check(case, run, report):
    manifest = json.loads((case / "material.json").read_text())
    assert manifest["chemistry"] == "none" and manifest["chemistry_solver"] is None
    assert report["solver"] == manifest["solver"] and report["phase"] == manifest["phase"]
    ledger = report["exchange"]
    with (run / "species_step.csv").open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    expected = {(i, s) for i in range(1, report["step"] + 1) for s in manifest["species"]}
    assert len(rows) == len(expected)
    assert {(int(r["step"]), r["species"]) for r in rows} == expected
    assert all(float(r["reaction_kg"]) == 0 for r in rows)
    assert ledger["reaction_heat_at_reference_j"] == 0
    assert report["sum_y_max_error"] < 1.e-12
    defect = max(abs(t["defect_kg"]) for t in [ledger["mass"], *ledger["elements"].values()])
    assert defect < 1.e-11 * report["mass_kg"]
    phase = math.fsum(float(r["phase_kg"]) for r in rows)
    if "spray" in report:
        spray = report["spray"]
        loss = spray["injected_kg"] - spray["liquid_kg"]
        if manifest["spray"].get("reversible"):
            assert spray["reversible"] and any(float(r["phase_kg"]) != 0 for r in rows)
        else:
            assert loss > 0
        assert abs(phase - loss) < 1.e-12 * spray["injected_kg"]
        print("injected - remaining - vapor (kg)", loss - phase)
    else:
        assert phase == 0
    print(report["solver"], "steps", report["step"], "rows", len(rows),
          "gas and element max defect (kg)", defect, "vapor (kg)", phase)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("case", "run", "report"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    check(args.case, args.run, json.loads(args.report.read_text()))
