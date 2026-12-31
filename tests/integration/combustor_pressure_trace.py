# SPDX-License-Identifier: Apache-2.0
"""Audit a completed fixed-block IMEX run with --trace-stages, without advancing it."""
import json
import math
from pathlib import Path
import sys


def verify(plan, trace):
    deck = json.loads((plan / "supersonic.json").read_bytes())
    assert deck["solver"] == "pressure" and deck["time_integrator"] == "imex" and "blocks" in deck
    options = deck.get("pressure_tolerances", {})
    nonlinear = options.get("nonlinear_tolerance", 1.e-10)
    cap = options.get("linear_relative_tolerance", 1.e-9)
    absolute = options.get("linear_absolute_tolerance", 1.e-30)
    policy = options.get("linear_policy", "fixed")
    configured = completed = False
    final = {}
    calls = iterations = tightened = accepted = 0
    keys = ("eos", "velocity", "state")
    for line in trace:
        if line.startswith("COMPLETED "):
            completed = True
        if not line.startswith("GAS pressure_"):
            continue
        _, event, *items = line.split()
        row = dict(item.split("=", 1) for item in items if "=" in item)
        if event == "pressure_tolerances":
            assert row["linear_policy"] == policy
            assert float(row["nonlinear"]) == nonlinear and float(row["linear_relative"]) == cap
            assert float(row["linear_absolute_kg_s"]) == absolute
            configured = True
        elif event == "pressure_begin":
            final.clear()
        elif event == "pressure_solve":
            calls += 1
            iterations += int(row["iterations"])
            eta = float(row["eta"])
            assert row["policy"] == policy and 0. < eta <= cap
            if policy == "fixed" or row["kind"] == "seed":
                assert eta == cap
            tightened += int(eta < cap)
            # Count discarded solves too. Only applied corrections must pass.
            if row["applied"] == "1":
                bound = max(absolute, eta * float(row["rhs"]))
                assert math.isclose(float(row["limit"]), bound, rel_tol=2.e-12)
                assert row["ok"] == "1" and 0. <= float(row["residual"]) <= float(row["limit"])
        elif event == "pressure_eval":
            assert float(row["threshold"]) == nonlinear
            final[row["stage"]] = row
        elif event == "pressure_stage" and row["gkc"] != "0" and row["accepted"] == "1":
            last = final.pop(row["gkc"])
            assert last["mode"] in ("full", "refresh") and last["action"] == "accept"
            assert all(0. <= float(row[k]) == float(last[k]) <= nonlinear for k in keys)
            accepted += 1
    assert configured and completed and accepted >= 2
    return dict(policy=policy, solves=calls, iterations=iterations, tightened=tightened,
                accepted_stages=accepted)


if __name__ == "__main__":
    with Path(sys.argv[2]).open(encoding="utf-8") as stream:
        print(json.dumps(verify(Path(sys.argv[1]), stream)))
