# SPDX-License-Identifier: Apache-2.0
"""Audit a completed fixed-block IMEX run with --trace-stages, without advancing it."""
import json
import math
from pathlib import Path
import sys


def opening_limit(deck, observation, start, end):
    """Rebuild the proposal independently of accepted retries and source integration."""
    full = float(observation["full_hz"])
    flow = float(observation["transport_hz"])
    ring = float(observation["ring_hz"])
    cfl = deck["cfl"]
    assert full > 0 and 0 <= flow and 0 <= ring <= full
    assert full == float(end["full_hz"]) and flow == float(end["transport_hz"])
    guarded = end["initial_guard"] != "smooth"
    assert start["guard"] == end["initial_guard"]
    veto = ("bulk", "trace", "wall", "unsupported", "strong", "jump", "resting")
    allowed = guarded and ring > 0. and observation["trigger"] == "1" and all(
        observation[k] == "0" for k in veto)
    assert allowed == (observation["eligible"] == "1")
    wave = cfl / full if guarded else math.inf
    if allowed:
        wave = min(cfl / ring, 1. / full)
    assert math.isclose(wave, float(end.get("wave_limit_s", math.inf)), rel_tol=2.e-12)
    hz = deck.get("resolve_frequency_hz", 0.)
    proposal = min(float(end["cap_s"]), wave, cfl / flow if flow else math.inf,
                   .05 / hz if hz else math.inf)
    assert math.isclose(float(start["dt_s"]), proposal, rel_tol=2.e-12)
    assert math.isclose(float(end["accepted_s"]), math.ldexp(proposal, -int(end["retries"])),
                        rel_tol=2.e-12)
    return int(allowed)


def verify(plan, trace):
    deck = json.loads((plan / "supersonic.json").read_bytes())
    assert deck["solver"] == "pressure" and deck["time_integrator"] == "imex" and "blocks" in deck
    options = deck.get("pressure_tolerances", {})
    nonlinear = options.get("nonlinear_tolerance", 1.e-10)
    cap = options.get("linear_relative_tolerance", 1.e-9)
    absolute = options.get("linear_absolute_tolerance", 1.e-30)
    policy = options.get("linear_policy", "fixed")
    opening = deck.get("local_opening_step", False)
    observation = start = None
    steps = eligible = 0
    configured = completed = False
    final = {}
    calls = iterations = tightened = accepted = 0
    keys = ("eos", "velocity", "state")
    for line in trace:
        if line.startswith("COMPLETED "):
            completed = True
        if opening and line.startswith(("GAS opening_step ", "GAS imex_check ", "GAS block_limit ")):
            _, event, *items = line.split()
            row = dict(item.split("=", 1) for item in items if "=" in item)
            if event == "opening_step":
                assert observation is None
                observation = row
            elif event == "imex_check" and row["phase"] == "initial":
                assert start is None
                start = row
            elif event == "block_limit":
                assert observation and start
                eligible += opening_limit(deck, observation, start, row)
                steps += 1
                observation = start = None
            continue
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
    report = dict(policy=policy, solves=calls, iterations=iterations, tightened=tightened,
                  accepted_stages=accepted)
    if opening:
        assert steps > 0 and not observation and not start
        report.update(opening_steps=steps, eligible_steps=eligible)
    return report


if __name__ == "__main__":
    with Path(sys.argv[2]).open(encoding="utf-8") as stream:
        print(json.dumps(verify(Path(sys.argv[1]), stream)))
