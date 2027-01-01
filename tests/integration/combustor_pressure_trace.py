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
    estimate = ring
    peaks = ("supply", "ring_wave_hz", "ring_diffusion_hz")
    if any(k in observation for k in peaks):
        assert observation["supply"] in ("0", "1")
        w, d = (float(observation[k]) for k in peaks[1:])
        assert 0. <= w <= ring and 0. <= d <= ring and w + d >= ring
        if observation["supply"] == "1":
            estimate = w + d
    if allowed:
        wave = max(wave, min(cfl / estimate, 1. / full))
    hz = deck.get("resolve_frequency_hz", 0.)
    ceiling = min(float(end["cap_s"]), cfl / flow if flow else math.inf,
                  .05 / hz if hz else math.inf)
    if deck.get("local_opening_step") == "passive":
        audit = observation["audit"]
        assert audit["veto"] in ("0", "1") and observation["supply"] == "1"
        assert math.isclose(float(audit["ordinary_s"]), wave, rel_tol=2.e-12)
        excess = float(audit["wave_excess_hz"])
        bound = max(float(end["wave_hz"]) + float(end["diffusion_hz"]), excess + flow)
        assert 0. <= excess <= float(end["wave_hz"]) and bound >= full
        assert math.isclose(float(audit["full_bound_hz"]), bound, rel_tol=2.e-12)
        extended = allowed and float(audit["ordinary_s"]) > cfl / full and audit["veto"] == "0"
        if observation.get("first_table") == "segmented":
            assert extended and start["guard"] == "unclassified"
        if extended:
            gamma = 1. - math.sqrt(.5)
            c = min(.42, cfl)
            wave = max(wave, min(1. / bound, c / (gamma * estimate)))
            if deck.get("imex_table") == "segmented" and start["guard"] == "unclassified":
                limit = min(1.35 / bound, 1.35 / full, 1. / estimate, c / (gamma * estimate),
                            c / (gamma * full), 3. / full, 6. * c / full)
                proposal = min(ceiling, math.nextafter(limit, 0.))
                # A first chemical half-step can fail before pressure_begin.
                first = observation.get("first_table")
                if first == "segmented" or (first is None and float(audit["stage_s"]) == proposal):
                    wave = proposal
        assert math.isclose(float(audit["stage_s"]), wave, rel_tol=2.e-12)
    assert math.isclose(wave, float(end.get("wave_limit_s", math.inf)), rel_tol=2.e-12)
    proposal = min(ceiling, wave)
    assert math.isclose(float(start["dt_s"]), proposal, rel_tol=2.e-12)
    assert math.isclose(float(end["accepted_s"]), math.ldexp(proposal, -int(end["retries"])),
                        rel_tol=2.e-12)
    return int(allowed)


def segments(begin, end, entries, cfl):
    """Only the accepted attempt has to complete all three endpoints."""
    assert begin["replay"] == begin["attempt"] == end["retries"] == "0"
    t, dt = float(begin["t_s"]), float(begin["dt_s"])
    assert dt == float(end["accepted_s"]) > 0.
    gamma = 1. - math.sqrt(.5)
    rows = iter(entries)

    def take(name):
        kind, row = next(rows, (None, None))
        assert kind == name, (kind, name)
        return row

    def close(value, target):
        assert math.isclose(float(value), target, rel_tol=2.e-12), (value, target)

    for i in range(4):
        stage = take("pressure_stage")
        assert int(stage["gkc"]) == i and stage["accepted"] == "1"
        close(stage["h_s"], dt / 6. if i else 0.)
        close(stage["at_s"], t + dt * ((2 * i - 1) / 6. if i else 0.))
        if not i:
            continue
        point = take("imex_weighted" if i == 3 else "imex_endpoint")
        assert point["admissible"] == "1" and (i == 3 or int(point["level"]) == i)
        part = take("imex_segment")
        assert int(part["level"]) == i and part["accepted"] == "1"
        close(part["dt_s"], dt / 3.)
        close(part["h_s"], dt / 6.)
        state = take("imex_check")
        assert state["phase"] == ("transport" if i == 3 else f"segment{i}")
        close(part["full_cfl"], float(state["full_cfl"]) / 3.)
    source = take("imex_check")
    assert source["phase"] == "source" and next(rows, None) is None
    for kind, row in entries:
        if kind == "imex_check":
            assert row["guard"] == row["cumulative"] == "unclassified"
            assert row["wave_ok"] == row["transport_ok"] == "1"
            assert 0. < float(row["full_cfl"]) <= float(row["peak_cfl"]) <= 1.35
            assert 0. <= float(row["transport_cfl"]) <= cfl
    peak = float(source["peak_cfl"])
    close(end["stage_cfl"], peak / 6.)
    close(end["legacy_diag_cfl"], gamma * peak)
    assert gamma * peak <= min(.42, cfl)


def forcing(row, trial, previous, recent, policy, cap, nonlinear):
    """Reconstruct the tolerance from evaluations and previously applied corrections."""
    seed = row["kind"] == "seed"
    assert seed or (row["kind"] == "correct" and trial and trial["action"] == "solve")
    full = not seed and trial["mode"] in ("full", "refresh")
    defect = 0. if seed else max(float(trial[k]) for k in ("eos", "velocity", "state"))
    assert float(row["defect"]) == defect and float(row["previous"]) == previous
    assert row["full"] == str(int(full)) and row["policy"] == policy
    eta, source, tail = cap, "seed" if seed else "fixed", False
    if policy == "inexact" and not seed:
        source = "cap"
        if full and 0. < defect < previous:
            ratio = defect / previous
            eta = min(cap, max(min(1.e-9, cap), .9 * ratio * ratio))
            source = "ratio"
        elif recent:
            eta = recent
            source = "restart" if full and previous else "reuse"
        tail = defect <= 10. * nonlinear and nonlinear < eta
        if tail:
            eta = nonlinear
        if row["applied"] == "1":
            recent = eta
            if full:
                previous = defect
    assert row["forcing"] == source and row["tail"] == str(int(tail))
    assert row["tightened"] == str(int(eta < cap))
    assert 0. < float(row["eta"]) <= cap and math.isclose(float(row["eta"]), eta, rel_tol=2.e-12)
    return previous, recent, eta


def verify(plan, trace):
    deck = json.loads((plan / "supersonic.json").read_bytes())
    assert deck["solver"] == "pressure" and deck["time_integrator"] == "imex" and "blocks" in deck
    options = deck.get("pressure_tolerances", {})
    nonlinear = options.get("nonlinear_tolerance", 1.e-10)
    cap = options.get("linear_relative_tolerance", 1.e-9)
    absolute = options.get("linear_absolute_tolerance", 1.e-30)
    policy = options.get("linear_policy", "fixed")
    opening = deck.get("local_opening_step", False)
    requested = deck.get("imex_table") == "segmented"
    if "imex_table" in deck:
        assert requested and opening == "passive" and deck.get("pressure_coupling") == "receiver"
    declared = segmented = False
    history = []
    segmented_steps = retries = 0
    observation = start = None
    steps = eligible = 0
    configured = completed = False
    receiver = False
    wall_trace = None
    trial = stage = None
    pending = seeded = False
    begin = replay = None
    stage_iterations = 0
    previous = recent = 0.
    ratios = tails = rebuilds = 0
    calls = iterations = tightened = accepted = 0
    keys = ("eos", "velocity", "state")
    for line in trace:
        if line.startswith("GAS imex_table="):
            assert requested and not declared and line.strip() == "GAS imex_table=segmented selection=conditional"
            declared = True
            continue
        if requested and line.startswith("GAS imex_retry "):
            retry = dict(x.split("=", 1) for x in line.split()[2:] if "=" in x)
            assert int(retry["pass"]) == retries
            assert float(retry["dt_s"]) == math.ldexp(float(start["dt_s"]), -retries)
            retries += 1
            segmented = False
        if segmented and line.startswith(("GAS pressure_stage ", "GAS imex_endpoint ", "GAS imex_segment ",
                                         "GAS imex_check ", "GAS imex_weighted ")):
            _, event, *items = line.split()
            history.append((event, dict(x.split("=", 1) for x in items if "=" in x)))
        if line.startswith("GAS pressure_response="):
            assert not receiver and line.strip() == "GAS pressure_response=receiver diffusion_refresh=first_corrected_seed"
            receiver = True
            continue
        if line.startswith("GAS wall_trace="):
            assert wall_trace is None and line.strip() == "GAS wall_trace=acoustic"
            wall_trace = "acoustic"
            continue
        if replay and line.startswith(("GAS pressure_", "GAS imex_retry ")):
            if replay == "cell":
                assert line.strip() == "GAS pressure_replay=cell"
                replay = "begin"
                continue
            if replay == "retry":
                assert line.startswith("GAS imex_retry ")
                retry = dict(x.split("=", 1) for x in line.split()[2:] if "=" in x)
                assert retry["pass"] == begin["attempt"] and retry["dt_s"] == begin["dt_s"]
                replay = None
                continue
            assert line.startswith("GAS pressure_begin ")
        if line.startswith("COMPLETED "):
            completed = True
        if opening and line.startswith(("GAS opening_step ", "GAS opening_audit ", "GAS imex_check ", "GAS block_limit ")):
            _, event, *items = line.split()
            row = dict(item.split("=", 1) for item in items if "=" in item)
            if event == "opening_step":
                assert observation is None
                observation = row
            elif event == "opening_audit" and row["phase"] == "initial":
                assert observation and "audit" not in observation
                observation["audit"] = row
            elif event == "imex_check" and row["phase"] == "initial":
                assert start is None
                start = row
            elif event == "block_limit":
                assert observation and start
                if requested:
                    assert declared and begin and int(begin["attempt"]) == int(row["retries"]) == retries
                    assert row["table"] == ("segmented" if segmented else "gkc")
                    if segmented:
                        segments(begin, row, history, deck["cfl"])
                        segmented_steps += 1
                    else:
                        assert stage == 3 and row["stage_cfl"] == row["legacy_diag_cfl"]
                    segmented, retries, begin = False, 0, None
                    history.clear()
                eligible += opening_limit(deck, observation, start, row)
                steps += 1
                observation = start = None
            continue
        if not line.startswith("GAS pressure_"):
            continue
        _, event, *items = line.split()
        row = dict(item.split("=", 1) for item in items if "=" in item)
        if event == "pressure_tolerances":
            assert row["linear_policy"] == policy and row["history"] == "stage_local"
            assert float(row["nonlinear"]) == nonlinear and float(row["linear_relative"]) == cap
            assert float(row["linear_absolute_kg_s"]) == absolute
            configured = True
        elif event == "pressure_begin":
            assert not pending
            if replay:
                assert row["replay"] == "1"
                assert all(row[k] == begin[k] for k in ("t_s", "dt_s", "attempt"))
            assert not segmented
            if "table" in row:
                assert declared and row["table"] == "segmented" and row["attempt"] == row["replay"] == "0"
                segmented = True
            if requested:
                assert int(row["attempt"]) == retries
                assert float(row["dt_s"]) == math.ldexp(float(start["dt_s"]), -retries)
                if not retries and row["replay"] == "0":
                    assert "first_table" not in observation
                    observation["first_table"] = row.get("table", "gkc")
            begin, replay = row, None
            stage_iterations = 0
            stage, trial, seeded = 0, None, False
            previous = recent = 0.
        elif event == "pressure_solve":
            calls += 1
            iterations += int(row["iterations"])
            stage_iterations += int(row["iterations"])
            assert stage == int(row["stage"]) and 1 <= stage <= (3 if segmented else 2)
            if row["kind"] == "seed":
                assert trial is None and not seeded
                seeded = True
            else:
                assert pending and all(math.isfinite(float(trial[k])) for k in keys)
                pending = False
            previous, recent, eta = forcing(row, trial, previous, recent, policy, cap, nonlinear)
            ratios += row["forcing"] == "ratio"
            tails += row["tail"] == "1"
            tightened += int(eta < cap)
            # Discarded corrections do not contribute to the forcing history.
            assert row["applied"] in ("0", "1") and row["ok"] in ("0", "1")
            assert row["applied"] != "1" or row["ok"] == "1"
            rhs, limit = float(row["rhs"]), float(row["limit"])
            assert math.isfinite(rhs) and rhs >= 0. and float(row["initial"]) == rhs
            assert math.isclose(limit, max(absolute, eta * rhs), rel_tol=2.e-12)
            if row["ok"] == "1":
                assert 0. <= float(row["residual"]) <= limit
        elif event == "pressure_eval":
            assert not pending and stage == int(row["stage"]) and float(row["threshold"]) == nonlinear
            refresh = trial is not None and trial["action"] == "rebuild"
            assert refresh == (row["mode"] == "refresh")
            # Early donor refresh forces pass two to be full instead of the
            # second inner prediction after a smooth corrected first pass.
            early = (stage == 2 and seeded and row["pass"] == "2" and row["mode"] == "full"
                     and trial and trial["mode"] == "inner" and trial["action"] == "solve"
                     and trial["guard"] == "smooth" and float(trial["eos"]) > 2.e-10)
            rebuilds += row["action"] == "rebuild"
            if early or row["action"] == "rebuild" or row["guard"] != "smooth":
                previous = recent = 0.
            trial = row
            pending = stage != 0 and row["action"] == "solve"
            if pending:
                assert float(row["eos"]) > nonlinear
        elif event == "pressure_stage":
            assert stage == int(row["gkc"]) and stage_iterations == int(row["iterations"])
            stage_iterations = 0
            if trial is not None:
                assert row["predicted"] == str(int(seeded))
            if pending:
                # report() announces "solve" before pressure_sweeps rejects
                # an inadmissible cell. No linear system ran for this pass.
                assert 1 <= stage <= (3 if segmented else 2) and row["accepted"] == "0"
                assert trial["mode"] in ("full", "refresh", "implicit")
                assert float(trial["eos"]) == math.inf and trial["pass"] == row["updates"]
                assert all(float(trial[k]) == float(row[k]) for k in keys)
                assert begin["replay"] in ("0", "1")
                replay = "retry" if segmented or begin["replay"] == "1" else "cell"
                pending = False
            if stage and row["accepted"] == "1":
                assert trial["mode"] in ("full", "refresh") and trial["action"] == "accept"
                assert all(0. <= float(row[k]) == float(trial[k]) <= nonlinear for k in keys)
                accepted += 1
            stage, trial, seeded = stage + 1, None, False
            previous = recent = 0.
    assert not pending and not replay
    assert configured and completed and accepted >= 2
    assert wall_trace == deck.get("wall_trace")
    assert receiver == (deck.get("pressure_coupling") == "receiver")
    report = dict(policy=policy, solves=calls, iterations=iterations, tightened=tightened,
                  accepted_stages=accepted, ratios=ratios, tails=tails, rebuilds=rebuilds)
    if opening:
        assert steps > 0 and not observation and not start
        report.update(opening_steps=steps, eligible_steps=eligible)
    if requested:
        assert declared and not segmented and not retries
        report.update(segmented_steps=segmented_steps, gkc_steps=steps-segmented_steps)
    return report


if __name__ == "__main__":
    with Path(sys.argv[2]).open(encoding="utf-8") as stream:
        print(json.dumps(verify(Path(sys.argv[1]), stream)))
