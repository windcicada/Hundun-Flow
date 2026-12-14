#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check paired COAST screen / Hundun monitor records before reporting timing."""
import argparse
import hashlib
import json
import math
import re
from decimal import Decimal, InvalidOperation
from pathlib import Path


def positive(value, name):
    if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
        raise ValueError("invalid " + name)
    return value


def decimal(token):
    number = Decimal(token.replace("D", "E").replace("d", "e"))
    if not number.is_finite() or number <= 0:
        raise ValueError("invalid COAST value " + token)
    return number


def parse_coast(screen):
    steps, times, dt_us, wall, chemistry = [], [], [], [], []
    state, start = "header", None
    for line in screen.splitlines():
        if re.search(r"\bistep\s+time\[s\]\s+dt\[us\]", line):
            if state != "header":
                raise ValueError("incomplete COAST step")
            state = "row"
        elif state == "row" and line.strip():
            fields = line.split()
            if len(fields) < 3:
                raise ValueError("incomplete COAST row")
            steps.append(int(fields[0]))
            try:
                time = Decimal(fields[1].replace("D", "E").replace("d", "e"))
            except InvalidOperation as exc:
                raise ValueError("invalid COAST time") from exc
            if not time.is_finite() or time < 0:
                raise ValueError("invalid COAST time")
            times.append(time)
            dt_us.append(decimal(fields[2]))
            state = "wall"
        elif "wall_step[s]" in line:
            if state != "wall":
                raise ValueError("unpaired COAST wall_step")
            wall.append(positive(float(decimal(line.split("wall_step[s]", 1)[1].split()[0])),
                                 "wall_step"))
            state = "header"
        elif "Chemistry reactor start time" in line:
            if start is not None:
                raise ValueError("duplicate chemistry start")
            start = float(line.split(":", 1)[1].strip().replace("D", "E"))
        elif "Chemistry reactor end time" in line:
            end = float(line.split(":", 1)[1].strip().replace("D", "E"))
            if start is None or not math.isfinite(end - start) or end < start:
                raise ValueError("unpaired chemistry interval")
            chemistry.append(end - start)
            start = None
    if state != "header" or start is not None or not steps:
        raise ValueError("incomplete COAST window")
    if any(b != a + 1 for a, b in zip(steps, steps[1:])):
        raise ValueError("nonconsecutive COAST steps")
    for pattern, expected in [(r"RESTART HEADER istep=\s*(\d+)", steps[0] - 1),
                              (r"RESTART TARGET lstep_abs=\s*(\d+)", steps[-1])]:
        values = re.findall(pattern, screen)
        if values and list(map(int, values)) != [expected]:
            raise ValueError("COAST restart window mismatch")
    return steps, times, dt_us, wall, chemistry


def compare(screen, rows, expected_start=None, expected_count=None, warmup=0):
    steps, times, dt_us, wall, chemistry = parse_coast(screen)
    if expected_start is not None and steps[0] != expected_start:
        raise ValueError("unexpected first step")
    if expected_count is not None and len(steps) != expected_count:
        raise ValueError("unexpected window length")
    if not 0 <= warmup < len(steps):
        raise ValueError("warmup leaves no timed steps")
    if len(rows) != len(steps):
        raise ValueError("different record counts")
    dt, elapsed = [], []
    for step, timestamp, printed, row in zip(steps, times, dt_us, rows):
        if "time" in row:
            actual_time = Decimal(str(positive(row["time"], "monitor time")))
            time_unit = Decimal(5).scaleb(timestamp.as_tuple().exponent - 1)
            if abs(actual_time - timestamp) > time_unit + actual_time * Decimal(2) ** -24:
                raise ValueError("different physical time at {}".format(step))
        if type(row["step"]) is not int or row["step"] != step:
            raise ValueError("different step at {}".format(step))
        if row["plan"] != rows[0]["plan"] or row["plan"] is None:
            raise ValueError("inconsistent Hundun plan")
        data = row["payload"]
        if data["timing_scope"] != "max_rank_advance":
            raise ValueError("unexpected Hundun timing scope")
        dt.append(positive(data["dt"], "dt"))
        elapsed.append(positive(data["seconds"], "seconds"))
        # The COAST summary rounds microseconds (e.g. 0.9919). Include only
        # half a printed unit and a single-precision rounding allowance.
        half_unit = Decimal(5).scaleb(printed.as_tuple().exponent - 1)
        actual = Decimal(str(dt[-1])).scaleb(6)
        if abs(actual - printed) > half_unit + actual * Decimal(2) ** -24:
            raise ValueError("different dt at {}".format(step))
    n = len(steps) - warmup
    c = math.fsum(wall[warmup:]) / n
    h = math.fsum(elapsed[warmup:]) / n
    return dict(coast=dict(steps=steps, time_s_display=[str(t) for t in times],
                           dt_us_display=[str(t) for t in dt_us],
                           wall_seconds=wall, mean_seconds=c,
                           chemistry_rank0_cpu_seconds=chemistry),
                hundun=dict(steps=steps, dt=dt, seconds=elapsed,
                            mean_seconds=h, records=rows),
                window=dict(first_timed_step=steps[warmup], last_step=steps[-1],
                            warmup=warmup, timed_count=n),
                ratio=None,
                comparability=dict(status="not_comparable", reasons=[
                    "Missing paired audit and per-rank COAST advance timings"]),
                scope="COAST master wall vs Hundun maximum-rank advance. "
                      "Means exclude warmup. Raw records include warmup. "
                      "CPU chemistry is separate. Matching printed dt and steps "
                      "does not establish input equivalence or equal timing boundaries.")


def terminal_checks(log, rows):
    """Pair the final outer audit with each committed dual-ESF monitor step."""
    pending = reference = None
    commits = []
    for line in log.splitlines():
        if line.startswith("reference_terminal_norm "):
            reference = unique_object(re.findall(r"\b(\w+)=(\S+)", line))
        elif line.startswith("cold_terminal_audit "):
            fields = unique_object(re.findall(r"\b(\w+)=(\S+)", line))
            if fields.get("passed") not in ("0", "1"):
                raise ValueError("missing terminal decision")
            pending = dict(passed=fields["passed"] == "1")
            if reference and "outer" in fields and reference.get("outer") == fields["outer"]:
                pending["reference"] = {k: float(reference[k]) for k in ("M", "E", "Y")}
                pending["outer"] = int(fields["outer"])
            reference = None
        elif line.startswith("step="):
            fields = unique_object(re.findall(r"\b(\w+)=(\S+)", line))
            index = len(commits)
            if pending is None or reference is not None or index >= len(rows):
                raise ValueError("unpaired terminal audit")
            row = rows[index]
            if (int(fields["step"]) != row["step"] or
                    not math.isclose(float(fields["seconds"]), row["payload"]["seconds"],
                                     rel_tol=1e-8)):
                raise ValueError("solver log and monitor disagree")
            data = row["payload"]
            if (("dt" in fields and not math.isclose(float(fields["dt"]), data["dt"], rel_tol=1e-8))
                    or ("attempts" in fields and int(fields["attempts"]) != data["attempts"])
                    or ("outer" in fields and int(fields["outer"]) != data["outer_iterations"])):
                raise ValueError("solver log and monitor disagree on step controls")
            commits.append(dict(step=row["step"], **pending))
            pending = None
    if pending is not None or reference is not None or len(commits) != len(rows):
        raise ValueError("incomplete terminal audit window")
    return commits


# The legacy clocks have different boundaries. A ratio requires a separate
# instrumented COAST trace plus the original strict audits, including warmup.
BUDGETS = {"mass", "energy", "CH4", "CO2", "CO", "H2", "O2", "H2O", "N2",
           "C", "H", "O", "N"}
IDENTITIES = ("state", "mesh", "partition", "boundary", "mechanism", "noise",
              "controls", "machine", "mpi", "output")


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate JSON key " + key)
        result[key] = value
    return result


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(value):
    return isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value) is not None


def bounded(value, limit, name):
    require(type(value) in (float, int) and 0 <= value < limit, "failed " + name)


def check_step(step, row, method):
    index = row["step"]
    require(type(step["step"]) is int and step["step"] == index, "step mismatch")
    require(positive(step["dt"], "dt") == row["payload"]["dt"], "full-precision dt mismatch")
    require(positive(step["time"], "time") == row["time"], "full-precision time mismatch")
    require(type(step["attempts"]) is int and step["attempts"] == 1, "retry")
    require(positive(step["cfl"], "directional CFL") <= 0.30, "directional CFL exceeded")
    require(step["terminal"] is True, "terminal failure")
    for key in ("M", "E", "Y"):
        bounded(step[key], 1e-4, "reference " + key)
    limit = positive(step["pressure_stop_limit"], "pressure stop limit")
    bounded(step["pressure_stop_value"], limit, "pressure residual")
    residual = step["pressure_residual_" + method["pressure_stop_norm"]]
    # The original-equation audit and the solver stop use separate evaluations.
    bounded(residual, limit, "original-equation pressure residual")
    linf, l2 = step["pressure_residual_linf"], step["pressure_residual_l2"]
    bounded(linf, math.inf, "pressure Linf")
    bounded(l2, math.inf, "pressure L2")
    require(linf <= l2 <= linf * math.sqrt(method["pressure_residual_cells"]) * (1 + 1e-12),
            "inconsistent pressure norms")
    terms = step["budgets"]
    require(isinstance(terms, dict) and set(terms) == BUDGETS, "budget coverage")
    for name, values in terms.items():
        require(isinstance(values, list) and len(values) >= 2 and
                all(type(v) in (float, int) and math.isfinite(v) for v in values),
                "invalid terms for " + name)
        scale = max(1e-30, max(map(abs, values)))
        bounded(abs(math.fsum(values)) / scale, 1e-6, "raw budget " + name)


def verify_pair(report, evidence, raw):
    """Validate the supplied measurements. Hashes bind records, not authorship."""
    require(evidence["schema"] == "paired-hot-v1", "unknown evidence schema")
    require(report["terminal_audit"]["status"] == "passed", "missing or failed Hundun terminal audit")
    for name in ("screen", "monitor", "log"):
        require(evidence[name + "_sha256"] == hashlib.sha256(raw[name]).hexdigest(),
                "stale " + name + " evidence")
    rows = report["hundun"]["records"]
    for side in ("coast", "hundun"):
        source = evidence[side]
        require(digest(source["build_sha256"]), "missing build identity")
        method = source["method"]
        for key in IDENTITIES:
            require(digest(method[key]), "invalid " + key + " identity")
        require(method["precision"] == "fp64", "unmatched arithmetic precision")
        require(method["timing_scope"] == "max_rank_advance" and
                method["advance_clock"] == "cfl_through_attempts_v1", "unmatched clock")
        require(method["pressure_stop_norm"] in ("l2", "linf"), "pressure norm unavailable")
        require(method["pressure_algorithm_used"] in ("bicgstab", "iccg", "fgmres"),
                "pressure algorithm unavailable")
        for key in ("ranks", "pressure_residual_cells"):
            require(type(method[key]) is int and method[key] > 0, "invalid " + key)
        require(isinstance(source["steps"], list) and len(source["steps"]) == len(rows),
                side + " audit length mismatch")
        restart = source["restart"]
        require(type(restart["step"]) is int and restart["step"] == rows[-1]["step"],
                "restart endpoint mismatch")
        for key in ("field", "flux", "cache"):
            bounded(restart[key], 1e-11, side + " restart " + key)
    method = evidence["hundun"]["method"]
    require(method == evidence["coast"]["method"], "method or input mismatch")
    for previous, current in zip(rows, rows[1:]):
        expected = previous["time"] + current["payload"]["dt"]
        require(current["time"] > previous["time"] and
                math.isclose(current["time"], expected, rel_tol=2e-15),
                "inconsistent physical-time sequence")
    maxima = []
    for c, h, row, audit in zip(evidence["coast"]["steps"], evidence["hundun"]["steps"],
                                rows, report["terminal_audit"]["steps"]):
        for side, step in (("coast", c), ("hundun", h)):
            try:
                check_step(step, row, method)
            except (ValueError, KeyError) as exc:
                raise ValueError("{} step {}: {}".format(side, row["step"], exc)) from exc
        require(c["pressure_stop_limit"] == h["pressure_stop_limit"], "pressure threshold mismatch")
        data = row["payload"]
        # The cold audit indexes sweeps from zero. The monitor counts them.
        require(type(data["outer_iterations"]) is int and data["outer_iterations"] > 0 and
                audit["outer"] + 1 == data["outer_iterations"], "stale terminal sweep")
        for key in ("M", "E", "Y"):
            require(audit["reference"][key] == h[key], "terminal residual mismatch")
        require(data["field_bits"] == 64 and data["advance_clock"] == method["advance_clock"]
                and data["advance_ranks"] == method["ranks"], "monitor precision or clock mismatch")
        mean = positive(data["advance_mean_s"], "advance mean")
        rank0 = positive(data["advance_rank0_s"], "advance rank zero")
        maximum = data["seconds"]
        total = mean * method["ranks"]
        # If rank zero was faster, some other rank attained the maximum.
        lower = maximum if rank0 == maximum else rank0 + maximum
        upper = rank0 + (method["ranks"] - 1) * maximum
        require(rank0 <= maximum and math.isfinite(total) and
                lower <= total * (1 + 1e-12) and total <= upper * (1 + 1e-12),
                "inconsistent monitor advance timings")
        require(data["cfl_definition"] == "directional_max" and
                data["committed_convective_cfl_directional"] == h["cfl"] and
                type(data["attempts"]) is int and data["attempts"] == 1,
                "monitor CFL or attempts mismatch")
        for key in ("pressure_stop_norm", "pressure_algorithm_used", "pressure_residual_cells"):
            require(data[key] == method[key], "monitor method mismatch " + key)
        for key in ("pressure_residual_linf", "pressure_residual_l2",
                    "pressure_stop_value", "pressure_stop_limit"):
            require(data[key] == h[key], "monitor residual mismatch " + key)
        require(data["pressure_original_l2"] == data["pressure_stop_value"] and
                data["pressure_original_l2_limit"] == data["pressure_stop_limit"] and
                data["pressure_iccg"] is (data["pressure_algorithm_used"] == "iccg"),
                "conflicting legacy pressure fields")
        ranks = c["rank_seconds"]
        require(isinstance(ranks, list) and len(ranks) == method["ranks"], "COAST rank coverage")
        maxima.append(max(positive(v, "rank time") for v in ranks))
    timed = maxima[report["window"]["warmup"]:]
    coast_mean = math.fsum(timed) / len(timed)
    ratio = positive(report["hundun"]["mean_seconds"] / coast_mean, "ratio")
    return dict(status="comparable", reasons=[], timing_scope="max_rank_advance",
                method=method, coast_build_sha256=evidence["coast"]["build_sha256"],
                hundun_build_sha256=evidence["hundun"]["build_sha256"],
                coast_max_seconds=maxima, coast_mean_seconds=coast_mean), ratio


def apply_evidence(report, evidence, raw):
    try:
        decision, ratio = verify_pair(report, evidence, raw)
    except (ValueError, ArithmeticError, KeyError, TypeError, IndexError) as exc:
        decision = dict(status="not_comparable", reasons=[str(exc)])
        ratio = None
    report.update(comparability=decision, ratio=ratio)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("coast", "hundun", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--hundun-log", type=Path,
                        help="dual-ESF stdout including terminal audits and committed steps")
    parser.add_argument("--evidence", type=Path,
                        help="paired-hot-v1 instrumented clocks and audit records")
    parser.add_argument("--first-step", type=int, help="first step including warmup")
    parser.add_argument("--count", type=int, help="records per side including warmup")
    parser.add_argument("--warmup", type=int, default=0)
    args = parser.parse_args()
    try:
        inputs = {str(p): p.read_bytes() for p in (args.coast, args.hundun)}
        screen = inputs[str(args.coast)].decode("utf-8")
        rows = [json.loads(line, object_pairs_hook=unique_object)
                for line in inputs[str(args.hundun)].splitlines()]
        report = compare(screen, rows, args.first_step, args.count, args.warmup)
        report["terminal_audit"] = dict(status="unverified")
        if args.hundun_log:
            log = args.hundun_log.read_bytes()
            inputs[str(args.hundun_log)] = log
            checks = terminal_checks(log.decode("utf-8"), rows)
            passed = all(item["passed"] for item in checks)
            report["terminal_audit"] = dict(status="passed" if passed else "failed",
                                             steps=checks)
        if args.evidence:
            payload = args.evidence.read_bytes()
            inputs[str(args.evidence)] = payload
            apply_evidence(report, json.loads(payload, object_pairs_hook=unique_object),
                           dict(screen=inputs[str(args.coast)], monitor=inputs[str(args.hundun)],
                                log=log if args.hundun_log else None))
        report["inputs"] = {p: hashlib.sha256(b).hexdigest() for p, b in inputs.items()}
        encoded = json.dumps(report, indent=2, allow_nan=False)
        with args.output.open("x", encoding="utf-8") as out:
            out.write(encoded + "\n")
    except (ValueError, ArithmeticError, KeyError, TypeError, IndexError, OSError) as exc:
        parser.error(str(exc))
    fields = ("window", "ratio", "comparability", "scope", "terminal_audit")
    print(json.dumps({k: report[k] for k in fields}, indent=2))


if __name__ == "__main__":
    main()
