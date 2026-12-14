#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check paired COAST screen / Hundun monitor records before reporting timing."""
import argparse
import hashlib
import json
import math
import re
from decimal import Decimal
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
    steps, dt_us, wall, chemistry = [], [], [], []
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
    return steps, dt_us, wall, chemistry


def compare(screen, rows, expected_start=None, expected_count=None, warmup=0):
    steps, dt_us, wall, chemistry = parse_coast(screen)
    if expected_start is not None and steps[0] != expected_start:
        raise ValueError("unexpected first step")
    if expected_count is not None and len(steps) != expected_count:
        raise ValueError("unexpected window length")
    if not 0 <= warmup < len(steps):
        raise ValueError("warmup leaves no timed steps")
    if len(rows) != len(steps):
        raise ValueError("different record counts")
    dt, elapsed = [], []
    for step, printed, row in zip(steps, dt_us, rows):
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
    return dict(coast=dict(steps=steps, dt_us_display=[str(t) for t in dt_us],
                           wall_seconds=wall, mean_seconds=c,
                           chemistry_rank0_cpu_seconds=chemistry),
                hundun=dict(steps=steps, dt=dt, seconds=elapsed,
                            mean_seconds=h, records=rows),
                window=dict(first_timed_step=steps[warmup], last_step=steps[-1],
                            warmup=warmup, timed_count=n),
                ratio=h/c,
                scope="COAST master wall vs Hundun maximum-rank advance. "
                      "Means exclude warmup. Raw records include warmup. "
                      "CPU chemistry is separate. Matching printed dt and steps "
                      "does not establish input equivalence or equal timing boundaries.")


def terminal_checks(log, rows):
    """Pair the final outer audit with each committed dual-ESF monitor step."""
    pending = None
    commits = []
    for line in log.splitlines():
        if line.startswith("cold_terminal_audit "):
            fields = dict(re.findall(r"\b(\w+)=(\S+)", line))
            if fields.get("passed") not in ("0", "1"):
                raise ValueError("missing terminal decision")
            pending = fields["passed"] == "1"
        elif line.startswith("step="):
            fields = dict(re.findall(r"\b(\w+)=(\S+)", line))
            index = len(commits)
            if pending is None or index >= len(rows):
                raise ValueError("unpaired terminal audit")
            row = rows[index]
            if (int(fields["step"]) != row["step"] or
                    not math.isclose(float(fields["seconds"]), row["payload"]["seconds"],
                                     rel_tol=1e-8)):
                raise ValueError("solver log and monitor disagree")
            commits.append(dict(step=row["step"], passed=pending))
            pending = None
    if pending is not None or len(commits) != len(rows):
        raise ValueError("incomplete terminal audit window")
    return commits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("coast", "hundun", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--hundun-log", type=Path,
                        help="dual-ESF stdout including terminal audits and committed steps")
    parser.add_argument("--first-step", type=int, help="first step including warmup")
    parser.add_argument("--count", type=int, help="records per side including warmup")
    parser.add_argument("--warmup", type=int, default=0)
    args = parser.parse_args()
    try:
        inputs = {str(p): p.read_bytes() for p in (args.coast, args.hundun)}
        screen = inputs[str(args.coast)].decode("utf-8")
        rows = [json.loads(line) for line in inputs[str(args.hundun)].splitlines()]
        report = compare(screen, rows, args.first_step, args.count, args.warmup)
        report["terminal_audit"] = dict(status="unverified")
        if args.hundun_log:
            log = args.hundun_log.read_bytes()
            inputs[str(args.hundun_log)] = log
            checks = terminal_checks(log.decode("utf-8"), rows)
            passed = all(item["passed"] for item in checks)
            report["terminal_audit"] = dict(status="passed" if passed else "failed",
                                             steps=checks)
        report["inputs"] = {p: hashlib.sha256(b).hexdigest() for p, b in inputs.items()}
        encoded = json.dumps(report, indent=2, allow_nan=False)
        with args.output.open("x", encoding="utf-8") as out:
            out.write(encoded + "\n")
    except (ValueError, ArithmeticError, KeyError, TypeError, IndexError, OSError) as exc:
        parser.error(str(exc))
    print(json.dumps({k: report[k] for k in ("window", "ratio", "scope", "terminal_audit")}, indent=2))


if __name__ == "__main__":
    main()
