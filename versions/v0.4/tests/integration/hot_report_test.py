#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Small synthetic COAST and Hundun monitor windows, including failure cases."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[4] / "tools" / "hot_report.py"
SPEC = importlib.util.spec_from_file_location("hot_report", str(SCRIPT))
REPORT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(REPORT)


def block(step):
    return (
        "Chemistry reactor start time : 1.0\n"
        "Chemistry reactor end time : 1.25\n"
        "istep time[s] dt[us] cpu[s]\n"
        "{} 0.0218 0.9919 36.7\n"
        "wall_elapsed[s] 10.0 wall_step[s] 2.0 wall_avg_summary[s] 2.0\n"
    ).format(step)


def record(i):
    return dict(step=i, plan=15, payload=dict(
        dt=9.918570412992266e-7, seconds=float(i), timing_scope="max_rank_advance"))


class ReportTest(unittest.TestCase):
    def setUp(self):
        self.log = "TCR RESTART HEADER istep= 1\nTCR RESTART TARGET lstep_abs= 3\n"
        self.log += block(2) + block(3)
        self.rows = [record(2), record(3)]

    def test_roundoff_and_warmup(self):
        result = REPORT.compare(self.log, self.rows, 2, 2, 1)
        self.assertEqual(result["ratio"], 1.5)
        self.assertEqual(result["coast"]["chemistry_rank0_cpu_seconds"], [.25, .25])
        self.assertEqual(result["window"]["first_timed_step"], 3)
        self.assertEqual(len(result["hundun"]["records"]), 2)

    def test_wrong_plan_step_or_duration(self):
        for field, value in [("step", 4), ("plan", 18), ("dt", 0.000001),
                             ("seconds", 0), ("dt", float("nan")),
                             ("seconds", float("inf")), ("timing_scope", "cpu")]:
            with self.subTest(field=field), self.assertRaises(ValueError):
                last = record(3)
                (last if field in last else last["payload"])[field] = value
                REPORT.compare(self.log, [record(2), last])

    def test_unpaired_partial_duplicate(self):
        for text in [block(2), block(2)+block(2), block(2)+block(4),
                     self.log + "istep time[s] dt[us] cpu[s]\n",
                     self.log.replace("lstep_abs= 3", "lstep_abs= 4"),
                     self.log.replace("istep= 1", "istep= 0"),
                     self.log.replace("wall_step[s] 2", "wall_step[s] -1"),
                     self.log.replace("Chemistry reactor end", "other"),
                     self.log + "wall_step[s] 1.0\n"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                REPORT.compare(text, self.rows)

    def test_expected_window(self):
        for args in [(3, 2, 0), (2, 3, 0), (2, 2, 2), (2, 2, -1)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                REPORT.compare(self.log, self.rows, *args)

    def test_terminal_failure_reported_even_when_committed(self):
        log = ("cold_terminal_audit passed=0\ncold_terminal_audit passed=1\n"
               "step=2 seconds=2.0\ncold_terminal_audit passed=0\nstep=3 seconds=3.0\n")
        self.assertEqual(REPORT.terminal_checks(log, self.rows),
                         [dict(step=2, passed=True), dict(step=3, passed=False)])
        for malformed in [log.replace("step=2", "step=1"), log.replace("seconds=2", "seconds=4"),
                          log.replace("cold_terminal_audit passed=0", ""), ""]:
            with self.assertRaises(ValueError):
                REPORT.terminal_checks(malformed, self.rows)

    def test_cli_no_stale_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b, out = [Path(tmp)/n for n in ("screen", "monitor", "report")]
            a.write_text(self.log)
            cmd = [sys.executable, str(SCRIPT), "--coast", str(a), "--hundun",
                   str(b), "--output", str(out), "--count", "2"]
            def execute():
                return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            b.write_text(json.dumps(self.rows[0]))
            self.assertNotEqual(execute().returncode, 0)
            self.assertFalse(out.exists())
            b.write_text("\n".join(map(json.dumps, self.rows)))
            self.assertEqual(execute().returncode, 0)
            self.assertEqual(json.loads(out.read_text())["ratio"], 1.25)
            before = out.read_bytes()
            self.assertNotEqual(execute().returncode, 0)
            self.assertEqual(out.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
