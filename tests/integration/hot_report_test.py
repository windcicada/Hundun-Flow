#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Small synthetic COAST and Hundun monitor windows, including failure cases."""
import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[2] / "tools" / "hot_report.py"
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
    return dict(step=i, time=.0218 + (i-2)*9.918570412992266e-7, plan=15, payload=dict(
        dt=9.918570412992266e-7, seconds=float(i), timing_scope="max_rank_advance"))


class ReportTest(unittest.TestCase):
    def setUp(self):
        self.log = "TCR RESTART HEADER istep= 1\nTCR RESTART TARGET lstep_abs= 3\n"
        self.log += block(2) + block(3)
        self.rows = [record(2), record(3)]

    def test_roundoff_and_warmup(self):
        result = REPORT.compare(self.log, self.rows, 2, 2, 1)
        self.assertIsNone(result["ratio"])
        self.assertEqual(result["comparability"]["status"], "not_comparable")
        self.assertEqual(result["hundun"]["mean_seconds"], 3.0)
        self.assertEqual(result["coast"]["mean_seconds"], 2.0)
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
                     self.log.replace("0.0218", "0.0248"),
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
                          log.replace("cold_terminal_audit passed=0", ""),
                          log.replace("step=2", "step=2 dt=0.1"),
                          log.replace("passed=0", "passed=0 passed=1"), ""]:
            with self.assertRaises(ValueError):
                REPORT.terminal_checks(malformed, self.rows)

    def pair(self):
        method = {key: hashlib.sha256(key.encode()).hexdigest() for key in REPORT.IDENTITIES}
        method.update(precision="fp64", timing_scope="max_rank_advance", ranks=2,
                      advance_clock="cfl_through_attempts_v1",
                      pressure_residual_cells=128, pressure_algorithm_used="bicgstab",
                      pressure_stop_norm="linf")
        source = dict(build_sha256="a"*64, method=method, steps=[],
                      restart=dict(step=3, field=0, flux=0, cache=0))
        log = ""
        for row in self.rows:
            data = row["payload"]
            data.update(cfl_definition="directional_max", committed_convective_cfl_directional=.2,
                        field_bits=64, advance_clock="cfl_through_attempts_v1", advance_ranks=2,
                        advance_rank0_s=1., advance_mean_s=(1. + data["seconds"]) / 2,
                        pressure_stop_norm="linf", pressure_algorithm_used="bicgstab",
                        pressure_original_l2=1e-9, pressure_original_l2_limit=1e-8,
                        pressure_iccg=False, pressure_residual_cells=128, attempts=1,
                        outer_iterations=6)
            residual = dict(pressure_residual_linf=1e-9, pressure_residual_l2=3e-9,
                            pressure_stop_value=1e-9, pressure_stop_limit=1e-8)
            data.update(residual)
            source["steps"].append(dict(step=row["step"], time=row["time"], dt=data["dt"], attempts=1,
                                        cfl=.2, terminal=True, M=1e-6, E=2e-6, Y=1e-12,
                                        budgets={k: [2., -1., -1.] for k in REPORT.BUDGETS},
                                        **residual))
            log += ("reference_terminal_norm outer=5 M=1e-6 E=2e-6 Y=1e-12\n"
                    "cold_terminal_audit outer=5 passed=1\n"
                    "step={} seconds={}\n").format(row["step"], data["seconds"])
        raw = dict(screen=self.log.encode(), monitor="\n".join(map(json.dumps, self.rows)).encode(),
                   log=log.encode())
        ev = {k+"_sha256": hashlib.sha256(v).hexdigest() for k, v in raw.items()}
        ev.update(schema="paired-hot-v1", coast=copy.deepcopy(source), hundun=source)
        ev["coast"]["build_sha256"] = "b"*64
        # The master wall clock is 2 s for both steps. Neither printed clock
        # enters the comparable ratio. Only the second step is timed.
        ev["coast"]["steps"][0]["rank_seconds"] = [5., 1.]
        ev["coast"]["steps"][1]["rank_seconds"] = [1., 4.]
        report = REPORT.compare(self.log, self.rows, warmup=1)
        report["terminal_audit"] = dict(status="passed", steps=REPORT.terminal_checks(log, self.rows))
        return report, ev, raw

    def test_stale_outer_and_impossible_rank_totals(self):
        for message in ("stale terminal sweep", "inconsistent monitor advance timings"):
            report, evidence, raw = self.pair()
            if message.startswith("stale"):
                raw["log"] = raw["log"].replace(b"outer=5", b"outer=4")
                evidence["log_sha256"] = hashlib.sha256(raw["log"]).hexdigest()
                report["terminal_audit"]["steps"] = REPORT.terminal_checks(
                    raw["log"].decode(), self.rows)
            else:
                self.rows[0]["payload"]["advance_mean_s"] = 1.
                raw["monitor"] = "\n".join(map(json.dumps, self.rows)).encode()
                evidence["monitor_sha256"] = hashlib.sha256(raw["monitor"]).hexdigest()
            REPORT.apply_evidence(report, evidence, raw)
            self.assertIsNone(report["ratio"])
            self.assertEqual(report["comparability"]["reasons"], [message])

    def test_pair_cli_uses_instrumented_rank_maxima(self):
        _, evidence, raw = self.pair()
        with tempfile.TemporaryDirectory() as tmp:
            cmd = [sys.executable, str(SCRIPT), "--warmup", "1"]
            for key, flag in [("screen", "coast"), ("monitor", "hundun"), ("log", "hundun-log")]:
                path = Path(tmp)/key
                path.write_bytes(raw[key])
                cmd.extend(["--"+flag, str(path)])
            ev = Path(tmp)/"evidence"
            ev.write_text(json.dumps(evidence))
            out = Path(tmp)/"report"
            cmd += ["--evidence", str(ev), "--output", str(out)]
            subprocess.run(cmd, check=True, stdout=subprocess.PIPE)
            result = json.loads(out.read_text())
            self.assertEqual(result["ratio"], .75)
            self.assertEqual(result["comparability"]["coast_max_seconds"], [5., 4.])
            self.assertEqual(result["coast"]["mean_seconds"], 2.)

    def test_pair_withholds_ratio_for_conflicts_and_missing_data(self):
        report, clean, raw = self.pair()
        for path, value in [
                (("screen_sha256",), "f"*64), (("log_sha256",), None),
                (("coast", "method", "state"), "c"*64),
                (("hundun", "method", "controls"), "e"*64),
                (("coast", "method", "timing_scope"), "master_wall"),
                (("coast", "method", "precision"), "fp32"),
                (("coast", "steps", 1, "rank_seconds"), [3.]),
                (("coast", "steps", 1, "rank_seconds"), [2., float("nan")]),
                (("coast", "steps", 1, "step"), 4),
                (("coast", "steps", 1, "dt"), 9.91857e-7),
                (("coast", "steps", 1, "time"), .0218),
                (("hundun", "steps", 1, "E"), 1e-7),
                (("coast", "steps", 0, "M"), 1e-4),
                (("coast", "steps", 1, "terminal"), False),
                (("hundun", "steps", 1, "pressure_stop_value"), 3e-9),
                (("coast", "steps", 1, "pressure_stop_limit"), 1e-9),
                (("hundun", "steps", 1, "attempts"), 2),
                (("coast", "steps", 0, "budgets"), {}),
                (("coast", "steps", 1, "budgets", "energy"), [1., -.99]),
                (("hundun", "steps", 1, "budgets", "CH4"), [1., 0.]),
                (("hundun", "restart", "cache"), 1e-11),
                (("hundun", "steps", 1, "pressure_residual_l2"), 2e-6),
                (("coast", "method", "ranks"), 1)]:
            with self.subTest(path=path):
                sidecar = copy.deepcopy(clean)
                obj = sidecar
                for key in path[:-1]:
                    obj = obj[key]
                obj[path[-1]] = value
                REPORT.apply_evidence(report, sidecar, raw)
                self.assertIsNone(report["ratio"])
                self.assertTrue(report["comparability"]["reasons"])
        for key in ("state", "mesh", "controls", "noise"):
            sidecar = copy.deepcopy(clean)
            for name in ("coast", "hundun"):
                del sidecar[name]["method"][key]
            REPORT.apply_evidence(report, sidecar, raw)
            self.assertIsNone(report["ratio"])
        for key, value in [("field_bits", 32), ("advance_clock", "wall"),
                           ("pressure_original_l2", 1e-3), ("pressure_iccg", True),
                           ("pressure_original_l2_limit", 1e-2),
                           ("advance_ranks", 1), ("advance_mean_s", 20)]:
            invalid = copy.deepcopy(report)
            invalid["hundun"]["records"][0]["payload"][key] = value
            REPORT.apply_evidence(invalid, clean, raw)
            self.assertIsNone(invalid["ratio"])
        for state in ("failed", "unverified"):
            report["terminal_audit"]["status"] = state
            REPORT.apply_evidence(report, clean, raw)
            self.assertIsNone(report["ratio"])
        with self.assertRaises(ValueError):
            json.loads('{"E":1,"E":0}', object_pairs_hook=REPORT.unique_object)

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
            self.assertIsNone(json.loads(out.read_text())["ratio"])
            before = out.read_bytes()
            self.assertNotEqual(execute().returncode, 0)
            self.assertEqual(out.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
