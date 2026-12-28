# SPDX-License-Identifier: Apache-2.0
"""Verify the physical identity of a run using two prepared cases on the same mesh."""
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from combustor_fields import inventory


def check(case, run, other):
    ref, alt = [json.loads((p / "material.json").read_text(encoding="utf-8"))
                for p in (case, other)]
    assert ref["solver"] == alt["solver"] and ref["grid"] == alt["grid"]
    assert ref["mechanism_sha256"] == alt["mechanism_sha256"]
    assert ref.get("fluid") == alt.get("fluid") and ref["streams"] != alt["streams"]
    stats = inventory(case, run, ports_run=run, exchange_run=run)
    assert stats["input_check"] == "matched"
    print(ref["solver"], "step", stats["step"], "matched", stats["cells"], stats["mass_kg"])
    try:
        inventory(other, run)
    except ValueError as error:
        assert "physical inputs do not match" in str(error)
        print("separate fuel stream rejected")
    else:
        raise AssertionError("used another case's fuel composition")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("usage: combustor_inputs.py CASE RUN OTHER_CASE")
    check(*map(Path, sys.argv[1:]))
