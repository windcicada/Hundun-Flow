# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

"""Focused ignition, cache, permutation, and restart checks for a DVODE build."""
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import cantera as ct

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "gas"


def reference(deck, result):
    spec, settings = deck["chemistry"], deck["reactor"]
    gas = ct.Solution(spec["mechanism"], spec["phase"], transport_model=None)
    gas.TP = settings["temperature"], settings["pressure"]
    gas.set_equivalence_ratio(settings["phi"], deck["fuel"]["composition"],
                              deck["oxidizer"]["composition"], basis="mole")
    reactor = ct.IdealGasConstPressureReactor(gas, energy="on")
    network = ct.ReactorNet([reactor])
    network.rtol, network.atol = 1e-12, 1e-20
    network.max_steps = 100000
    network.advance(settings["dt"] * settings["steps"])
    delta = abs(result["t"] - reactor.T)
    error = max(abs(result["y"][s] - y) for s, y in zip(gas.species_names, reactor.Y))
    assert delta < 1e-4 and error < 1e-8 and result["t"] > settings["temperature"] + 100
    assert result["mass_error"] < 2e-12 and result["element_error"] < 1e-10
    print(gas.name, "K", result["t"], "temperature error", delta, "max Y error", error)


def verify(exe, root):
    def run(deck, *args):
        (root / "case.json").write_text(json.dumps(deck))
        command = [str(exe), "gas", "case.json", "--cache", "cache", *args]
        env = dict(os.environ, HUNDUN_GAS_PYTHON=sys.executable)
        return json.loads(subprocess.check_output(command, cwd=root, env=env))

    history = {}
    for name, dt in (("methane", 4e-4), ("blend", 3e-4), ("hydrogen", 1e-5)):
        deck = json.loads((EXAMPLES / f"{name}.json").read_bytes())
        deck["reactor"]["dt"] = dt
        result = run(deck)
        reference(deck, result)
        history[name] = result
        if name == "blend":
            deck["reactor"]["steps"] = 2
            saved = run(deck, "--read-only")
            (root / "state.json").write_text(json.dumps(saved))
            deck["reactor"]["steps"] = 1
            restored = run(deck, "--read-only", "--restart", "state.json")
            assert all(result[k] == restored[k] for k in ("y", "t", "step", "state_sha256"))
            deck["reactor"].update(steps=3, dt=1e-6)
            deck["chemistry"]["species"] = result["names"][::-1]
            permuted = run(deck, "--read-only")
            deck["chemistry"].pop("species")
            original = run(deck, "--read-only")
            assert original["key"] == permuted["key"]
            assert max(abs(y-permuted["y"][s]) for s,y in original["y"].items()) < 1e-10
    assert history["methane"]["cache"] == history["hydrogen"]["cache"] == "built"
    assert history["blend"]["cache"] == "hit"
    assert history["methane"]["key"] == history["blend"]["key"] != history["hydrogen"]["key"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    with TemporaryDirectory() as directory:
        verify(Path(sys.argv[1]).resolve(), Path(directory))
