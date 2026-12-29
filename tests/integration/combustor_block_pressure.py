# SPDX-License-Identifier: Apache-2.0
"""Oblique mass supply and initially quiescent exterior on the tilted channel."""
import csv
import json
import math
from pathlib import Path
import sys

import combustor_blocks as channel


def generate(work, gas_file, phase, single=False):
    channel.generate(work, gas_file, phase, single)
    source = work / "input.json"
    spec = json.loads(source.read_bytes())
    spec["solver"] = "pressure"
    spec["initial"]["velocity_m_s"] = [.03, .04, 0.]
    spec["streams"]["exterior"] = dict(basis="mass", composition=dict(N2=.79, O2=.21))
    inlet, outlet = spec["boundaries"]["zones"]
    inlet["state"]["direction"] = [.48, .64, .6]
    outlet["backflow"].update(temperature_k=650., pressure_pa=101725., stream="exterior")
    spec["run"].update(restart_interval=1, output_interval=1)
    source.write_text(json.dumps(spec, indent=2), encoding="utf-8")


def check(reference, tilted):
    def table(run, name):
        with (run / (name + ".csv")).open() as f:
            return list(csv.DictReader(f))

    def fluxes(run):
        return {(int(q["step"]), q["face"]): q for q in table(run, "port_exchange")}

    ref, adv = fluxes(reference), fluxes(tilted)
    # The normal supply speed changes with its compatible static pressure.
    # Deduce its actual full speed from the z impulse (normal has no z).
    # Subtract the neutral inlet to eliminate the mechanism enthalpy datum.
    rate = channel.RATE
    for step in (1, 2):
        base, jet, back = ref[step, "inlet"], adv[step, "inlet"], adv[step, "outlet"]
        assert jet["sample"] == "pressure_step"
        assert abs(float(jet["mass_kg_s"])-rate) < 2.e-14
        speed = float(jet["z_N"])/(.6*rate)
        p = (.6*float(jet["x_N"])+.8*float(jet["y_N"])-.8*rate*speed)/channel.AREA
        assert speed > 0. and p > 0.
        assert math.isclose(.8*speed*p*channel.RHO/channel.P, rate/channel.AREA, rel_tol=1.e-9)
        kinetic = .5*rate*(speed**2-channel.U**2)
        assert abs(float(jet["energy_W"])-float(base["energy_W"])-kinetic) < 2.e-11
        assert float(back["mass_kg_s"]) > 0.
        assert math.isclose(float(back["Y_O2_kg_s"])/float(back["mass_kg_s"]), .21, rel_tol=1.e-12)
        assert float(adv[step, "walls"]["mass_kg_s"]) == 0.
    for row in table(tilted, "balance"):
        limit = {"mass": 1.e-18, "energy": 1.e-13}.get(row["quantity"], 1.e-17)
        assert abs(float(row["error"])) < limit
    print("PASS supply velocity", speed, "p_Pa", p, "energy_delta_W", kinetic,
          "reverse_kg_s", back["mass_kg_s"])


if __name__ == "__main__":
    if sys.argv[1] in ("generate", "joined"):
        generate(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], sys.argv[1] == "joined")
    else:
        check(Path(sys.argv[2]), Path(sys.argv[3]))
