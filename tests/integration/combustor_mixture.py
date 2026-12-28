# SPDX-License-Identifier: Apache-2.0
"""Check the same prepared stream from explicit and equivalence-ratio inputs."""
import json
import math
from pathlib import Path
import sys


def verify(prepared, direct, name):
    a, b = [json.loads((p / "material.json").read_text(encoding="utf-8"))
            for p in (prepared, direct)]
    assert a["mechanism_sha256"] == b["mechanism_sha256"] and a["species"] == b["species"]
    assert a["solver"] == b["solver"] and a["closure"] == b["closure"]
    mix = a["premixes"][name]
    fuel, ox = (mix[k] for k in ("fuel_stream", "oxidizer_stream"))
    y = a["streams"][name]
    ref = b["streams"][name]
    dy = max(abs(y[k] - ref[k]) for k in a["species"])
    assert dy < 2.e-15 and math.isclose(math.fsum(y.values()), 1., abs_tol=2.e-15, rel_tol=0.)
    assert a["combustibles"][name] == b["combustibles"][name] == a["combustibles"][fuel]
    weights = dict(zip(a["species"], a["oxygen_demand_kmol_atoms_kg"]))

    def beta(key):
        return math.fsum(weights[k] * value for k, value in a["streams"][key].items())

    z = mix["fuel_stream_mass_fraction"]
    ratio = mix["stoich_oxidizer_fuel_mass_ratio"]
    assert beta(ox) < 0. < beta(fuel)
    assert math.isclose(-beta(fuel) / beta(ox), ratio, rel_tol=1.e-14)
    assert math.isclose(ratio * z / (1. - z), mix["equivalence_ratio"], rel_tol=1.e-14)
    assert math.isclose((beta(name) - beta(ox)) / (beta(fuel) - beta(ox)), z, rel_tol=1.e-14)
    print(a["solver"], len(y), "species", "phi", mix["equivalence_ratio"],
          "stoich_ratio", ratio, "fuel_fraction", z, "max_dY", dy)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("usage: combustor_mixture.py PREPARED DIRECT STREAM")
    verify(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
