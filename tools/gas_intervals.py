# SPDX-License-Identifier: Apache-2.0
"""Match AMR plot times to accepted chemistry increments. All quantities use SI."""
import argparse
import csv
from itertools import groupby
import math
from pathlib import Path
import sys


def ledger(rows, species, closure):
    """Recover the dependent species from mass less independent species."""
    if len(rows) < 6 or rows[0]["quantity"] != "mass" or "chemistry" not in rows[0]:
        raise ValueError("Expected the reacting gas balance")
    amounts = ("initial", "current", "inward", "interphase", "chemistry")
    values = {r["quantity"]: [float(r.get(k, 0.)) for k in amounts] for r in rows[5:]}
    if len(values) != len(rows)-5 or any(None in r for r in rows):
        raise ValueError("Ambiguous balance quantities")
    if not closure:
        return values[species]
    if species in values:
        raise ValueError("Closure species was stored as independent")
    return [float(rows[0].get(k, 0.))-math.fsum(v[j] for v in values.values())
            for j, k in enumerate(amounts)]


def intervals(balance, sources):
    groups = groupby(csv.DictReader(balance), key=lambda r: int(r["step"]))
    prev = None
    for frame in csv.DictReader(sources):
        step, time = int(frame["step"]), float(frame["time_s"])
        species = frame["species"]
        closure = bool(int(frame["is_closure"]))
        for index, group in groups:
            if index < step:
                continue
            if index == step:
                break
            raise ValueError(f"No balance for plot step {step}")
        else:
            raise ValueError(f"No balance for plot step {step}")
        rows = list(group)
        initial, current, inward, phase, reaction = ledger(rows, species, closure)
        mass = float(frame["mass_kg"])
        if not (mass > 0. and all(float(r["time_s"]) == time for r in rows)
                and abs(float(rows[0]["current"])-mass) <= 2.e-10*mass
                and abs(current-float(frame["species_mass_kg"])) <= 2.e-10*mass):
            raise ValueError(f"Plot and balance do not match at step {step}")
        if prev is not None:
            old, t, name, dep, start, inventory, flow, drops, chem = prev
            if (time <= t or step <= old or name != species or dep != closure
                    or abs(initial-start) > 2.e-10*mass):
                raise ValueError("Inconsistent time series")
            used = chem-reaction
            change, net, transfer = current-inventory, inward-flow, phase-drops
            yield (old, step, t, time, species, used, used/(time-t),
                   -float(frame["net_production_kg_s"]), change, net, transfer,
                   math.fsum([change, -net, -transfer, used]))
        prev = step, time, species, closure, initial, current, inward, phase, reaction


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("balance", type=Path, help="solver balance.csv")
    parser.add_argument("sources", type=Path, help="sources.csv from amr_view --rates SPECIES")
    args = parser.parse_args()
    with args.balance.open(newline="") as ledger_file, args.sources.open(newline="") as frames:
        rows = list(intervals(ledger_file, frames))
    if not rows:
        parser.error("At least two plot times with matching balances are required")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["start_step", "end_step", "start_s", "end_s", "species", "consumed_kg",
                  "mean_consumption_kg_s", "endpoint_consumption_kg_s", "inventory_change_kg",
                  "net_inward_kg", "interphase_kg", "residual_kg"])
    out.writerows(rows)


if __name__ == "__main__":
    main()
