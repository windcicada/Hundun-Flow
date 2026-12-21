#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
"""Audit the existing model examples, independent of the solver's dispatch."""

import argparse
import json
import re
from pathlib import Path
from typing import NamedTuple

from check_architecture import PRODUCT, git, read, source_at


class Example(NamedTuple):
    kind: str
    choice: str
    source: str
    kernel: str
    caller: str
    test: str
    suite: str = "unit"


# These are coverage witnesses. Only the product headers define existing enum values.
EXAMPLES = (
    Example("ReactionMode", "esf_tpdf", "models_esf", "iem_source",
            "core_product_freeze", "models_esf"),
    Example("SprayBreakupModel", "tab", "models_spray_breakup",
            "generate_tab_representative_children", "models_spray_events", "models_spray_breakup"),
    Example("EvaporationModel", "thick_exchange", "models_spray_transfer",
            "evaluate_thick_exchange", "models_spray_events", "models_spray_thick"),
    Example("TurbulenceKind", "vreman", "physics_vreman", "vreman_kinematic_viscosity",
            "physics_vreman", "physics_vreman"),
    Example("ConvectionScheme", "tvd2", "solver_diffusion", "cartesian_provisional_convection",
            "solver_enthalpy", "solver_conservation", "numerical"),
    Example("LinearAlgorithm", "bicgstab", "solver_krylov", "solve_bicgstab",
            "solver_piso", "solver_krylov_mpi", "mpi"),
)


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def enum_values(text, kind):
    group = re.search(r"\benum\s+class\s+" + kind + r"\s*[^;{]*\{([^}]+)}", text)
    require(group, f"missing declaration of {kind}")
    values = {}
    number = 0
    for row in re.sub(r"//[^\n]*", "", group[1]).split(","):
        row = row.strip()
        if not row:
            continue
        item = re.fullmatch(r"(\w+)(?:\s*=\s*(\d+)[uU]?)?", row)
        require(item, f"review {kind} declaration {row}")
        if item[2]:
            number = int(item[2])
        require(item[1] not in values and number not in values.values(), f"duplicate {kind} {row}")
        values[item[1]] = number
        number += 1
    return values


def check(base, log):
    case = read(PRODUCT / "src/app_case.cpp")
    case_base = source_at(base, PRODUCT / "src/app_case.cpp")
    cmake = read(PRODUCT / "CMakeLists.txt")
    guide = read("docs/development/extension-guide.md")
    inventory = {}
    for kind, choice, source, kernel, caller, test, suite in EXAMPLES:
        header = "v04_spray.hpp" if kind == "EvaporationModel" else "v04_case.hpp"
        path = PRODUCT / "include/hundun" / header
        values = enum_values(read(path), kind)
        previous = enum_values(source_at(base, path), kind)
        require(previous.items() <= values.items(), f"review {kind} removal or renumbering")
        # Read the explicit string-to-enum assignments in the legacy case reader.
        pattern = (r'==\s*"(\w+)"\s*\)\s*\{?\s*[\w.]+\s*=\s*(?:spray::)?'
                   + kind + r"::(\w+)\s*;")
        selections = re.findall(pattern, re.sub(r"//[^\n]*", "", case))
        lookup = dict(selections)
        prior = dict(re.findall(pattern, re.sub(r"//[^\n]*", "", case_base)))
        require(len(lookup) == len(selections), f"duplicate parser key for {kind}")
        require(prior.items() <= lookup.items(), f"review alias removal or remapping for {kind}")
        explicit = set(values)
        if kind == "ReactionMode":
            explicit.remove("none")
            require("mode{ReactionMode::none}" in read(path) and
                    "mode{TcrMode::off}" in read(path) and '*mode == "off"' in case,
                    "check reaction omission and IEM selection")
        require(set(lookup.values()) == explicit, f"{kind} parser coverage {lookup}")
        require(all(lookup.get(key) == key for key in explicit), f"{kind} canonical names")
        require(choice in explicit and kind not in inventory, f"review {kind} example")
        for entry in values.keys() - previous.keys():
            require(f"{kind}::{entry}" in guide, f"document {kind}::{entry} before migration")
        file = PRODUCT / "src" / (source + ".cpp")
        call = PRODUCT / "src" / (caller + ".cpp")
        unit = PRODUCT / "tests" / suite / (test + "_test.cpp")
        for target in {file, call}:
            require(target.relative_to(PRODUCT).as_posix() in cmake, f"build {target}")
        for target in (file, call, unit):
            count = len(re.findall(r"\b" + kernel + r"\s*\(", read(target)))
            require(count >= (2 if target == file == call else 1), f"{target}: missing {kernel}")
        selector = "v04_" + test + ("_1" if suite == "mpi" else "")
        require(kernel in guide and f"[{selector}]" in guide, f"example missing {selector}")
        if log is not None:
            results = re.findall(r"\b" + selector + r"\s+\.+\s+(\S+)", log)
            require(results == ["Passed"], f"require one passing CTest result for {selector}")
        inventory[kind] = dict(ordinal=values, inputs=lookup, kernel=kernel, test=selector)
    return inventory


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", required=True)
    parser.add_argument("--ctest-log", type=Path, help="output from the six focused CTest cases")
    parser.add_argument("--list", action="store_true", help="export enum ordinals and input choices")
    args = parser.parse_args()
    baseline = git("rev-parse", "--verify", "--end-of-options", args.base + "^{commit}").strip()
    results = check(baseline, args.ctest_log.read_text(encoding="utf-8") if args.ctest_log else None)
    if args.list:
        print(json.dumps(results, indent=2))
    else:
        print(len(results), "paths checked", "with CTest log" if args.ctest_log else "(static only)")
