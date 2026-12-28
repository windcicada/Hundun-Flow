#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
"""Audit model registrations and six examples. Optionally verify IEM dispatch."""

import argparse
import json
import math
import re
from pathlib import Path
from typing import NamedTuple

from check_architecture import PRODUCT, git, read, source_at


def previous_source(base, path):
    if base is None:
        return read(path)
    old = source_at(base, path)
    if old:
        return old
    # Follow the pre-migration public headers for an older comparison base.
    # Search only the historical tree, never grant naming exceptions in HEAD.
    name = 'comb_mixing_detail.hpp' if path.name == 'pdf_mix_registry.cpp' else path.name
    files = git("ls-tree", "-r", "--name-only", base).splitlines()
    hits = [Path(f) for f in files if re.search(r"/" + path.parent.name +
            r"/(?:[^/]+/)*(?:v[0-9]+_)?" + re.escape(name) + r"$", f)]
    require(len(hits) == 1, f"cannot identify prior declaration {name}")
    return source_at(base, hits[0])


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
    Example("ReactionMode", "esf_tpdf", "pdf_mix_iem", "iem_source",
            "pdf_mix_iem", "models_esf"),
    Example("SprayBreakupModel", "tab", "breakup_parcel",
            "generate_tab_representative_children", "spray_events", "models_spray_breakup"),
    Example("EvaporationModel", "thick_exchange", "evap_transfer",
            "evaluate_thick_exchange", "spray_events", "models_spray_thick"),
    Example("TurbulenceKind", "vreman", "turb_vreman", "vreman_kinematic_viscosity",
            "turb_model_detail", "physics_vreman"),
    Example("ConvectionScheme", "tvd2", "discrete_diffusion", "cartesian_provisional_convection",
            "flow_enthalpy", "solver_conservation", "numerical"),
    Example("LinearAlgorithm", "bicgstab", "linsys_bicgstab", "solve_bicgstab",
            "flow_piso", "solver_krylov_mpi", "mpi"),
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


def case_ids(text):
    tables = {}
    for kind, body in re.findall(r"struct Table<([\w:]+)>\s*\{(.*?)\n};", text, re.S):
        rows = re.findall(r"\{" + kind + r"::(\w+),\s*(\d+)\}", body)
        values = {name: int(code) for name, code in rows}
        require(kind not in tables and len(rows) == len(values) > 0 and
                len(set(values.values())) == len(rows) and max(values.values()) < 255,
                f"duplicate, missing or reserved case ID in {kind}")
        tables[kind] = values
    return tables


def check_case_ids(base):
    sources = [PRODUCT / "src" / name for name in ("data_case_ids.hpp", "linsys_krylov.cpp")]
    codes = case_ids("\n".join(read(path) for path in sources))
    previous = case_ids("\n".join(source_at(base, path) for path in sources)) if base else codes
    headers = [PRODUCT / "include" / name for name in ("case.hpp", "spray.hpp", "linear.hpp")]
    now = [read(path) for path in headers]
    old = [previous_source(base, path) for path in headers]
    # Face indices are geometrical. The TCR tag has its own recovery registry.
    types = set(re.findall(r"enum class (\w+)", now[0])) - {"CartesianFace", "TcrModel"}
    types.update(("EvaporationModel", "LinearPreconditionerClass"))
    require(set(previous) <= set(codes) and
            {kind.split("::")[-1] for kind in codes} == types, "incomplete case ID registry")
    for kind, values in codes.items():
        name = kind.split("::")[-1]
        header = {"EvaporationModel": 1, "LinearPreconditionerClass": 2}.get(name, 0)
        require(set(values) == set(enum_values(now[header], name)),
                f"register every {kind} choice")
        # Before the first table the external code was the original ordinal.
        prior = previous.get(kind)
        if not previous and re.search(r"\benum class " + name + r"\b", old[header]):
            prior = enum_values(old[header], name)
        require(not prior or prior.items() <= values.items(), f"changed case ID for {kind}")

    lookup = "|".join(map(re.escape, codes))
    ordinal = re.compile(r"(?:<=|>=|>|(?<!\w)<)\s*(?:static_cast<[^>]+>\(\s*)?(?:" + lookup + r")::")
    for path in (PRODUCT / "src").glob("*.*pp"):
        match = ordinal.search(re.sub(r"//[^\n]*|/\*.*?\*/", "", read(path), flags=re.S))
        require(not match, f"{path}: replace enum limit with a registered choice")
    return codes


def mixing_entries(text):
    text = re.sub(r"//[^\n]*", "", text)
    pattern = (r'MixingEntry<(\w+)>\s+(\w+)\s*\{\s*(\d+)U?,\s*"(\w+)",\s*'
               r'ReactionMode::(\w+),\s*TcrMode::(\w+),\s*"(\w+)"\s*};')
    entries = re.findall(pattern, text)
    require(len(entries) == text.count("MixingEntry<"), "review mixing entry syntax")
    for col in (1, 2, 3, 6):
        require(len({row[col] for row in entries}) == len(entries), "duplicate mixing entry")
    require(len({row[4:6] for row in entries}) == len(entries), "duplicate mixing selector")
    return {name: dict(model=model, entry=entry, id=int(number), reaction=reaction,
                       control=control, key=key)
            for model, entry, number, name, reaction, control, key in entries}


def check_mixing(base, case, guide, inputs):
    path = PRODUCT / "src/pdf_mix_registry.cpp"
    entries = mixing_entries(read(path))
    require("iem" in entries, "missing IEM registration")
    for name, prior in mixing_entries(previous_source(base, path)).items():
        require(entries.get(name) == prior, f"review mixing identity for {name}")
    setup = read(PRODUCT / "src/pdf_step_detail.hpp")
    test = read(PRODUCT / "tests/unit/models_esf_test.cpp")
    for name, item in entries.items():
        token = "comb::" + item["entry"]
        require(item["reaction"] in inputs.values() and
                token + ".control_key" in case and token + ".control;" in case and
                token + ".bind(" in setup and token + ".bind(" in test and
                token + ".name" in setup and token + ".id" in setup and
                token in guide, f"incomplete registration for {name}")
    for file, keys in {
        "io_case_encode.cpp": ("writer.real(r.mixing_c_z)", "writer.u32(e.fields)",
                               "writer.choice(e.tcr.mode, entry->tag)"),
        "io_case_decode.cpp": ("reader.real(r.mixing_c_z)", "reader.u32(e.fields)",
                               "case_id::decode(tcr_mode & ~0x30, e.tcr.mode)"),
        "io_case_compile.cpp": ("hash.real(r.mixing_c_z)", "hash.integer(e.fields)",
                                "hash.integer(case_id::encode(e.tcr.mode))"),
    }.items():
        data = read("src/" + file)
        for key in keys:
            require(key in data, f"src/{file}: review mixing wire and restart mapping for {key}")
    driver = read(PRODUCT / "src/pdf_trial_transport.cpp")
    require("iem_->source(" in setup and "mixing_model name=" in setup and
            ".record_mixing_batch()" in driver and ".mixing_source(" in driver,
            "missing IEM source dispatch or batch record")
    return entries


def check_run(info, solver_log, case_file):
    item = info["mixing"]["iem"]
    rows = re.findall(r"mixing_model name=(\w+) id=(\d+) cd=(\S+) fields=(\d+) "
                      r"source_batches=(\d+) rank=0\b", solver_log.read_text(encoding="utf-8"))
    require(rows, "missing rank-zero mixing summary")
    if case_file:
        reaction = json.loads(case_file.read_text(encoding="utf-8-sig"))["reaction"]
        ensemble = reaction["ensemble"]
        key = ensemble.get("tcr", {}).get("mode", "off")
        require(info["inputs"].get(reaction.get("model", "auto")) == item["reaction"] and
                key == item["key"], "case does not select IEM")
        c_z = reaction.get("mixing", {}).get("c_z", 1.)
        require(math.isfinite(c_z) and c_z > 0, "invalid case mixing constant")
    for name, number, cd, fields, batches in rows:
        require(name == "iem" and int(number) == item["id"] and int(batches) > 0 and
                math.isfinite(float(cd)) and float(cd) > 0 and
                int(fields) >= 2 and int(fields) % 2 == 0, "check IEM selection and source batches")
        if case_file:
            require(int(fields) == ensemble["fields"] and float(cd) == 2 / c_z,
                    "IEM summary differs from input")
    return len(rows)


def histories(entries, values):
    rows = re.findall(r'\{TcrModel::(\w+),\s*"(\w+)",\s*(0x[0-9a-fA-F]+),\s*MixingHistory::(\w+)\}', entries)
    require(len(rows) == len(values) and {r[0] for r in rows} == set(values),
            "src/pdf_mix_registry_detail.hpp: register every TcrModel with its recovery policy")
    # Ordinals and tags are independent archive formats, fixed for existing records.
    tags = {"reactant_root_v1": (0, 0, "root"), "cdphyso_dynamic_v1": (1, 16, "rates"),
            "dyn711_v1": (2, 32, "window")}
    for key, label, tag, policy in rows:
        require(key == label and tags.get(key) == (values[key], int(tag, 16), policy),
                f"src/pdf_mix_registry_detail.hpp: review identity and history of {key}")
    return rows


def check_history(case):
    values = enum_values(read("include/case.hpp"), "TcrModel")
    entries = read("src/pdf_mix_registry_detail.hpp")
    rows = histories(entries, values)
    for example in (entries.replace("MixingHistory::root", "missing"),
                    entries.replace("0x20,", "0x10,")):
        try:
            histories(example, values)
        except SystemExit:
            continue
        raise RuntimeError("missing history or duplicate archive tag accepted")
    setup = read("src/pdf_step_detail.hpp")
    implementation = read("src/pdf_mix_tcr.cpp")
    for label in ("configure", "configure_dynamic", "configure_dyn711"):
        require(f"tcr_history.{label}(" in setup and
                f"ProductTcrHistory::{label}(" in implementation,
                f"src/pdf_step_detail.hpp: bind history for {label}")
    require("comb::tcr_by_name(" in case, "src/io_case_json.cpp: missing TCR name lookup")
    for file, keys in {
        "io_case_encode.cpp": ("comb::tcr_entry(",),
        "io_case_decode.cpp": ("comb::tcr_by_tag(",),
        "app_init_restart.cpp": ("tcr_history.stage_restore(", "tcr_history.stage_restore_records("),
        "data_plan_restart.cpp": ("tcr_history.snapshot()",),
        "pdf_mix_tcr.cpp": ("ProductTcrHistory::stage_restore_records(", "ProductTcrHistory::commit("),
        "data_plan_build.cpp": ("comb::tcr_entry(", "summary.tcr_model=entry->name"),
        "flow_step_detail.hpp": ("kBicgstab.solve(", "kTvd.selected("),
        "pdf_transport_detail.hpp": ("kBicgstab.solve(", "kTvd.face("),
    }.items():
        for key in keys:
            require(key in read("src/" + file), f"src/{file}: missing binding {key}")
    return dict(ordinal=values, history=rows)


def check(base, log):
    parser = PRODUCT / "src/io_case_json.cpp"
    case = read(parser)
    case_base = case if base is None else source_at(base, parser)
    if not case_base:
        case_base = previous_source(base, PRODUCT / "src/app_case.cpp")
    cmake = read(PRODUCT / "CMakeLists.txt")
    for unit in ("io_case_json", "io_case_encode", "io_case_decode", "io_case_compile"):
        require(f"src/{unit}.cpp" in cmake, f"build src/{unit}.cpp")
    guide = read("docs/development/extension-guide.md")
    inventory = {}
    for kind, choice, source, kernel, caller, test, suite in EXAMPLES:
        header = "spray.hpp" if kind == "EvaporationModel" else "case.hpp"
        path = PRODUCT / "include" / header
        values = enum_values(read(path), kind)
        previous = enum_values(previous_source(base, path), kind)
        require(previous.items() <= values.items(), f"review {kind} removal or renumbering")
        # Read direct assignments and the tables used by the JSON reader.
        pattern = (r'==\s*"(\w+)"\s*\)\s*\{?\s*[\w.]+\s*=\s*(?:spray::)?'
                   + kind + r"::(\w+)\s*;")
        selections = re.findall(pattern, re.sub(r"//[^\n]*", "", case))
        original = re.findall(pattern, re.sub(r"//[^\n]*", "", case_base))
        if kind == "TurbulenceKind":
            registry = PRODUCT / "src/turb_model_detail.hpp"
            row = r'\{\s*"(\w+)"\s*,\s*TurbulenceKind::(\w+)\s*,'
            require("detail::turbulence_model(value)" in case, "missing turbulence lookup")
            selections.extend(re.findall(row, re.sub(r"//[^\n]*", "", read(registry))))
            if "detail::turbulence_model(value)" in case_base:
                old = read(registry) if base is None else source_at(base, registry)
                require(old, "missing previous turbulence registry")
                original.extend(re.findall(row, re.sub(r"//[^\n]*", "", old)))
            for unit in ("turb_vreman", "supersonic_les"):
                require("eddy_viscosity(" in read("src/" + unit + ".cpp"),
                        f"{unit}: check turbulence dispatch")
        lookup = dict(selections)
        prior = dict(original)
        require(len(lookup) == len(selections), f"duplicate parser key for {kind}")
        require(prior.items() <= lookup.items(), f"review alias removal or remapping for {kind}")
        explicit = set(values)
        if kind == "ReactionMode":
            explicit.remove("none")
            require("mode{ReactionMode::none}" in read(path) and
                    "mode{TcrMode::off}" in read(path),
                    "check reaction omission and IEM selection")
        require(set(lookup.values()) == explicit, f"{kind} parser coverage {lookup}")
        require(all(lookup.get(key) == key for key in explicit), f"{kind} canonical names")
        require(choice in explicit and kind not in inventory, f"review {kind} example")
        for entry in values.keys() - previous.keys():
            require(f"{kind}::{entry}" in guide, f"document {kind}::{entry} before migration")
        file = PRODUCT / "src" / (source + ".cpp")
        call = PRODUCT / "src" / (caller + (".hpp" if caller.endswith("_detail") else ".cpp"))
        unit = PRODUCT / "tests" / suite / (test + "_test.cpp")
        for target in {file, call}:
            if target.suffix == ".cpp":
                require(target.relative_to(PRODUCT).as_posix() in cmake, f"build {target}")
        for target in (file, call, unit):
            count = len(re.findall(r"\b" + kernel + r"\s*\(", read(target)))
            require(count >= (2 if target == file == call else 1), f"{target}: missing {kernel}")
        selector = test + ("_1" if suite == "mpi" else "")
        require(kernel in guide and f"[{selector}]" in guide, f"example missing {selector}")
        if log is not None:
            results = re.findall(r"\b" + selector + r"\s+\.+\s+(\S+)", log)
            require(results == ["Passed"], f"require one passing CTest result for {selector}")
        inventory[kind] = dict(ordinal=values, inputs=lookup, kernel=kernel, test=selector)
    reaction = inventory["ReactionMode"]
    reaction["mixing"] = check_mixing(base, case, guide, reaction["inputs"])
    inventory["TcrModel"] = check_history(case)
    inventory["case_ids"] = check_case_ids(base)
    return inventory


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", required=True)
    parser.add_argument("--ctest-log", type=Path, help="output from the six focused CTest cases")
    parser.add_argument("--solver-log", type=Path, help="IEM run with rank-zero source counts")
    parser.add_argument("--case", type=Path, help="compare the IEM run with its case JSON")
    parser.add_argument("--list", action="store_true", help="export enum ordinals and input choices")
    args = parser.parse_args()
    baseline = None
    if (Path(__file__).resolve().parents[1] / ".git").exists():
        baseline = git("rev-parse", "--verify", "--end-of-options", args.base + "^{commit}").strip()
    results = check(baseline, args.ctest_log.read_text(encoding="utf-8") if args.ctest_log else None)
    require(not args.case or args.solver_log, "--case requires --solver-log")
    if args.solver_log:
        results["ReactionMode"]["iem_records"] = check_run(
            results["ReactionMode"], args.solver_log, args.case)
    if args.list:
        print(json.dumps(results, indent=2))
    else:
        print(len(results), "paths checked", "with CTest log" if args.ctest_log else "without CTest")
        if args.solver_log:
            print(results["ReactionMode"]["iem_records"], "IEM records checked",
                  "against input" if args.case else "against registry")
