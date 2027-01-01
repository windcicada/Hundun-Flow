#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
"""Check the entire active source tree. --base adds revision-aware checks."""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import io
import os
from pathlib import Path, PurePosixPath
import posixpath
import re
import subprocess
import sys
import tokenize

ROOT = Path(__file__).resolve().parents[1]
PRODUCT = Path(".")
DOMAINS = ("app data device mesh bc discrete flow linsys thermo chem turb pdf spray "
           "evap breakup mpi io supersonic").split()
STEM = re.compile(r"[a-z][a-z0-9]*(?:_[a-z0-9]+)*")
SYSTEM = set(("mpi.h spawn.h assert.h ctype.h dirent.h dlfcn.h errno.h execinfo.h fcntl.h "
              "float.h inttypes.h limits.h math.h pthread.h sched.h signal.h "
              "stdarg.h stdbool.h stddef.h stdint.h stdio.h stdlib.h string.h "
              "time.h unistd.h").split())
IMPL = {".c", ".cc", ".cpp", ".cxx", ".cu"}
HEADERS = {".h", ".hpp", ".cuh", ".hh", ".hxx", ".inc", ".ipp", ".inl"}
SCRIPTS = {".py", ".sh", ".bash", ".ps1", ".cmake", ".mk", ".yml", ".yaml",
           ".f90", ".f", ".f95", ".bat", ".cmd"}
BUILD = {"Makefile", "CMakeLists.txt", "CMakePresets.json", "config.mk.example"}
# Source archives do not have Git's exclude rules. Prune only infrastructure,
# vendored packages, historical notes and generated output.
EXTERNAL = {".git", ".codegraphf", ".cache", ".idea", ".vscode", "third_party",
            "build", "bin", "output", "Testing", "b3", "check", "docs"}
IDENT = re.compile(r"\b[A-Za-z_][A-Za-z_0-9]*\b")
NON_CODE = re.compile(
    r'//[^\n]*|/\*.*?\*/|R"(?P<tag>[^()\\\s"]{0,16})\(.*?\)(?P=tag)"'
    r'''|"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\\n])*' ''', re.S | re.X)
INCLUDE = re.compile(r'^[ \t]*#[ \t]*include[ \t]*([<"])([^">]+)[">]', re.M)
RETIRED = re.compile(
    r"(?:\bversions[/\\]+v\d|\bhundun\s*::\s*v\d+\b|\bnamespace\s+v\d+\b"
    r"|\bhundun[/\\]v\d+[_/\\.]|(?:^|[^a-z0-9])v0\d+(?:\b|_)"
    r"|\b(?:lib)?hundun[_-]?v\d+(?:\b|_))", re.I)
SCHEMA = re.compile(r"\bHUNDUN_V\d+_[A-Z][A-Z0-9_]+_V\d+\b")
DEV_SWITCH = re.compile(r"""["'](HF_P\d+\w*)["']""")
# These IDs are tied to the published case, model, restart or C audit schema.
# A new solver, a namespace or a macro may not use a release number.
DATA_IDS = {
    "runtime_axes_v1", "mg_bundle_ghost_v1", "pasr_algebraic_v1",
    "reactant_root_v1", "cdphyso_dynamic_v1", "dyn711_v1",
    "reactant_depletion_l1_v1", "les_scalar_dissipation_v1", "kerosene_v1",
    "kerosene_cp_v1", "kerosene_density_v1", "kerosene_latent_v1",
}
DATA_ID = re.compile(r"(?:legacy_afc_v3_(?:semantic|predictor|pressure_reference|fingerprint)_?"
                     r"|hf_reference_common_terminal_(?:cell|outlet|accept|finalize)_v[12])")
TEST_FORMAT = re.compile(r"tests/(?:validation/(?:compare_)?portable_v[12](?:_tab)?"
                         r"(?:\.cpp|\.py|_manifest\.json)"
                         r"|integration/evidence_v3_product_validator_test\.cmake)")
# Abbreviations and units such as p1, m3, rho_old and BDF2 are not batches.
BATCH = re.compile(r"(?:^|_)(?:p\d+[a-z]|(?:cpu|phase|batch|stage|milestone)_?\d+"
                   r"|20\d{6}|temp_fix)(?:_|$)")
VERSION = re.compile(r"(?:^|_)v\d+(?:_|$)")
CHURN = re.compile(r"(?:^|_)(?:freeze|frozen|fast)(?:_|$)")
LABEL = re.compile(r"(?:^|_)(?:old|new|final)(?:_|$)")
CHANGE = re.compile(r"(?:^|_)(?:impl|implementation|method|variant|algorithm|solver"
                    r"|version|kernel|patch|fix|driver|api|routine|code)(?:_|$)")


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT).decode("utf-8")


def read(path):
    return (ROOT / path).read_text(encoding="utf-8-sig")


def source_at(base, path):
    name = path.as_posix()
    if git("ls-tree", base, "--", name):
        return git("show", base + ":" + name)
    return ""


def file_type(path):
    if path.name.endswith((".hpp.in", ".h.in", ".cpp.in", ".cmake.in")):
        return Path(path.stem).suffix
    return path.suffix.lower()


def active(path):
    return (path.parts[0] not in EXTERNAL and not path.parts[0].startswith("build-")
            and "__pycache__" not in path.parts and
            (path.parts[0] in {"src", "include", "versions"}
             or path.name in BUILD or file_type(path) in IMPL | HEADERS | SCRIPTS))


def inventory():
    # Include new files too. Run the same path checks on an unpacked tree.
    for directory, dirs, files in os.walk(ROOT):
        parent = Path(directory).relative_to(ROOT)
        if parent == PRODUCT:
            dirs[:] = [d for d in dirs if d not in EXTERNAL and not d.startswith("build-")]
        dirs[:] = [d for d in dirs if d not in {".git", "__pycache__"}]
        for filename in files:
            path = parent / filename
            if active(path):
                yield path.as_posix()


@lru_cache(maxsize=65536)
def historical(word, structural=False):
    if word in {"new", "final"} and not structural:
        return False  # C++ keywords
    if not structural and (word in DATA_IDS or DATA_ID.fullmatch(word)):
        return False
    name = re.sub(r"([A-Z])([A-Z][a-z])", r"\1_\2", word)
    name = re.sub(r"([a-z0-9])([A-Z])", r"\1_\2", name).lower().strip("_")
    if CHURN.search(name) or BATCH.search(name):
        return True
    if VERSION.search(name) and (structural or not re.fullmatch(r"v\d+", name)):
        return True
    if structural and re.search(r"(?:^|_)(?:m|p)\d+(?:_|$)", name):
        return True
    # Old and new time levels, final fluxes and final residuals have physical
    # meanings. Flag history attached to an implementation or build target.
    return bool(LABEL.search(name) and (structural or CHANGE.search(name)))


def clean_cpp(text):
    def mask(match):
        return re.sub(r"[^\n]", " ", match.group())
    return NON_CODE.sub(mask, text)


def script_lines(path, text):
    if path.suffix == ".py":
        # Keep Python identifiers separate from case keys, schemas and help text.
        by_line = defaultdict(list)
        for token in tokenize.generate_tokens(io.StringIO(text).readline):
            if token.type in (tokenize.NAME, tokenize.STRING):
                by_line[token.start[0]].append(token.string)
        for n, tokens in by_line.items():
            identifiers = [s for s in tokens if IDENT.fullmatch(s)]
            yield n, " ".join(identifiers), " ".join(tokens)
    else:
        for n, line in enumerate(text.splitlines(), 1):
            mark = "!" if path.suffix.lower() in {".f", ".f90", ".f95"} else "#"
            code = line.split(mark, 1)[0]
            yield n, code, code


def evidence_format(file, word):
    # The standalone evidence reader validates several on-disk schema generations.
    # Only schema selectors for the documented record range are exempt here.
    if file == "tools/evidence_validate.py":
        return (bool(re.search(r"(?:^|_)[Vv][1-9](?:_|$)", word))
                and not CHURN.search(word.lower()) and not CHANGE.search(word.lower()))
    return (word == "validate_v6_v8_runtime_record" and file in {
        "tests/integration/gas_cfl_policy_test.py", "tests/integration/gas_iccg_cli_test.py",
        "tests/integration/gas_outer_test.py", "tests/integration/gas_passive_test.py"})


def check_names(file, text, error, source=None):
    path = PurePosixPath(file)
    ft = file_type(path)
    if ft in IMPL | HEADERS:
        lines = ((n, line, line) for n, line in enumerate(source.splitlines(), 1))
    else:
        lines = script_lines(path, text)
    seen = set()
    for n, code, raw in lines:
        if ft not in IMPL | HEADERS:
            raw = SCHEMA.sub("", raw)
        if RETIRED.search(raw):
            error(file, n, "retired", "use the root tree and unversioned namespace or target")
        if ft not in IMPL | HEADERS | {".py", ".f", ".f90", ".f95"}:
            # Check explicit target declarations and identifiers, not flags or
            # messages embedded in CMake and shell programs.
            if path.name == "CMakeLists.txt" or ft == ".cmake":
                targets = re.findall(r"(?i)\b(?:add_(?:executable|library|custom_target)|"
                                     r"project|option)\s*\(\s*\"?([A-Za-z_]\w*)", code)
                for word in targets:
                    if historical(word, True):
                        error(file, n, "target", f"rename build target or option {word} by role")

            for word in IDENT.findall(clean_cpp(code)):
                if "_" in word and CHURN.search(word.lower()) and word not in seen:
                    error(file, n, "history", f"rename {word} by operation or physical role")
                    seen.add(word)
            continue
        if not re.search(r"(?i)freez|frozen|fast|old|new|final|v\d|p\d|20\d{6}|temp|batch|phase|stage|cpu|milestone", code):
            continue
        # Compiler feature probes describe floating-point semantics. Keep
        # project-defined macros and identifiers on the same line in scope.
        if ft in IMPL | HEADERS and re.match(r"\s*#\s*(?:if|elif)\b", code):
            code = re.sub(r"\bdefined\s*\(\s*(?:__FAST_MATH__|_M_FP_FAST)\s*\)", "", code)
        for word in IDENT.findall(code):
            if word in seen:
                continue
            seen.add(word)
            if historical(word) and not evidence_format(file, word):
                error(file, n, "history", f"rename {word} by operation or physical role")


def check_path(file, error):
    path = PurePosixPath(file)
    top = path.parts[0]
    if top == "versions" or RETIRED.search(file):
        error(file, 1, "retired", "move into the unversioned root tree")
    if not TEST_FORMAT.fullmatch(file):
        for part in path.parts:
            stem = part.replace(".", "_").replace("-", "_")
            if historical(stem, True):
                error(file, 1, "history", f"rename {part} by domain and responsibility")
    if top not in {"src", "include"} or file == "src/Makefile":
        return
    if len(path.parts) != 2:
        error(file, 1, "flat", f"move directly under {top}/")
    kind = file_type(path)
    stem = path.name.split(".", 1)[0]
    if kind not in HEADERS | (IMPL if top == "src" else set()):
        error(file, 1, "owner", f"move non-product files outside {top}/")
    if path.name not in {stem + kind, stem + kind + ".in"} or not STEM.fullmatch(stem) or (
            top == "src" and file != "src/main.cpp"
            and ("_" not in stem or stem.partition("_")[0] not in DOMAINS)):
        error(file, 1, "name", "use lower snake case and the file's source domain")
    if top == "src" and kind in IMPL:
        if re.fullmatch(r"pdf_mix_(?:iem|tcr|registry)_.+", stem):
            error(file, 1, "model", "keep each PDF mixing model in one pdf_mix_<model>.cpp")
        if stem.startswith(("models_tcr", "mix_", "pdf_tcr", "pdf_iem")):
            error(file, 1, "model", "move mixing into its pdf_mix_<model>.cpp")


def include_checks(file, text, files, error, code):
    path = PurePosixPath(file)
    top = path.parts[0]
    for inc in INCLUDE.finditer(text):
        if "#" not in code[inc.start():inc.end()]:
            continue  # includes inside comments and raw strings
        marker, header = inc.groups()
        line = text.count("\n", 0, inc.start()) + 1
        key = posixpath.normpath(header.replace("\\", "/"))
        if header == "io.h" and file == "src/io_output_detail.hpp":
            continue  # Windows CRT descriptors
        if key.startswith("AMReX"):
            if not re.fullmatch(r"src/(mesh|app|io|device)_amrex(?:_[a-z0-9_]+)?\.(cpp|hpp|cu)", file):
                error(file, line, "backend", "keep AMReX headers in the optional grid adapter")
            continue
        if RETIRED.search(key):
            error(file, line, "retired", f"replace stale include {header}")
        if marker == "<" and (not PurePosixPath(key).suffix or key.startswith(("sys/", "linux/"))
                              or key in SYSTEM or re.fullmatch(r"HYPRE(?:_\w+)?\.h", key)):
            continue  # system includes are resolved by the configured compiler
        if (re.fullmatch(r"src/device_[a-z0-9_]+\.cu", file)
                and header in {"cuda_runtime.h", "math_constants.h"}):
            continue  # SDK includes are restricted to the optional CUDA translation units.
        if header == "yyjson.h" and file in {"src/io_case_json_detail.hpp", "src/app_run.cpp", "src/io_coast_case.cpp"}:
            if (ROOT / "third_party/yyjson/yyjson.h").is_file():
                continue
        if header == "app_identity_build.hpp" and file in {"src/main.cpp", "src/app_identity.cpp"}:
            identity = files.get("cmake/HundunBuildIdentity.cmake", "")
            if "src/app_identity_build.hpp.in" in files and "generated/app_identity_build.hpp" in identity:
                continue
        if file == "src/chem_material.cpp" and header in {
                "cantera/base/Solution.h", "cantera/thermo/ThermoPhase.h",
                "cantera/thermo/Species.h", "cantera/thermo/SpeciesThermoInterpType.h"}:
            continue  # Phase discovery and source cp at ideal-gas polynomial joins.
        if file == "src/chem_rate_plan_detail.hpp" and header in {
                "cantera/kinetics/StoichManager.h", "cantera/thermo/NasaPoly2.h",
                "cantera/thermo/Species.h"}:
            continue  # The linked rate plan uses Cantera's accumulators and NASA7 polynomials.
        if file == "src/chem_volume.cpp" and header in {
                "cantera/numerics/FuncEval.h", "cantera/numerics/Integrator.h"}:
            continue  # Stiff integrator supplied with Cantera.
        if file == "tests/unit/supersonic_reactor_test.cpp" and header in {
                "cantera/base/Solution.h", "cantera/thermo/ThermoPhase.h",
                "cantera/thermo/NasaPoly2.h", "cantera/thermo/Species.h",
                "cantera/zeroD/IdealGasReactor.h", "cantera/zeroD/ReactorNet.h"}:
            continue  # Independent constant-volume reference.
        if file == "tests/unit/supersonic_diffusion_test.cpp" and header in {
                "cantera/base/Solution.h", "cantera/thermo/ThermoPhase.h",
                "cantera/transport/Transport.h"}:
            continue  # Independent comparison to the packaged transport API.
        if key.startswith("cantera/") and file in {
                "src/chem_cantera.cpp", "src/chem_phase.cpp", "src/chem_kerosene_cantera_detail.hpp",
                "src/chem_molar_detail.hpp", "src/chem_orders_detail.hpp"}:
            continue  # external Cantera package
        candidates = (posixpath.normpath(posixpath.join(str(path.parent), key)),
                      "include/" + key, "src/" + key)
        target = next((c for c in candidates if c in files), "")
        if not target:
            error(file, line, "include", f"resolve {header} with its exact spelling and case")
        elif PurePosixPath(target).suffix in IMPL:
            error(file, line, "include", f"compile {target} separately and include its declarations")
        elif top in {"include", "src"}:
            if "/" in header or (top == "include" and not target.startswith("include/")):
                error(file, line, "owner", f"replace {header} with a flat {top} dependency")


COMMAND = re.compile(r"(?im)^[ \t]*(set|list|add_library|add_executable|target_sources)"
                     r"\s*\(([^()]*)\)")
SOURCE_PATH = re.compile(r"(?<![\w.-])(src/[\w./+-]+\.(?:cpp|cxx|cc|cu|c))(?=[\s;\"')]|$)")
VARIABLE = re.compile(r"\$\{([A-Za-z_]\w*)\}")


def check_manifest(files, error):
    """Check literal source ownership and expansion into each actual target."""
    cmake = "CMakeLists.txt"
    if cmake not in files:
        error(cmake, 1, "build", "restore the root source manifest")
        return
    text = re.sub(r"#[^\n]*", "", files[cmake])
    implementations = {f for f in files if f.startswith("src/") and PurePosixPath(f).suffix in IMPL}
    listed, groups, targets = defaultdict(list), {}, defaultdict(list)
    target_lines = {}
    for command in COMMAND.finditer(text):
        kind, args = command.groups()
        kind = kind.lower()
        tokens = [s.strip('"') for s in re.split(r"[\s;]+", args.strip()) if s]
        if not tokens:
            continue
        number = text.count("\n", 0, command.start()) + 1
        for match in SOURCE_PATH.finditer(args):
            item = posixpath.normpath(match.group(1))
            line = text.count("\n", 0, command.start(2) + match.start()) + 1
            listed[item].append(line)
            if item not in implementations:
                error(cmake, line, "missing", f"remove or restore source {item}")
        for match in re.finditer(r"(?<![\w.-])tools/[\w/+-]+\.(?:cpp|cxx|cc|c)\b", args):
            if match.group() not in files:
                line = text.count("\n", 0, command.start(2) + match.start()) + 1
                error(cmake, line, "missing", f"restore tool source {match.group()}")
        if kind == "list":
            if tokens[0].upper() != "APPEND" or len(tokens) < 2:
                continue
            tokens = tokens[1:]
        target, words = tokens[0], tokens[1:]
        expanded = []
        for word in words:
            ref = VARIABLE.fullmatch(word)
            if ref:
                expanded.extend(groups.get(ref.group(1), []))
            else:
                expanded.extend(posixpath.normpath(p) for p in SOURCE_PATH.findall(word))
        if kind == "set":
            groups[target] = expanded
        elif kind == "list":
            groups.setdefault(target, []).extend(expanded)
        else:
            if kind != "target_sources":
                if target in target_lines:
                    error(cmake, number, "duplicate", f"target {target} already declared at line {target_lines[target]}")
                target_lines[target] = number
            targets[target].extend(expanded)
    for required in ("hundun", "hundun_solver"):
        if required not in target_lines:
            error(cmake, 1, "build", f"restore the {required} target")
    built = set()
    for target, units in targets.items():
        if units and target not in target_lines:
            error(cmake, 1, "build", f"register a target before adding sources to {target}")
        for unit, count in Counter(units).items():
            built.add(unit)
            if count > 1:
                error(cmake, target_lines.get(target, 1), "duplicate",
                      f"target {target} compiles {unit} {count} times")
    for item in sorted(implementations):
        if not listed[item]:
            error(item, 1, "unlisted", "register this implementation in the root CMake source list")
        elif len(listed[item]) > 1:
            error(cmake, listed[item][1], "duplicate",
                  f"list {item} once and share the source variable across targets")
        elif item not in built:
            error(cmake, listed[item][0], "unused", f"connect {item} to the corresponding build target")


# Only definitions at namespace scope count. Forward declarations, local
# helper classes and overloads can have the same spelling in different scopes.
PUBLIC_SCOPE = re.compile(
    r"\bnamespace\s+(?P<ns>[a-zA-Z_]\w*(?:::\w+)*)\s*\{"
    r"|\b(?:struct|class|enum(?:\s+class)?)\s+(?P<name>\w+)\s*"
    r"(?:final\s*)?(?::[^;{}]+)?\{|[{}]")


def public_types(file, source, declarations, error):
    stack = []
    for match in PUBLIC_SCOPE.finditer(source):
        if match.group() == "}":
            if stack:
                stack.pop()
            continue
        name = match.group("name")
        if name and all(stack):
            qualified = "::".join(stack + [name])
            line = source.count("\n", 0, match.start()) + 1
            if qualified in declarations:
                error(file, line, "duplicate", f"{qualified} already defined at {declarations[qualified]}")
            declarations[qualified] = f"{file}:{line}"
        stack.append(match.group("ns"))


def audit(files):
    issues = set()

    def error(file, line, rule, message):
        issues.add((file, line, rule, message))

    declarations = {}
    for file, text in files.items():
        check_path(file, error)
        path = PurePosixPath(file)
        cpp = file_type(path) in IMPL | HEADERS
        source = clean_cpp(text) if cpp else None
        try:
            check_names(file, text, error, source)
        except (tokenize.TokenError, IndentationError) as exc:
            error(file, getattr(exc, "lineno", 1), "parse", str(exc))
        if cpp:
            include_checks(file, text, files, error, source)
            if file.startswith("include/"):
                public_types(file, source, declarations, error)
        if (path.suffix == ".cmake" or path.name == "CMakeLists.txt") and file != "CMakeLists.txt":
            for cmd in COMMAND.finditer(re.sub(r"#[^\n]*", "", text)):
                if SOURCE_PATH.search(cmd.group(2)):
                    error(file, text.count("\n", 0, cmd.start()) + 1, "build",
                          "keep product source declarations in the root manifest")
        if path.name == "Makefile" and SOURCE_PATH.search(re.sub(r"#[^\n]*", "", text)):
            error(file, 1, "build", "keep the implementation list in CMake only")
        if file == "src/Makefile" and not re.search(r"(?m)^\t.*\$\(MAKE\)\s+-C\s+\.\.(?:\s|$)", text):
            error(file, 1, "build", "delegate make targets to the repository root")
    for key in files:
        if key.startswith("include/") and "src/" + key.split("/", 1)[1] in files:
            error("src/" + key.split("/", 1)[1], 1, "owner", "resolve duplicate public and private header names")
    for required in ("Makefile", "src/Makefile"):
        if required not in files:
            error(required, 1, "build", "restore the documented make entry point")
    for unit in ("pdf_mix_iem", "pdf_mix_tcr", "pdf_mix_registry"):
        if "src/" + unit + ".cpp" not in files:
            error("src/" + unit + ".cpp", 1, "model", "restore the model or registry implementation")
    block = "src/mesh_block_detail.hpp"
    if block in files:
        # The first five binary slots are part of the fixed-grid restart ABI.
        catalog = files[block].split("gas_fields[]{")[-1].split("};")[0]
        slots = re.findall(r'\{"(\w+)","([^"]+)",Transfer::conservative,true\}', catalog)
        if [s[0] for s in slots] != ["density", "momentum_x", "momentum_y", "momentum_z",
                                      "energy", "species"] or catalog.count("{") != len(slots):
            error(block, 1, "model", "register the conserved gas fields, SI units and transfer rules")
        for unit in ("supersonic_stage_detail.hpp", "supersonic_face_detail.hpp",
                     "discrete_inline_detail.hpp", "discrete_flux_detail.hpp",
                     "discrete_trace_detail.hpp", "supersonic_recover_detail.hpp",
                     "bc_characteristic_detail.hpp", "bc_wall_detail.hpp",
                     "discrete_hllc.cpp", "discrete_muscl.cpp", "supersonic_state.cpp"):
            path = "src/" + unit
            source = clean_cpp(files.get(path, ""))
            if re.search(r"\b(?:MPI_\w+|cuda\w+|amrex::)", source):
                error(path, 1, "backend", "use the block adapter for communication and execution")
    check_manifest(files, error)
    return issues


def changes(base, files):
    changed = set(git("diff", "--no-renames", "--name-only", "-z", base, "--").split("\0"))
    changed.update(git("ls-files", "--others", "--exclude-standard", "-z").split("\0"))
    changed = {f for f in changed if f and active(Path(f))}
    issues = set()
    switches = {}
    for file in sorted(changed):
        text = files.get(file, "")
        keys = DEV_SWITCH.findall(text)
        if keys:
            for key in set(keys):
                switches.setdefault(key, (file, text.count("\n", 0, text.find(key)) + 1))
    if switches:
        # A move may relocate existing case switches. Check their original
        # spelling across source paths instead of requiring the old filename.
        result = subprocess.run(["git", "grep", "-h", "-E", "HF_P[0-9]", base, "--",
                                 "*.cpp", "*.hpp", "*.c", "*.h", "*.py", "*.sh"],
                                cwd=ROOT, stdout=subprocess.PIPE, check=False)
        if result.returncode not in (0, 1):
            raise RuntimeError("cannot inspect switches in the supplied revision")
        prior = set(DEV_SWITCH.findall(result.stdout.decode("utf-8")))
        for key in set(switches) - prior:
            file, line = switches[key]
            issues.add((file, line, "config", f"replace new switch {key} with a typed case option"))
    return changed, issues


def self_test():
    """Exercise rejection and protocol-preserving paths without touching files."""
    units = ("main", "pdf_mix_registry", "pdf_mix_iem", "pdf_mix_tcr")
    tree = {"src/" + key + ".cpp": "" for key in units}
    tree["CMakeLists.txt"] = ("add_executable(hundun src/main.cpp)\n"
                              "add_library(hundun_solver " + " ".join(list(tree)[1:]) + ")\n")
    tree.update({"Makefile": "", "src/Makefile": "all:\n\t+$(MAKE) -C .. $@",
                 "include/flow.hpp": "namespace hundun {}"})
    tree["src/main.cpp"] = ('#include "flow.hpp"\n'
                            '#if defined(__FAST_MATH__) || defined(_M_FP_FAST)\n#endif\n'
                            'double p1, m3, rho_old, final_flux, energy_j_per_m3;\n'
                            'auto id = "HUNDUN_V' + '04_EVIDENCE_V9"; // protocol\n')
    tree["include/fields.hpp"] = "namespace hundun { struct Flux {}; }"
    tree["include/units.hpp"] = "namespace hundun::units { struct Flux {}; }"
    if audit(tree):
        raise RuntimeError("valid layout rejected by architecture self-test")
    retired = "v" + "04"
    cases = [
        ("tools/probe.cpp", "using namespace hundun::" + retired + ";", "retired"),
        ("tests/" + retired + "/probe.cpp", "", "retired"),
        ("scripts/probe.sh", "cd versions/" + "v0.4/src", "retired"),
        ("include/flow.hpp", '#include "../src/private.hpp"', "include"),
        ("src/main.cpp", '#include "missing.hpp"', "include"),
        ("tests/probe.cpp", "void solve_frozen_case();", "history"),
        ("tests/probe.cpp", "#if defined(__FAST_MATH__) && defined(FAST_SOLVER)\n#endif", "history"),
        ("src/flow_trial.cpp", "", "unlisted"),
        ("src/flow.hpp", "", "owner"),
        ("include/units.hpp", "namespace hundun { struct Flux {}; }", "duplicate"),
        ("src/main.cpp", "#include <absent.h>", "include"),
        ("cmake/more.cmake", "target_sources(hundun PRIVATE src/main.cpp)", "build"),
        ("src/main.cpp", "#define HUNDUN_" + retired.upper() + "_MODE 1", "retired"),
        ("src/main.cpp", "namespace hundun { namespace " + retired + " {} }", "retired"),
        ("CMakeLists.txt", tree["CMakeLists.txt"] + "add_library(" + retired + "_solver STATIC)", "retired"),
        ("tools/old_driver.py", "print('message')", "history"),
        ("src/Makefile", "all:\n\tmake src/main.cpp", "build"),
        ("src/flow_bad.name.cpp", "", "name"),
        ("src/pdf_mix_tcr_extra.cpp", "", "model"),
        ("src/mesh/parts.hpp", "", "flat"),
        ("CMakeLists.txt", tree["CMakeLists.txt"] + "set(stale src/absent.cpp)", "missing"),
        ("CMakeLists.txt", tree["CMakeLists.txt"] + "target_sources(hundun PRIVATE src/main.cpp)", "duplicate"),
        ("CMakeLists.txt", "set(unused src/main.cpp)", "unused"),
    ]
    for path, text, rule in cases:
        issues = audit(dict(tree, **{path: text}))
        if not any(i[0] == path and i[2] == rule for i in issues):
            raise RuntimeError(f"architecture self-test missed {rule} in {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default="HEAD", help="accepted revision for incremental checks")
    parser.add_argument("--layout-only", action="store_true", help="run source and build checks without model audit")
    parser.add_argument("--self-test", action="store_true", help="only run the in-memory architecture examples")
    args = parser.parse_args()
    self_test()
    if args.self_test:
        print("Architecture self-tests passed")
        return 0
    try:
        files = {path: read(path) for path in sorted(inventory())}
    except (OSError, UnicodeError) as exc:
        parser.error(f"cannot read source tree as UTF-8: {exc}")
    issues = audit(files)
    note = "source archive, no history"
    changed = set()
    if (ROOT / ".git").exists():
        base = git("rev-parse", "--verify", "--end-of-options", args.base + "^{commit}").strip()
        changed, incremental = changes(base, files)
        issues.update(incremental)
        note = f"{len(changed)} changed paths against {base[:12]}"
    for file, n, rule, message in sorted(issues):
        change = " changed" if file in changed else ""
        print(f"{file}:{n}: [{rule}{change}] {message}", file=sys.stderr)
    print(f"Architecture: {len(files)} files, {len(issues)} issues, {note}", flush=True)
    model_status = 0
    if not args.layout_only:
        model_status = subprocess.call([sys.executable, "-B", str(ROOT / "tools/check_model_consistency.py"),
                                        "--base", args.base], cwd=ROOT)
    return int(bool(issues or model_status))


if __name__ == "__main__":
    sys.exit(main())
