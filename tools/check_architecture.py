#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12
"""Check the active checkout against a Git revision. Run from the repository root."""

import argparse
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PRODUCT = Path("versions/v0.4")
PREFIX = re.compile(r"(?:app|core|solver|physics|mesh|bc|parallel|io|chem|comb|spray|part)_[a-z][a-z0-9_]*$")
HISTORY = re.compile(r"(?:^|_)(?:v\d+|p\d+[a-z]?|m\d+|20\d{6}|freeze|frozen|new|old|fast|final|temp_fix)(?:_|$)")
COMMENTS = re.compile(r'//[^\n]*|/\*.*?\*/|"(?:[^"\\]|\\.)*"', re.S)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT).decode("utf-8")


def read(path):
    return (ROOT / path).read_text(encoding="utf-8")


def source_at(base, path):
    name = path.as_posix()
    if git("ls-tree", base, "--", name):
        return git("show", base + ":" + name)
    return ""


def names(text):
    source = COMMENTS.sub(" ", text)
    return set(re.findall(r"\b[A-Za-z_]\w*\b", source))


def historical(word):
    if word in {"new", "final", "v04"}:  # C++ tokens and the public namespace
        return False
    parts = re.sub(r"([a-z0-9])([A-Z])", r"\1_\2", word).lower()
    return bool(HISTORY.search(parts))


def check(base):
    files = git("diff", "--name-only", "-z", base, "--").split("\0")
    files += git("ls-files", "--others", "--exclude-standard", "-z").split("\0")
    changed = {Path(name) for name in files if name}
    cmake = read(PRODUCT / "CMakeLists.txt")
    # A move may introduce a use of a public member in another translation unit.
    public = names(git("grep", "-h", "-e", ".", base, "--",
                       (PRODUCT / "include").as_posix()))
    issues = []
    for path in sorted(changed):
        if PRODUCT not in path.parents or path.suffix not in {".cpp", ".c", ".h", ".hpp"}:
            continue
        relative = path.relative_to(PRODUCT)
        if relative.parts[0] not in {"src", "include"}:
            continue
        prior = source_at(base, path)
        if relative.parts[0] == "include" and Path("docs/development/migration.md") not in changed:
            issues.append(f"{path}: document public compatibility in the migration ledger")
        if not (ROOT / path).exists():
            if relative.as_posix() in cmake:
                issues.append(f"{path}: retired source still in CMake")
            continue
        text = read(path)
        if relative.parts[0] == "src":
            if not prior and (len(relative.parts) != 2 or not PREFIX.fullmatch(path.stem)
                              or historical(path.stem)):
                issues.append(f"{path}: use a flat domain and responsibility name")
            if path.suffix in {".cpp", ".c"} and relative.as_posix() not in cmake:
                issues.append(f"{path}: missing product source in CMake")
        includes = r'^\s*#\s*include\s*[<"]([^">]+)'
        for header in set(re.findall(includes, text, re.M)) - set(re.findall(includes, prior, re.M)):
            if "tests" in Path(header).parts or (relative.parts[0] == "include" and
                    ("src" in Path(header).parts or header.endswith("_detail.hpp"))):
                issues.append(f"{path}: forbidden dependency on {header}")
        for word in sorted(names(text) - names(prior) - public):
            if historical(word):
                issues.append(f"{path}: review implementation name {word}")
        switches = r'"(HF_P\d+\w*)"'
        for key in set(re.findall(switches, text)) - set(re.findall(switches, prior)):
            issues.append(f"{path}: use a typed plan option instead of {key}")
    if issues:
        raise SystemExit("\n".join(issues))
    print(f"Architecture checks passed against {base} ({len(changed)} changed paths)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", required=True, help="accepted revision before the changes")
    check(git("rev-parse", "--verify", "--end-of-options",
              parser.parse_args().base + "^{commit}").strip())
