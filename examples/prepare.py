# SPDX-License-Identifier: Apache-2.0
"""Create a new, zero-time LES directory. Does not launch MPI."""
import argparse
from pathlib import Path
import shlex
import shutil

from chemistry import write as chemistry
from mesh import write as grid


CASES = {
    "jet": ("methane", "gri30", 192),
    "flameD": ("methane", "gri30", 192),
    "cabra": ("hydrogen", "h2o2", 120),
    "bluff": ("propane", "gri30", 120),
    "gtmc": ("methane", "jl4", 128),
}


def prepare(key, target):
    folder = Path(__file__).resolve().parent / key
    fuel, mechanism, n = CASES[key]
    ibm = key == "gtmc"
    target.mkdir(parents=True)
    case = target / "input"
    case.mkdir()
    for path in sorted((folder / "deck").glob("*.d")):
        shutil.copyfile(path, case / path.name)
    chemistry(folder, case, fuel, mechanism)
    grid(folder, case, n, ibm)
    print("Created", case)
    cmd = ["mpiexec", "-n", str(n), "hundun", "run", str(case / "input.d"),
           "--solver-mode", "coast", "--output", str(target / "out"),
           "--steps", "1", "--restart-interval", "0"]
    if ibm:
        cmd.append("--acoustic")
    print(shlex.join(cmd))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case", choices=CASES)
    cli.add_argument("target", type=Path, help="new output directory, preferably on local scratch")
    args = cli.parse_args()
    prepare(args.case, args.target.resolve())
