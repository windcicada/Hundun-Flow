# SPDX-License-Identifier: Apache-2.0
"""Prepare or run an SI combustor. Invoke this script once, outside MPI."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def positive(value):
    n = int(value)
    if n <= 0:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return n


def run_controls(args):
    for key in ("steps", "output", "max_dt", "monitor_interval", "diagnostics_interval",
                "output_interval", "restart_interval", "visit_format", "chemistry_distribution"):
        value = getattr(args, key)
        if value is not None:
            yield "--" + key.replace("_", "-")
            yield str(value)
    if args.trace_stages:
        yield "--trace-stages"


def commands(args):
    """Dispatch only on the mesh source. Physical validation stays with prepare."""
    source = args.input.resolve(strict=True)
    target = args.case.absolute()
    if target.exists() or target.is_symlink():
        raise ValueError("choose a new case directory")
    if not target.parent.is_dir():
        raise ValueError("the parent of the case directory must already exist")
    with source.open(encoding="utf-8-sig") as stream:
        doc = json.load(stream)
    if not isinstance(doc, dict) or not isinstance(doc.get("mesh"), dict):
        raise ValueError("expected a combustor setup with a mesh object")
    selection = ["--solver", args.solver] if args.solver else []
    blocks = "blocks_file" in doc["mesh"] or "partitions" in doc["mesh"]
    external = blocks or "file" in doc["mesh"]
    if blocks:
        yield [sys.executable, "-B", Path(__file__).with_name("combustor_grid.py"),
               source, "--output", target, "--prepare", "--hundun", args.hundun, *selection]
    elif external:
        # The adapter stages geometry and runs the same executable's
        # prepare command. No solver rank reads the original VTK file.
        yield [sys.executable, "-B", Path(__file__).with_name("combustor_mesh.py"),
               source, "--output", target, "--hundun", args.hundun, *selection]
    if args.prepare_only:
        if not external:
            yield [args.hundun, "prepare", source, "--output", target, *selection]
        return

    prefix = args.launcher or []
    if args.ranks:
        prefix = ["mpiexec", "-n", str(args.ranks)]
    launch = [*prefix, args.hundun, "start"]
    if external:
        launch.append(target)
    else:
        launch.extend([source, "--case", target, *selection])
    launch.extend(run_controls(args))
    yield launch


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path, help="SI setup JSON, with native coordinates, mesh.file (optional partitions) or mesh.blocks_file")
    cli.add_argument("--case", required=True, type=Path, help="new directory for the prepared case")
    cli.add_argument("--solver", choices=("pressure", "density"), help="select the method at preparation")
    cli.add_argument("--hundun", default="hundun", help="same executable for preparation and launch")
    cli.add_argument("--steps", type=positive, help="native start step limit")
    cli.add_argument("--output", type=Path, help="fresh result directory, relative to the launch directory")
    cli.add_argument("--max-dt", help="override the time-step cap in seconds")
    cli.add_argument("--trace-stages", action="store_true", help="request native stage diagnostics")
    for kind in ("monitor", "diagnostics", "output", "restart"):
        cli.add_argument(f"--{kind}-interval", type=int, metavar="N", help=f"override {kind} interval in steps")
    cli.add_argument("--visit-format", choices=("legacy", "xml"))
    cli.add_argument("--chemistry-distribution", choices=("native", "striped"),
                     help="schedule reacting fixed blocks for this launch only")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--prepare-only", action="store_true", help="prepare without advancing")
    mode.add_argument("--ranks", type=positive, help="use mpiexec -n N, default is a direct launch")
    mode.add_argument("--launcher", nargs=argparse.REMAINDER,
                      help="custom MPI command and arguments, last option, e.g. --launcher srun -n 4")
    args = cli.parse_args()
    if args.prepare_only and any(run_controls(args)):
        cli.error("run controls require a launch")
    if args.launcher == []:
        cli.error("supply the MPI command after --launcher")
    try:
        for command in commands(args):
            # Only CLI arguments may select executable paths or MPI options.
            code = subprocess.run(command).returncode
            if code:
                return code if code > 0 else 128-code
    except (ValueError, OSError) as exc:
        cli.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
