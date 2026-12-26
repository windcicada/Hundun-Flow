#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Build the external DVODE dependency with reference linear algebra."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import tempfile
import urllib.request


# Each routine is fetched separately, only on an explicit request. The user
# can instead provide exactly these files in a flat, offline source directory.
SOURCES = {
    "blas/daxpy.f": "1e29c2ea939058958773c23a1c8e034d47621c316806d4b8bb052b5a0b69069a",
    "blas/dcopy.f": "d44f9fdde08ff803bd0f543b9e7205b16345cec200bd21e73021ff49caf29668",
    "blas/ddot.f": "92f3260e061ae7e5ecc59bdb16ca3eaea29e777c8c7d2635530cde561d4daeb1",
    "linpack/dgbfa.f": "5aa49203557431ba5dd15719985c9d31915f936f2e34d5e30afd467326071873",
    "linpack/dgbsl.f": "f46ceaa18dd52ded3257b9e1a94a85786835ec9af21c7ca3f83687f2d4b13ddf",
    "linpack/dgefa.f": "764bd0a87dba77464eeac5c232a264b9de0aee192c8db152799b939579d95317",
    "linpack/dgesl.f": "2ef2289c6cb929825fff0fc9a9fd57c556c3cde97b21351cfdff140be645fbda",
    "blas/dscal.f": "3983f576bcd20eec2a70c07b3411a5d91afafae012c23768b8edd77be10ea67a",
    "blas/idamax.f": "533abe15ac6ee2b463b241dc55b03b81324bd112844d1cf3d852840aa7d72c4c",
    "ode/vode.f": "76b3858bb1e32f416a29363dcf56e0889ac25aceb5911289f3f25fe275634e95",
}


def checked_sources(cache, fetch):
    for path, expected in SOURCES.items():
        dest = cache / Path(path).name
        if dest.is_file():
            raw = dest.read_bytes()
        elif fetch:
            url = "https://netlib.org/" + path
            with urllib.request.urlopen(url, timeout=45) as reply:
                if not reply.geturl().startswith("https://"):
                    raise ValueError("HTTPS required for " + path)
                raw = reply.read(2 ** 20)
        else:
            raise FileNotFoundError(f"Missing {dest}. Supply it locally or use --fetch.")
        if sha256(raw).hexdigest() != expected:
            raise ValueError(f"Unexpected Netlib content for {path}. Check the source before proceeding.")
        if not dest.exists():
            with dest.open("xb") as stream:
                stream.write(raw)
        yield dest, raw


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path, help="dependency source cache and output directory")
    cli.add_argument("--fetch", action="store_true", help="retrieve missing routines from Netlib")
    cli.add_argument("--fc", default="gfortran", help="GNU Fortran executable")
    cli.add_argument("--ar", default="ar", help="static library archiver")
    args = cli.parse_args()
    cache = args.directory.resolve()
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / "libdvode.a"
    # Compile the verified bytes, even when the supplied cache is shared.
    with tempfile.TemporaryDirectory(dir=cache) as temp:
        objects = []
        for source, data in checked_sources(cache, args.fetch):
            local = Path(temp) / source.name
            local.write_bytes(data)
            obj = local.with_suffix(".o")
            subprocess.run([args.fc, "-O3", "-std=legacy", "-ffp-contract=off",
                            "-fno-fast-math", "-fPIC", "-c", local.name, "-o", obj.name],
                           cwd=temp, check=True)
            objects.append(obj)
        archive = Path(temp) / target.name
        subprocess.run([args.ar, "rcs", archive, *objects], check=True)
        archive.replace(target)
    print(target)


if __name__ == "__main__":
    main()
