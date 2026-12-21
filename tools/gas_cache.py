# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

"""Content-addressed CPU kernels. Only the MPI coordinator runs this module."""
import ctypes
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import tempfile
import time

import cantera as ct
import yaml
import gas_codegen

FLAGS = ["-std=c++17", "-O3", "-fPIC", "-shared", "-fno-fast-math", "-ffp-contract=off"]
ABI = "hf_gas(T_K,p_Pa,Y,wdot_kmol_m3_s,cp_J_kg_K,h_J_kg):f64:1"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def identity(obj):
    return digest(json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())


def locate(filename, root):
    # The explicit path is relative to the deck. Only bare catalogue names
    # may be resolved against the installed Cantera data directories.
    file = Path(filename)
    if file.is_absolute() or (root / file).is_file():
        return (root / file).resolve(strict=True)
    if file.name == filename:
        for directory in ct.get_data_directories():
            if directory != "." and (Path(directory) / file).is_file():
                return (Path(directory) / file).resolve()
    raise FileNotFoundError(filename)


def dependencies(source):
    """Record Cantera section references as well as the top-level file."""
    files = {}

    def visit(path):
        if path in files:
            return
        text = path.read_bytes()
        files[path] = digest(text)
        def walk(value):
            if isinstance(value, dict):
                for key, item in value.items():
                    if isinstance(key, str) and re.fullmatch(r".+\.ya?ml/[^/]+", key):
                        visit(locate(key.rsplit("/", 1)[0], path.parent))
                    walk(item)
            elif isinstance(value, list):
                for item in value:
                    walk(item)
        walk(yaml.safe_load(text))

    visit(source)
    return files


def platform_id():
    # The flags deliberately target the compiler's baseline ISA, not native.
    return [platform.system(), platform.machine(), platform.libc_ver()[0], platform.libc_ver()[1]]


def compiler_id():
    binary = shutil.which(os.environ.get("HUNDUN_GAS_CXX", "c++"))
    if not binary:
        raise RuntimeError("set HUNDUN_GAS_CXX to a C++17 compiler or use --read-only")
    def query(option):
        return subprocess.check_output([binary, option], text=True).strip()
    return {"path": binary, "version": query("--version"), "target": query("-dumpmachine"),
            "flags": FLAGS}


def get_kernel(gas, files, cache, read_only):
    start = time.perf_counter()
    cache = cache.expanduser().resolve()
    if not read_only:
        cache.mkdir(mode=0o700, parents=True, exist_ok=True)
    st = cache.stat()
    if st.st_uid != os.geteuid() or st.st_mode & 0o022:
        raise PermissionError("use a private cache owned by the running user")
    # Include the resolved phase in addition to source bytes. This catches
    # library data (e.g. element tables) and alternate include search paths.
    description = {
        "abi": ABI, "platform": platform_id(), "cantera": ct.__version__,
        "phase": gas.name, "species": gas.species_names,
        "weights": gas.molecular_weights.tolist(), "elements": gas.element_names,
        "phase_data": digest(re.sub(r"(?m)^date:.*$", "", gas.write_yaml(header=False, precision=17), count=1).encode()),
        "files": sorted(files.values()), "generator": digest(Path(gas_codegen.__file__).read_bytes()),
        "builder": digest(Path(__file__).read_bytes()), "flags": FLAGS,
        "rates": "mass-action", "thermo": "NASA7", "transport": False,
    }
    family = identity(description)
    pointer = cache / (family + ".json")
    if read_only:
        if not pointer.is_file():
            raise ValueError("no validated cache for this phase, generator and CPU")
        compiler = json.loads(pointer.read_text())["compiler"]
    else:
        compiler = compiler_id()
    key = identity([description, compiler])
    target = cache / key
    if not read_only and not target.exists():
        with (cache / (family + ".lock")).open("a+b") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not target.exists():
                code = gas_codegen.generate(gas)
                code += '\nextern "C" const char* hf_tag() { return "' + key + '"; }\n'
                with tempfile.TemporaryDirectory(prefix=".build-", dir=cache) as parent:
                    root = Path(parent) / "kernel"
                    root.mkdir()
                    src = root / "kernel.cpp"
                    src.write_text(code)
                    out = root / "gas.so"
                    subprocess.run([compiler["path"], *FLAGS, str(src), "-o", str(out)],
                                   check=True, stdout=subprocess.DEVNULL)
                    initial = gas.state
                    metrics = gas_codegen.check(gas, ctypes.CDLL(str(out)))
                    gas.state = initial
                    report = {"key": key, "identity": description, "compiler": compiler,
                              "sources": {str(k): v for k, v in files.items()},
                              "sha256": digest(out.read_bytes()), "reference": metrics,
                              "build_s": time.perf_counter() - start}
                    (root / "manifest.json").write_text(json.dumps(report, indent=2, allow_nan=False))
                    root.rename(target)
                hit = False
            else:
                hit = True
    else:
        hit = True
    report = json.loads((target / "manifest.json").read_text())
    if (report["key"] != key or report["identity"] != description or report["compiler"] != compiler
            or report["sha256"] != digest((target / "gas.so").read_bytes())):
        raise ValueError("cache signature mismatch, isolate the invalid cache before retrying")
    if not read_only:
        with tempfile.NamedTemporaryFile("w", dir=cache, delete=False) as tmp:
            json.dump({"compiler": compiler}, tmp)
        os.replace(tmp.name, pointer)
    return {"key": key, "path": str(target / "gas.so"), "sha256": report["sha256"],
            "cache": "hit" if hit else "built", "build_s": 0.0 if hit else report["build_s"],
            "cache_s": time.perf_counter() - start, "reference": report["reference"]}
