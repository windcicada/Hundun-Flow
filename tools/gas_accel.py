# SPDX-License-Identifier: Apache-2.0
"""Build and check an optional, independently selected KinetiX material kernel."""
import ctypes
import fcntl
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time

import cantera as ct
import numpy as np

import gas_cache as cache
import gas_codegen
import gas_kinetix

REVISION = '55720d30bafd0096d86b22683fbbe88c8b9ab798'
SOURCE = '325eb9422cce35dcc751e5299df48a5fe3e97080d752338e1b88ab63918f4647'


def generator():
    root = Path(os.environ['HUNDUN_KINETIX']).resolve(strict=True)
    names = ['LICENSE'] + sorted(p.relative_to(root).as_posix() for p in
                                 (root / 'kinetix').rglob('*.py') if p.is_file())
    source = cache.digest(b''.join(n.encode()+b'\0'+(root/n).read_bytes()+b'\0' for n in names))
    if source != SOURCE:
        raise ValueError(f'KinetiX source differs from {REVISION}; use its clean source tree')
    return source


def check(gas, lib, rates, thermo):
    """Absolute and gross-scaled comparisons in the runtime ABI, including NASA joins."""
    vector = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags='C_CONTIGUOUS')
    if rates:
        lib.hf_kx_rates.argtypes = [ctypes.c_double, vector, vector, ctypes.c_double]
        lib.hf_kx_rates.restype = ctypes.c_int
    if thermo:
        lib.hf_kx_thermo.argtypes = [ctypes.c_double, vector, vector]
        lib.hf_kx_thermo.restype = ctypes.c_int
    errors = {}
    scale = ct.gas_constant/gas.molecular_weights
    w, cp, h = [np.empty(gas.n_species) for _ in range(3)]
    trials = list(gas_codegen._states(gas))
    # Use a dense mixture at each transition and an extrapolated inlet state.
    for t in sorted({295., *[s.thermo.coeffs[0] for s in gas.species()]}):
        trials.extend((v, ct.one_atm, trials[0][2]) for v in
                      (np.nextafter(t, 0.), t, np.nextafter(t, np.inf)))
    for t,p,y in trials:
        gas.TPY = t,p,y
        samples = []
        if rates:
            if lib.hf_kx_rates(t, gas.concentrations, w, gas.density_mole):
                raise ValueError(f'KinetiX source failed at {t} K')
            gross = np.abs(gas.creation_rates)+np.abs(gas.destruction_rates)
            samples.append(('wdot',w,gas.net_production_rates,gross))
        if thermo:
            if lib.hf_kx_thermo(t,cp,h):
                raise ValueError(f'KinetiX thermal query failed at {t} K')
            samples.extend((('cp',cp,gas.standard_cp_R*scale,scale),
                            ('h',h,gas.standard_enthalpies_RT*t*scale,t*scale)))
        for name,actual,expected,floor in samples:
            diff = np.abs(actual-expected)/np.maximum(np.maximum(np.abs(expected),floor),1.e-260)
            i = int(np.argmax(diff))
            err = float(diff[i])
            if not np.isfinite(err) or err>1.e-9:
                raise ValueError(f'KinetiX {name} at {t} K {p} Pa {gas.species_names[i]} '
                                 f'{actual[i]} vs {expected[i]}, scaled={err}')
            errors[name] = max(errors.get(name,0.),err)
    return dict(states=len(trials), errors=errors, max_scaled_error=max(errors.values()))


def build(gas, files, directory, read_only, rates, thermo):
    start = time.perf_counter()
    if 'kinetix' not in (rates,thermo):
        raise ValueError('expected at least one KinetiX kernel')
    root = directory.expanduser().resolve()
    if not read_only:
        root.mkdir(mode=0o700,parents=True,exist_ok=True)
    st = root.stat()
    if st.st_uid != os.geteuid() or st.st_mode & 0o022:
        raise PermissionError('material cache must be private and owned by the running user')
    desc = dict(abi='material-f64', rates=rates, thermo=thermo, phase=gas.name,
                version=REVISION, source=generator(), platform=cache.platform_id(),
                cantera=ct.__version__, species=gas.species_names, weights=gas.molecular_weights.tolist(),
                files=sorted(files.values()), compiler=cache.compiler_id(),
                tools=[cache.digest(Path(p).read_bytes()) for p in
                       (__file__,gas_kinetix.__file__,gas_codegen.__file__,cache.__file__)])
    key = cache.identity(desc)
    folder = root/key
    hit = True
    if not read_only and not folder.exists():
        with (root/(key+'.lock')).open('a+b') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            if not folder.exists():
                hit = False
                with tempfile.TemporaryDirectory(prefix='.kx-',dir=root) as parent:
                    tmp = Path(parent)/'kernel'
                    tmp.mkdir()
                    code = '#include <cmath>\n#include <algorithm>\n'
                    if rates=='generated':
                        code += gas_codegen.generate(gas)
                    code += gas_kinetix.generate(gas,next(iter(files)),tmp,
                                                 rates=='kinetix',thermo=='kinetix')
                    code += '\nextern "C" const char* hf_tag() {return "'+key+'";}\n'
                    cpp, out = tmp/'kernel.cpp', tmp/'gas.so'
                    cpp.write_text(code)
                    subprocess.run([desc['compiler']['path'],*cache.FLAGS,str(cpp),'-o',str(out)],
                                   check=True,stdout=subprocess.DEVNULL)
                    lib = ctypes.CDLL(str(out))
                    state = gas.state
                    metrics = check(gas,lib,rates=='kinetix',thermo=='kinetix')
                    if rates=='generated':
                        metrics['generated'] = gas_codegen.check(gas,lib)
                    gas.state = state
                    manifest = dict(key=key,identity=desc,reference=metrics,
                                    sha256=cache.digest(out.read_bytes()),build_s=time.perf_counter()-start)
                    (tmp/'manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False))
                    tmp.rename(folder)
    record = json.loads((folder/'manifest.json').read_text())
    so = folder/'gas.so'
    if record['key']!=key or record['identity']!=desc or record['sha256']!=cache.digest(so.read_bytes()):
        raise ValueError('invalid KinetiX cache, signature mismatch')
    return dict(key=key,path=str(so),sha256=record['sha256'],reference=record['reference'],
                cache='hit' if hit else 'built',build_s=0. if hit else record['build_s'],
                cache_s=time.perf_counter()-start)
