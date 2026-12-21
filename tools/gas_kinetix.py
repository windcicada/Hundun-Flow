# SPDX-License-Identifier: Apache-2.0
"""CPU adaptation of KinetiX's unrolled FP64 NASA7 and reaction routines.

The generator is external. Keep solver order, signed Newton trials and the
kmol convention at the ABI. No KinetiX data or implementation is vendored.
"""
import os
from pathlib import Path
import re
import sys
import tempfile

import cantera as ct


def _load(root):
    sys.path.insert(0, str(root))
    try:
        from kinetix.core import generate as generator
    finally:
        sys.path.pop(0)
    if Path(generator.__file__).resolve() != root / 'kinetix/core/generate.py':
        raise ValueError("KinetiX module and selected source tree differ")
    return generator


def _validate(gas, model):
    # The pinned generator reads complete top-level species and reaction
    # sections. A subset of a file or an imported section is not equivalent.
    units = model['units']
    if (units.get('length') != 'cm' or units.get('quantity', 'mol') != 'mol'
            or units.get('time', 's') != 's'
            or units.get('activation-energy') not in ('cal/mol', 'K')
            or gas.reference_pressure != ct.one_atm):
        raise ValueError("KinetiX expects cm, mol, s, cal/mol or K and 1 atm reference")
    if len(model['reactions']) != gas.n_reactions or len(model['species']) != gas.n_species:
        raise ValueError("KinetiX needs the complete, resolved reaction and species list")
    for s in model['species']:
        if s['thermo']['model'] != 'NASA7' or 'transport' not in s:
            raise ValueError("KinetiX expects NASA7 and transport records")
    for i, (row, rxn) in enumerate(zip(model['reactions'], gas.reactions())):
        if (rxn.orders or row.get('type', 'elementary') not in ('elementary', 'three-body', 'falloff')
                or 'units' in row or 'SRI' in row or 'orders' in row
                or any(not float(n).is_integer() for side in (rxn.reactants, rxn.products)
                       for n in side.values())):
            raise ValueError(f"KinetiX cannot represent orders, units or type at reaction {i+1}")


def _source(path):
    # Remove reaction descriptions from the translation unit. The phase
    # supplies only numerical data, never C++ names or directives.
    text = path.read_text(encoding='utf-8')
    text = re.sub(r'#ifdef DEBUG.*?#endif', '', text, flags=re.S)
    text = re.sub(r'(?m)^\s*//.*$', '', text)
    for macro, value in (('__KINETIX_DEVICE__', 'static'), ('__KINETIX_INLINE__', 'inline'),
                         ('__KINETIX_EXP__', 'std::exp'), ('__KINETIX_POW__', 'std::pow'),
                         ('__KINETIX_LOG10__', 'std::log10'), ('__KINETIX_LOG__', 'std::log')):
        text = text.replace(macro, value)
    return text


def _factor(side, indices, expression):
    # Cantera's simple stoichiometry counts repeated factors separately.
    # Explicit colliders may occur on both sides of the YAML equation but
    # are not chemical reactants in Cantera's signed product test.
    factors = [f'Ci[{indices[s]}]' for s, n in side.items() for _ in range(int(n))]
    if len(factors) == 1:
        return expression
    if len(factors) == 2:
        negative = ' && '.join(f'{x}<0.' for x in factors)
    elif len(factors) == 3:
        negative = '+'.join(f'({x}<0.)' for x in factors) + '>=2'
    else:
        negative = ' || '.join(f'{x}<=0.' for x in factors)
    return f'({negative} ? 0. : {expression})'


def _progress(line, rxn, indices):
    rhs = line.removeprefix('cR = kf * ').removesuffix(';')
    if rxn.reversible:
        forward, reverse = rhs[1:-1].split(' - kr * ')
    else:
        forward, reverse = rhs, None
    forward = _factor(rxn.reactants, indices, forward)
    if reverse is None:
        return f'cR = kf * {forward};'
    reverse = _factor(rxn.products, indices, reverse)
    return f'cR = kf * ({forward} - kr * {reverse});'


def _rates(source, gas, indices):
    # Hoist *only* temperature-dependent expressions from the emitted
    # KinetiX kernel. Bath gas, reduced pressure, falloff and concentration
    # products are evaluated for each trial even at an unchanged T.
    begin = source.index('cfloat gibbs0_RT[')
    split = source.index('cfloat Cm =', begin)
    init = [source[begin:split]]
    body = []
    constants = {}
    rxns = gas.reactions()
    channel = 0
    for raw in source[split:source.rindex('}')].splitlines():
        line = raw.strip()
        if line.startswith('cfloat Cm ='):
            body.append('const double Cm = 1000.*total;')
            continue
        if line.startswith(('cfloat C0 =', 'cfloat rcpC0 =')):
            init.append(line)
            continue
        if line.startswith(('kf = ', 'kr = ', 'Pr = ', 'logFcent = ')):
            name, expr = line.removesuffix(';').split(' = ', 1)
            # KinetiX writes an optional collision partner as the last
            # factor of a third-body kf or reduced pressure Pr.
            match = re.search(r' \* (?:eff|Cm|Ci\[\d+\])$', expr)
            tail = match.group() if match else ''
            expr = expr.removesuffix(tail)
            if re.search(r'\b(?:Ci|eff|Cm|Pr|P|lnP|kf|kr)\b', expr):
                raise ValueError(f"nonthermal term in KinetiX expression {expr}")
            if expr not in constants:
                slot = len(constants)
                constants[expr] = slot
                init.append(f'values[{slot}] = {expr};')
            line = f'{name} = values[{constants[expr]}]{tail};'
        elif line.startswith('cR = kf * '):
            line = _progress(line, rxns[channel], indices)
            channel += 1
        elif line == 'logPr = std::log10(Pr + CFLOAT_MIN);':
            line = 'logPr = std::log10(std::max(Pr,1.e-300));'
        body.append(line)
    if channel != gas.n_reactions or not constants:
        raise ValueError("KinetiX reaction count or rate layout mismatch")
    init = '\n    '.join(init)
    body = '\n  '.join(body)
    n = len(indices)
    load = '\n  '.join(f'Ci[{j}] = 1000.*c[{i}];' for i, j in enumerate(indices.values()))
    store = '\n  '.join(f'out[{i}] = 0.001*wdot[{j}];' for i, j in enumerate(indices.values()))
    return f"""
extern "C" int hf_kx_rates(double T, const double* c, double* out, double total) {{
  if (!(T>0.) || !std::isfinite(T) || !std::isfinite(total) || !c || !out) return 1;
  static thread_local double last=0., values[{len(constants)}];
  if (last!=T) {{
    const double T2=T*T, T3=T2*T, T4=T2*T2, rcpT=1./T, lnT=std::log(T);
    {init}
    last=T;
  }}
  double Ci[{n}], wdot[{n}]={{}};
  {load}
  {body}
  {store}
  for (int i=0;i<{n};++i) if (!std::isfinite(out[i])) return 2;
  return 0;
}}
"""


def _thermo(gas, indices):
    n = len(indices)
    store = []
    for i, j in enumerate(indices.values()):
        r = float(ct.gas_constant / gas.molecular_weights[i])
        store.append(f'cp[{i}]=cp_R[{j}]*{r!r}; h[{i}]=h_RT[{j}]*({r!r}*T);')
    assignments = '\n  '.join(store)
    return f"""
extern "C" int hf_kx_thermo(double T, double* cp, double* h) {{
  if (!(T>0.) || !std::isfinite(T) || !cp || !h) return 1;
  const double T2=T*T, T3=T2*T, T4=T2*T2;
  double cp_R[{n}], h_RT[{n}];
  kinetix_molar_heat_capacity_R(T,T2,T3,T4,cp_R);
  kinetix_enthalpy_RT(T,T2,T3,T4,1./T,h_RT);
  {assignments}
  for (int i=0;i<{n};++i) if (!std::isfinite(cp[i]) || !std::isfinite(h[i])) return 2;
  return 0;
}}
"""


def generate(gas, mechanism: Path, directory: Path, rates: bool, thermo: bool) -> str:
    """Append the selected external routines to the host kernel translation unit."""
    if not (rates or thermo):
        return ""
    root = Path(os.environ['HUNDUN_KINETIX']).resolve(strict=True)
    license_text = (root / 'LICENSE').read_text(encoding='utf-8')
    generator = _load(root)
    model = generator.mech.read_mechanism_yaml(str(mechanism))
    _validate(gas, model)
    with tempfile.TemporaryDirectory(dir=directory, prefix='kinetix-') as tmp:
        path = Path(tmp)
        generator.generate_files(mech_file=str(mechanism), output_dir=tmp,
                                 single_precision=False, target='c++17',
                                 unroll_loops=True, transport=False)
        # KinetiX moves inert species to the end. Resolve the permutation
        # from its actual emitted header once, before compiling the kernel.
        header = (path / 'mech.h').read_text(encoding='utf-8')
        match = re.search(r'species_names\[species_names_length\] = "([^"]+)";', header)
        names = match.group(1).split() if match else []
        if len(names) != gas.n_species or set(names) != set(gas.species_names):
            raise ValueError("KinetiX species order could not be resolved")
        indices = {name: names.index(name) for name in gas.species_names}
        code = ['\n/*\n' + license_text + '\n*/',
                'namespace hf_kinetix {', 'using cfloat=double;']
        if thermo:
            code.extend((_source(path / 'heat_capacity_R.cpp'),
                         _source(path / 'enthalpy_RT.cpp'), _thermo(gas, indices)))
        if rates:
            code.append(_rates(_source(path / 'rates.cpp'), gas, indices))
        code.append('}\n')
        return '\n'.join(code)
