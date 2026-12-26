# SPDX-License-Identifier: Apache-2.0
"""Generate local kinetic tables from Cantera. No solution or history is read."""
from struct import pack
import cantera as ct
import numpy as np


# Use the solver's caloric mass convention for both kinetic concentrations
# and the mixture EOS. Cantera supplies molar Arrhenius data and NASA7 fits.
MASS = {"H": 1.00797, "C": 12.0112, "O": 15.9994, "N": 14.0067, "AR": 39.948}


def item(fmt, *a):
    return pack("<" + fmt, *a)


def record(f, data):
    size = item("i", len(data))
    f.write(size + data + size)


def label(s):
    return s.ljust(16).encode("ascii")


def thermo(folder, phase, elements):
    text, atoms, species = [], b"", b""
    mass = [float(np.float32(MASS[e])) for e in elements]
    for el, weight in zip(elements, mass):
        atoms += label(el) + item("d", weight)
    for sp in phase.species():
        name, fit = sp.name, sp.thermo
        if not isinstance(fit, ct.NasaPoly2) or sp.charge:
            raise ValueError(f"expected a neutral NASA7 gas species: {name}")
        comp = {e.upper(): int(x) for e, x in sp.composition.items()}
        counts = [comp.get(e, 0) for e in elements]
        wm = sum(n * w for n, w in zip(counts, mass))
        formula = "".join(f"{e:<2}{n:3}" for e, n in zip(elements, counts) if n)
        mid, *coeff = fit.coeffs
        coeff = [f"{x:15.8E}" for x in coeff]
        if any(len(x) != 15 for x in coeff) or len(formula) > 20:
            raise ValueError(name)
        text.append(f"{name:<24}{formula:<20}G{fit.min_temp:10.2f}{fit.max_temp:10.2f}{mid:8.2f}")
        text.extend("".join(coeff[i:i + 5]) for i in (0, 5, 10))
        series = [float(x) for x in coeff]
        species += label(name) + item(f"{len(counts)}i2idi17d", *counts, 0, 0, wm, 3,
                                       fit.min_temp, mid, fit.max_temp, *series[7:], *series[:7])
    (folder / "therm.d").write_text("\n".join(text) + "\n", encoding="ascii")
    return atoms, species


def rate(law, degree):
    # kmol/m3 -> mol/cm3. The stored activation temperature is E/R in kelvin.
    return (law.pre_exponential_factor * 1000.0 ** (degree - 1),
            law.temperature_exponent, law.activation_energy / ct.gas_constant)


def detailed(phase):
    rows, fall, bodies = [], [], []
    for idx, r in enumerate(phase.reactions(), 1):
        body = r.third_body
        left, right = dict(r.reactants), dict(r.products)
        if r.orders or r.reaction_type not in ("Arrhenius", "three-body-Arrhenius",
                                               "falloff-Troe", "falloff-Lindemann"):
            raise ValueError(r.equation)
        if body and body.name != "M":
            # Cantera separates explicit collision partners from the equation.
            if body.default_efficiency or body.efficiencies != {body.name: 1.0}:
                raise ValueError(r.equation)
            for side in left, right:
                side[body.name] = side.get(body.name, 0) + 1
            body = None
        degree = sum(left.values())
        law = r.rate
        if body:
            entries = list(body.efficiencies.items())
            if len(entries) > 10 or body.default_efficiency != 1.:
                raise ValueError(r.equation)
            data = item("ii", idx, len(entries))
            for name, factor in entries:
                data += item("id", phase.species_index(name) + 1, factor)
            bodies.append(data.ljust(128, b"\0"))
            if r.reaction_type.startswith("falloff"):
                troe = r.reaction_type.endswith("Troe")
                broad = list(law.falloff_coeffs)
                if len(broad) != (4 if troe else 0):
                    raise ValueError(r.equation)
                pars = [*rate(law.low_rate, degree + 1), *broad]
                fall.append(item("iii109d", idx, 4 if troe else 1, 0,
                                 *pars, *([0.] * (109 - len(pars)))))
                law = law.high_rate
            else:
                degree += 1
        terms = []
        for sign, side in [(-1, left), (1, right)]:
            for name, count in side.items():
                if count != int(count) or sum(side.values()) > 4:
                    raise ValueError(r.equation)
                terms.append(item("ii", sign * int(count), phase.species_index(name) + 1))
        if len(terms) > 7:
            raise ValueError(r.equation)
        k = len(terms) if r.reversible else -len(terms)
        rows.append(item("ii3d", k, len(left), *rate(law, degree)) + b"".join(terms).ljust(56, b"\0"))
    return rows, fall, bodies


def jl4(phase):
    # Record layout of the native JL4 kernel. Fractional stoichiometry and
    # forward kinetic orders are independent, including the negative H2 order.
    indices = [[1, 2, 0, 4, 6], [1, 5, 0, 4, 6], [6, 2, 0, 5],
               [5, 2, 6, 6, 2], [4, 5, 0, 3, 6]]
    nu = [[-1, -.5, 0, 1, 2], [-1, -1, 0, 1, 3], [-1, -.5, 0, 1],
          [-1, -1, -1, 2, 1.5], [-1, -1, 0, 1, 1]]
    rows, fractional, orders = [], [], []
    for i, r in enumerate(phase.reactions()):
        special = i in (0, 2, 3)
        counts = nu[i] + [0.] * (7 - len(nu[i]))
        ids = indices[i] + [0] * (7 - len(indices[i]))
        if special:
            fractional.append(item("i7d", i + 1, *counts))
            overrides = dict(r.orders)
            row = item("i", i + 1)
            for k, n in zip(ids, counts):
                if k:
                    exponent = overrides.get(phase.species_name(k - 1), -n) if n < 0 else n
                    row += item("id", -k if n < 0 else k, exponent)
            orders.append(row.ljust(124, b"\0"))
        degree = sum({**r.reactants, **r.orders}.values())
        data = item("ii3d", (-4, -4, -3, -5, 4)[i], len(r.reactants), *rate(r.rate, degree))
        rows.append(data + b"".join(item("ii", 0 if special else int(n), k)
                                    for n, k in zip(counts, ids)))
    return rows, fractional, orders


def write(folder, output, fuel, mechanism):
    native = mechanism == "jl4"
    file = str(folder / "jl4.yaml") if native else mechanism + ".yaml"
    phase = ct.Solution(file)
    elements = [e.upper() for e in phase.element_names]
    names = phase.species_names
    target = output / "Fuels" / fuel / mechanism
    target.mkdir(parents=True)
    summary = f"ELEMENTS {' '.join(elements)} END\nSPECIES {' '.join(names)} END\nREACTIONS\n"
    (target / "chemistry.d").write_text(summary, encoding="ascii")
    atoms, species = thermo(target, phase, elements)
    if native:
        parts = jl4(phase)
        meta = [166, 262, 11, 4, 7, 5, 7, 10, 3, 5, 3, 2, 109, 0, 0, 0, 0, 0, 0, 0, 3, 3, 10]
    else:
        parts = detailed(phase)
        rows, fall, bodies = parts
        meta = [0, 0, 0, len(elements), len(names), len(rows), 7, 10, 3, 5, 3, 2, 109,
                0, len(fall), len(bodies), 0, 0, 0, 0, 0, 0, 10]
    with (target / "linkfile.d").open("xb") as f:
        record(f, label("3.6") + label("DOUBLE") + item("i", 0))
        record(f, item("23id", *meta, float(np.float32(.001))))
        record(f, atoms)
        record(f, species)
        for records in parts:
            if records:
                record(f, b"".join(records))
    print(f"{mechanism}: {len(names)} species, {phase.n_reactions} rate records, Cantera {ct.__version__}")
