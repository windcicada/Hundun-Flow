# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

"""Emit an ideal-gas C++ kernel from a resolved Cantera phase and verify its ABI.

All array indices follow the phase order. Only numerical data enter the generated
source. The host owns name mapping, fuel choice, integration and cache policy.
"""
import ctypes
import math


def _finite(x):
    x = float(x)
    if not math.isfinite(x):
        raise ValueError("non-finite mechanism coefficient")
    return x


def _number(x):
    return repr(_finite(x))


def _row(items):
    return "{" + ",".join(items) + "}"


def _literal(value):
    if isinstance(value, tuple):
        return _row(map(_literal, value))
    if isinstance(value, str):
        return "Kind::" + value
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value) if isinstance(value, int) else _number(value)


def _nasa(species, weight, reference):
    import cantera as ct

    thermo = species.thermo
    if not isinstance(thermo, ct.NasaPoly2):
        raise ValueError(f"{species.name}: expected NASA7, got {type(thermo).__name__}")
    if weight <= 0 or thermo.reference_pressure != reference:
        raise ValueError(f"{species.name}: invalid mass or inconsistent reference pressure")
    # Cantera NasaPoly2 packs the high-temperature fit first.
    mid, *poly = thermo.coeffs
    if len(poly) != 14 or not (thermo.min_temp <= mid <= thermo.max_temp):
        raise ValueError(f"{species.name}: unsupported NASA7 split")
    return (_finite(weight), _finite(mid), tuple(map(_finite, poly[7:])),
            tuple(map(_finite, poly[:7])))


def _arrhenius(rate, gas_constant):
    # Cantera exposes A in m, kmol and s at the *actual* reaction order.
    return (_finite(rate.pre_exponential_factor), _finite(rate.temperature_exponent),
            _finite(rate.activation_energy / gas_constant))


def _reaction(reaction, index, terms, gas_constant):
    def span(values):
        first = len(terms)
        for name, value in values.items():
            if name not in index:
                raise ValueError(f"undeclared species {name}")
            if value != 0:
                terms.append((index[name], _finite(value)))
        return first, len(terms)

    def action(stoich, powers):
        # Match Cantera's choice of specialized and general stoichiometry.
        # Expand repeated factors so a negative trial of 2A counts twice.
        simple = (len(stoich) <= 3 and powers == stoich and sum(stoich.values()) <= 3
                  and all(float(x).is_integer() for x in stoich.values()))
        if not simple:
            return span(powers), False
        first = len(terms)
        for name, count in stoich.items():
            terms.extend([(index[name], 1)] * int(count))
        return (first, len(terms)), True

    rate = reaction.rate
    third = reaction.third_body
    bath = {}
    default = 0.
    if third is not None:
        # Cantera uses the common molar density plus sparse exceptions.
        # Explicit collision partners have zero default efficiency.
        default = third.default_efficiency
        eff = third.efficiencies
        if default < 0 or any(v < 0 for v in eff.values()):
            raise ValueError("negative third-body efficiency")
        bath = {s: v - default for s, v in eff.items() if s in index}

    low = ()
    troe = ()
    if rate.type == "Arrhenius":
        kind = "third" if third is not None else "plain"
        high = _arrhenius(rate, gas_constant)
    elif rate.type == "falloff" and third is not None:
        high = _arrhenius(rate.high_rate, gas_constant)
        low = _arrhenius(rate.low_rate, gas_constant)
        if rate.high_rate.pre_exponential_factor <= 0 or rate.low_rate.pre_exponential_factor <= 0:
            raise ValueError("falloff requires positive low- and high-pressure rates")
        if rate.sub_type == "Lindemann":
            kind = "lindemann"
        elif rate.sub_type == "Troe":
            kind = "troe"
            coeffs = list(rate.falloff_coeffs)
            if len(coeffs) not in (3, 4) or min(coeffs[1:3]) <= 0:
                raise ValueError("unsupported Troe coefficients")
            troe = tuple(map(_finite, coeffs))
        else:
            raise ValueError(f"unsupported falloff type {rate.sub_type}")
    else:
        raise ValueError(f"unsupported rate {reaction.reaction_type}")

    # The forward kinetic orders need not be the stoichiometric coefficients.
    # Negative-order continuation is specific to the native COAST mechanism.
    if reaction.orders and reaction.reversible:
        raise ValueError("reversible reaction with explicit orders")
    forward = dict(reaction.reactants)
    forward.update(reaction.orders)
    if any(v < 0 for v in forward.values()):
        raise ValueError("negative order needs an explicit low-concentration policy")
    net = dict(reaction.products)
    for name, coefficient in reaction.reactants.items():
        net[name] = net.get(name, 0.0) - coefficient
    return (kind, bool(reaction.reversible),
            *action(reaction.reactants, forward), *action(reaction.products, reaction.products),
            span(net), span(bath), _finite(default), high, low, troe)


def _material(gas, index, grouped):
    """Specialize fixed stoichiometry. Only gas concentrations vary in this loop."""
    def action(i, side, orders, direction):
        simple = (1 <= sum(side.values()) <= 3 and side == orders and
                  all(float(n).is_integer() for n in side.values()))
        if not simple:
            return f"mass_action(kReactions[{i}].{direction},false,c)"
        a = [f"c[{index[s]}]" for s, n in side.items() for _ in range(int(n))]
        if len(a) == 1:
            return a[0]
        if len(a) == 2:
            # For a repeated factor, the signed trial must count twice.
            negative = f"({a[0]}<0. && {a[1]}<0.)"
        else:
            negative = "(" + "+".join(f"({x}<0.)" for x in a) + ">=2)"
        return f"({negative} ? 0. : {'*'.join(a)})"

    lines = [f"double progress[{gas.n_reactions}];"]
    for i, reaction in enumerate(gas.reactions()):
        high = f"work[{4*i}]"
        third = reaction.third_body
        if third is None:
            k = high
        elif reaction.rate.type == "Arrhenius":
            default = third.default_efficiency
            terms = [f"({_number(v-default)})*c[{index[s]}]"
                     for s, v in third.efficiencies.items() if s in index and v != default]
            correction = "+".join(terms) or "0."
            k = f"{high}*({_number(default)}*total+({correction}))"
        else:
            k = f"rate(kReactions[{i}],c,work+{4*i},total)"
        forward = action(i, reaction.reactants, {**reaction.reactants, **reaction.orders}, "forward")
        reverse = action(i, reaction.products, reaction.products, "reverse")
        qr = f"k*work[{4*i+3}]*{reverse}" if reaction.reversible else "0."
        lines.append(f"{{ const double k={k}; progress[{i}]=k*{forward}-{qr}; }}")
    # Sum into one register per species in the original channel order. No
    # random writes to the source vector or species lookups per reactor.
    for j, entries in enumerate(grouped):
        lines.append("{ double v=0.;")
        for i, weight in entries:
            lines.append(f"  v+=({_number(weight)})*progress[{i}];")
        lines.append(f"  wdot[{j}]=v; }}")
    lines += ["for(int i=0;i<kCount;++i) if (!std::isfinite(wdot[i])) return 4;", "return 0;"]
    return "\n  ".join(lines)


def tables(gas):
    """Resolve SI data once, preserving phase, channel and reduction orders."""
    import cantera as ct

    if gas.thermo_model != "ideal-gas" or gas.n_phases != 1 or not gas.n_reactions:
        raise ValueError("expected one reacting ideal-gas phase")
    if not (gas.max_temp > gas.min_temp > 0 and gas.reference_pressure > 0):
        raise ValueError("empty NASA7 interval or invalid reference pressure")
    index = {name: i for i, name in enumerate(gas.species_names)}
    if len(index) != gas.n_species or gas.n_total_species != gas.n_species:
        raise ValueError("ambiguous phase species layout")
    species = [_nasa(s, w, gas.reference_pressure)
               for s, w in zip(gas.species(), gas.molecular_weights)]
    terms = []
    reactions = []
    # Preserve the original order and every duplicate as a separate channel.
    for i, r in enumerate(gas.reactions()):
        try:
            if gas.multiplier(i) != 1:
                raise ValueError("non-unit reaction multiplier")
            reactions.append(_reaction(r, index, terms, ct.gas_constant))
        except (ValueError, AttributeError) as exc:
            raise ValueError(f"reaction {i+1} ({r.equation}): {exc}") from exc
    if not terms or len(reactions) != gas.n_reactions:
        raise ValueError("incomplete reaction table")
    # Assemble the products and reactants in the same order as the
    # concentration operator. In particular 2A is two additions, and
    # A+B=>A+C contributes to each side before cancellation.
    scatter = []
    grouped = [[] for _ in index]
    for sign in (1, -1):
        blocks = [[], [], [], []]
        for i, r in enumerate(gas.reactions()):
            side = r.products if sign > 0 else r.reactants
            total = sum(side.values())
            simple = (1 <= total <= 3 and all(float(x).is_integer() for x in side.values())
                      and (sign > 0 or {**side, **r.orders} == side))
            for name, number in side.items():
                block = int(total) - 1 if simple else 3
                factor = sign if simple else sign * number
                term = (i, index[name], factor)
                blocks[block].extend([term] * (int(number) if simple else 1))
        for block in blocks:
            for i, j, factor in block:
                scatter.append((i, j, _finite(factor)))
                grouped[j].append((i, factor))
    return index, species, terms, reactions, scatter, grouped


def generate(gas):
    """Return one translation unit in resolved SI units, without linking Cantera."""
    import cantera as ct

    index, species, terms, reactions, scatter, grouped = tables(gas)
    # Preserve the compact unit factor used to expand repeated reactants.
    factors = [_row((str(i), "1." if isinstance(x, int) else _number(x))) for i, x in terms]
    data = [
        "constexpr Entry kScatter[]={\n" + ",\n".join(map(_literal, scatter)) + "};",
        "constexpr double kR=" + _number(ct.gas_constant) + ";",
        "constexpr double kP0=" + _number(gas.reference_pressure) + ";",
        "constexpr double kMin=" + _number(gas.min_temp) + ";",
        "constexpr double kMax=" + _number(gas.max_temp) + ";",
        "constexpr Species kSpecies[]={\n" + ",\n".join(map(_literal, species)) + "};",
        "constexpr Term kTerms[]={\n" + ",\n".join(factors) + "};",
        "constexpr Reaction kReactions[]={\n" + ",\n".join(map(_literal, reactions)) + "};",
    ]
    code = _KERNEL.replace("/* tables */", "\n".join(data))
    return code.replace("/* material */", _material(gas, index, grouped))


_KERNEL = r"""// SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <cmath>
#include <iterator>

namespace {
struct Species { double weight, mid, low[7], high[7]; };
struct Term { int species; double value; };
struct Entry { int channel, species; double weight; };
struct Span { int begin, end; };
struct Arrhenius { double a, b, theta; };
enum class Kind { plain, third, lindemann, troe };
struct Reaction {
  Kind kind;
  bool reversible;
  Span forward;
  bool simple_forward;
  Span reverse;
  bool simple_reverse;
  Span net, bath;
  double default_efficiency;
  Arrhenius high, low;
  double troe[4];
};
/* tables */
constexpr int kCount = std::size(kSpecies);

double weighted_sum(Span range, const double* values) {
  double sum = 0.;
  for (int j=range.begin;j<range.end;++j)
    sum += kTerms[j].value * values[kTerms[j].species];
  return sum;
}

double mass_action(Span range, bool simple, const double* c) {
  // Signed Newton iterates follow Cantera 3.2 StoichManager, including
  // repeated factors. No clamp is applied to the state or the integrator.
  if (simple) {
    double value=1.;
    int negative=0;
    for (int j=range.begin;j<range.end;++j) {
      const double x=c[kTerms[j].species];
      negative+=x<0.;
      value*=x;
    }
    return negative>1 ? 0. : value;
  }
  double value=1.;
  for (int j=range.begin;j<range.end;++j) {
    const auto [k,n] = kTerms[j];
    if (c[k]<=0.) return 0.;
    value*=std::pow(c[k],n);
  }
  return value;
}

// Each reaction owns [high, low, log10(Fcent), 1/Kc]. Collider
// efficiencies, reduced pressure and the Troe broadening still depend on c.
void coefficients(const Reaction& rxn, double t, double log_t,
                  const double* potential, double* a, const double* delta=nullptr) {
  const auto arr = [=](Arrhenius p) {
    return p.a * std::exp(p.b * log_t - p.theta * (1./t));
  };
  a[0] = arr(rxn.high);
  a[1] = (rxn.kind==Kind::lindemann || rxn.kind==Kind::troe) ? arr(rxn.low) : 0.;
  a[2] = 0.;
  if (rxn.kind==Kind::troe) {
    const auto [alpha,t3,t1,t2] = rxn.troe;
    const double fc = (1.-alpha)*std::exp(-t*(1./t3)) + alpha*std::exp(-t*(1./t1))
                    + (t2==0. ? 0. : std::exp(-t2/t));
    a[2] = std::log10(std::max(fc,1.e-300));
  }
  a[3] = rxn.reversible ? std::min(std::exp(delta ? *delta : weighted_sum(rxn.net,potential)),1.e300) : 0.;
}

double rate(const Reaction& rxn, const double* c, const double* a, double total) {
  const double high = a[0];
  if (rxn.kind==Kind::plain) return high;
  const double bath = rxn.default_efficiency*total + weighted_sum(rxn.bath,c);
  if (rxn.kind==Kind::third) return high * bath;
  if (bath==0.) return 0.;
  const double pr = a[1] * bath / (high+1.e-300);
  if (rxn.kind==Kind::lindemann) return (pr*(1./(1.+pr)))*high;
  const double f = a[2];
  const double x = std::log10(std::max(pr,1.e-300)) + (-0.4 - 0.67*f);
  const double z = x / (0.75 - 1.27*f - 0.14*x);
  return (pr*(std::pow(10.,f/(1.+z*z))/(1.+pr)))*high;
}

int production(const double* c, double* wdot, const double* cached,
               double t=0., double log_t=0., const double* potential=nullptr,
               double* forward=nullptr, double* reverse=nullptr) {
  std::fill_n(wdot,kCount,0.);
  double total=0.;
  for (int i=0;i<kCount;++i) total+=c[i];
  double progress[std::size(kReactions)];
  int j=0;
  for (const auto& rxn:kReactions) {
    double local[4];
    if (!cached) coefficients(rxn,t,log_t,potential,local);
    const double* a = cached ? cached+4*j : local;
    const double k = rate(rxn,c,a,total);
    const double qf = k * mass_action(rxn.forward,rxn.simple_forward,c);
    const double qr = rxn.reversible ? k*a[3]*mass_action(rxn.reverse,rxn.simple_reverse,c) : 0.;
    if (!std::isfinite(qf) || !std::isfinite(qr)) return 4;
    if (forward) forward[j]=qf;
    if (reverse) reverse[j]=qr;
    progress[j++]=qf-qr;
  }
  for (const auto& e:kScatter) wdot[e.species]+=e.weight*progress[e.channel];
  for (int i=0;i<kCount;++i) if (!std::isfinite(wdot[i])) return 4;
  return 0;
}

// Inputs are K, Pa and nonnegative mass fractions. Species arrays are in phase
// order. cp and h are mass-specific, wdot and progress rates use kmol/m3/s.
int evaluate(double t, double p, const double* y, double* wdot, double* cp, double* h,
             double* forward, double* reverse) {
  if (!y || !wdot || !cp || !h || !(t>=kMin && t<=kMax) || !(p>0.) ||
      !std::isfinite(p)) return 1;
  const double rt = kR*t;
  const double log_t = std::log(t);
  const double log_c0 = std::log(kP0 / rt);
  const double t2=t*t, t3=t2*t, t4=t2*t2;
  double c[kCount], potential[kCount], sum=0.;
  for (int i=0;i<kCount;++i) {
    if (!(y[i]>=0.)) return 2;
    const auto& s = kSpecies[i];
    c[i] = y[i] / s.weight;
    sum += c[i];
    const auto* a = t<=s.mid ? s.low : s.high;
    const double b=a[1]*t, d=a[2]*t2, e=a[3]*t3, f=a[4]*t4;
    const double h_rt = a[0]+b/2.+d/3.+e/4.+f/5.+a[5]/t;
    const double s_r = a[0]*log_t+b+d/2.+e/3.+f/4.+a[6];
    potential[i] = h_rt - s_r - log_c0;
    cp[i] = kR * (a[0]+b+d+e+f) / s.weight;
    h[i] = rt * h_rt / s.weight;
    if (!std::isfinite(cp[i]) || !std::isfinite(h[i])) return 3;
  }
  if (!(sum>0.) || !std::isfinite(sum)) return 2;
  for (double& ci:c) ci = (ci/sum)*(p/rt);

  return production(c,wdot,nullptr,t,log_t,potential,forward,reverse);
}
} // namespace

// The material driver supplies dimensionless reaction potentials computed
// from the exact standard state used by the host pressure-enthalpy closure.
extern "C" int hf_material(double t, const double* delta, double* work) {
  if (!delta || !work || !(t>0.) || !std::isfinite(t)) return 1;
  const double log_t=std::log(t);
  for (const auto& rxn:kReactions) {
    coefficients(rxn,t,log_t,nullptr,work,delta++);
    for (int i=0;i<4;++i) if (!std::isfinite(work[i])) return 4;
    work+=4;
  }
  return 0;
}

// Direct concentration coordinates (kmol/m3), including signed Newton trials.
// No recomputation of density or normalization at the material substep.
extern "C" int hf_material_source(const double* work, const double* c, double total, double* wdot) {
  if (!work || !c || !wdot) return 1;
  /* material */
}

extern "C" int hf_gas(double t, double p, const double* y,
                      double* wdot, double* cp, double* h) {
  return evaluate(t,p,y,wdot,cp,h,nullptr,nullptr);
}

// Used once during validation to distinguish weak or cancelling channels.
extern "C" int hf_progress(double t, double p, const double* y,
                           double* forward, double* reverse) {
  double w[kCount], cp[kCount], h[kCount];
  if (!forward || !reverse) return 1;
  return evaluate(t,p,y,w,cp,h,forward,reverse);
}
"""


def _states(gas):
    """Exercise both NASA branches, pressure dependence and zero concentrations."""
    import numpy as np

    i = np.arange(1, gas.n_species + 1)
    low, high = gas.min_temp, gas.max_temp
    for j, (f, p) in enumerate(((0.04, 2.e4), (0.2, 1.e5), (0.42, 2.e6),
                                 (0.7, 1.e4), (0.93, 5.e6))):
        # Every species has a nonzero concentration, including radicals.
        y = 10.**(-((i*(j+3)+i*i) % 23) / 6.)
        yield low + f*(high-low), p, y / y.sum()
    names = set(gas.species_names)
    for fuel in ("H2", "CH4"):
        if {fuel, "O2"} <= names:
            y = np.zeros(gas.n_species)
            y[gas.species_index(fuel)] = 0.1
            y[gas.species_index("O2")] = 0.9
            yield low + 0.37*(high-low), 101325., y


def check(gas, lib):
    """Validate the actual shared object against its source phase before publication."""
    import cantera as ct
    import numpy as np

    vector = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    for fn, outputs in ((lib.hf_gas, 3), (lib.hf_progress, 2)):
        fn.argtypes = [ctypes.c_double, ctypes.c_double] + [vector] * (1 + outputs)
        fn.restype = ctypes.c_int
    lib.hf_material.argtypes = [ctypes.c_double, vector, vector]
    lib.hf_material_source.argtypes = [vector, vector, ctypes.c_double, vector]
    lib.hf_material.restype = lib.hf_material_source.restype = ctypes.c_int
    work = np.empty(4*gas.n_reactions)
    w, cp, h, material = (np.empty(gas.n_species) for _ in range(4))
    qf, qr = (np.empty(gas.n_reactions) for _ in range(2))
    errors = {}
    count = 0
    active = False
    state = gas.state
    try:
        for t, p, y in _states(gas):
            count += 1
            gas.TPY = t, p, y
            status = lib.hf_gas(t, p, y, w, cp, h)
            if not status:
                status = lib.hf_progress(t, p, y, qf, qr)
            if not status:
                dn = (gas.product_stoich_coeffs - gas.reactant_stoich_coeffs).sum(axis=0)
                delta = gas.delta_standard_gibbs/(ct.gas_constant*t) - dn*math.log(p/(ct.gas_constant*t))
                status = lib.hf_material(t, np.ascontiguousarray(delta), work)
            if not status:
                status = lib.hf_material_source(work, gas.concentrations, gas.density_mole, material)
            if status:
                raise ValueError(f"gas kernel status {status} at {t:g} K, {p:g} Pa")
            if np.any(w != 0):
                active = True
            # Scale near cancellation by gross production, not the largest
            # species in the phase. Compare each forward/reverse channel too.
            gross = np.abs(gas.creation_rates) + np.abs(gas.destruction_rates)
            scale = ct.gas_constant / gas.molecular_weights
            for name, actual, ref, floor in (
                ("cp", cp, gas.standard_cp_R * scale, scale),
                ("h", h, gas.standard_enthalpies_RT * t * scale, t * scale),
                ("wdot", w, gas.net_production_rates, gross),
                ("material", material, gas.net_production_rates, gross),
                ("forward", qf, gas.forward_rates_of_progress, 0.),
                ("reverse", qr, gas.reverse_rates_of_progress, 0.),
            ):
                denom = np.maximum(np.maximum(np.abs(ref), floor), 1.e-260)
                rel = np.abs(actual-ref) / denom
                i = int(np.argmax(rel))
                err = float(rel[i])
                if not math.isfinite(err) or err > 1.e-9:
                    where = (f"reaction {i+1}" if name in ("forward", "reverse")
                             else gas.species_names[i])
                    raise ValueError(f"{name} {where} at {t:g} K, {p:g} Pa: "
                                     f"computed {actual[i]}, Cantera {ref[i]}, scaled error {err}")
                errors[name] = max(errors.get(name, 0.), err)
    finally:
        gas.state = state
    if not active or not np.any(cp > 0) or not np.any(h != 0):
        raise ValueError("gas check did not exercise a reacting, nonzero thermal state")
    return {"states": count, "n_species": gas.n_species, "n_reactions": gas.n_reactions,
            "max_scaled_error": max(errors.values()), "errors": errors}
