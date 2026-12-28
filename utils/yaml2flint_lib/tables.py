"""The native input files of FLINT (docs/user/input/native.md)."""
import collections
import math
import os
import re

import cantera as ct
import numpy as np

from .mechanism import CLASSES, Refused

RU = ct.gas_constant   # J/(kmol K)
BIG, TINY = 1.0e300, 1.0e-300
LN10 = math.log(10.0)
# every file FLINT may read in an input folder: a stale one would be loaded with the new mechanism
INPUT_FILES = ['phase.txt', 'composition.txt', 'chemistry-info.txt', 'chemistry-Plog.dat', 'chemistry-Chebyshev.dat'] + [
    f'{stem}.{ext}' for ext in ('dat', 'szplt')
    for stem in ('thermo', 'transport', 'diffusion', 'chemistry-Arrhenius', 'chemistry-Troe', 'chemistry-Lindemann',
                 'chemistry-SRI')]


# ---------------------------------------------------------------------------
# Properties and rates
# ---------------------------------------------------------------------------
def thermo_tables(gas, T):
    """cp, h, s of every species at 1 atm, arrays (nT, ns) in J/kmol(/K)."""
    shape = (len(T), gas.n_species)
    cp, h, s = np.empty(shape), np.empty(shape), np.empty(shape)
    for i, Ti in enumerate(T):
        gas.TP = Ti, ct.one_atm
        cp[i], h[i], s[i] = gas.standard_cp_R, gas.standard_enthalpies_RT * Ti, gas.standard_entropies_R
    for k, sp in enumerate(gas.species()):
        lo, hi = sp.thermo.min_temp, sp.thermo.max_temp
        for Tb, out in ((lo, T < lo), (hi, T > hi)):
            if out.any():
                gas.TP = Tb, ct.one_atm
                cpb = gas.standard_cp_R[k]
                cp[out, k] = cpb
                h[out, k] = gas.standard_enthalpies_RT[k] * Tb + cpb * (T[out] - Tb)
                s[out, k] = gas.standard_entropies_R[k] + cpb * np.log(T[out] / Tb)
    return cp * RU, h * RU, s * RU


def log_kc(mech, T, h, s):
    """ln of the equilibrium constants in concentration units (kmol/m3), array (nT, nr)."""
    nu = np.zeros((len(mech.species), len(mech.reactions)))
    for j, r in enumerate(mech.reactions):
        for sp, dnu in r.net().items():
            nu[mech.slot[sp] - 1, j] = dnu
    g_RT = h / (RU * T[:, None]) - s / RU   # at 1 atm, the pressure of the entropies
    return -g_RT @ nu + np.outer(np.log(ct.one_atm / (RU * T)), nu.sum(axis=0))


def log_arrhenius(rate, T, Ea=None):
    """ln|k| of a modified Arrhenius expression"""
    A, Ea = abs(rate.pre_exponential_factor), rate.activation_energy if Ea is None else Ea
    if A == 0.0:
        return np.full_like(T, -np.inf)
    return math.log(A) + rate.temperature_exponent * np.log(T) - Ea / (RU * T)


def arrhenius(rate, T):
    with np.errstate(over='ignore', under='ignore'):
        return rate.pre_exponential_factor * T**rate.temperature_exponent * np.exp(-rate.activation_energy / (RU * T))


def blowers_masel_energy(rate, dH):
    """Activation energy (J/kmol) for the reaction enthalpies dH"""
    E0, w = rate.activation_energy, rate.bond_energy
    if E0 == 0.0:
        return np.where(dH > 0.0, dH, 0.0)
    vp = 2.0 * w * ((w + E0) / (w - E0))
    with np.errstate(divide='ignore', invalid='ignore'):
        Ea = (w + dH / 2.0) * (vp - 2.0 * w + dH)**2 / (vp**2 - 4.0 * w**2 + dH**2)
    return np.where(dH < -4.0 * E0, 0.0, np.where(dH > 4.0 * E0, dH, Ea))


def chebyshev_columns(rate, T):
    """log10(k) = sum_j c_j(T) T_j(reduced log p): the c_j, array (nT, n_pressure). Outside the temperature range
    of the fit, where the polynomials diverge, log10(k) continues as a line in 1/T, the Arrhenius law at the bound."""
    lo, hi = rate.temperature_range
    x = (2.0 / T - 1.0 / lo - 1.0 / hi) / (1.0 / hi - 1.0 / lo)
    inside = np.clip(x, -1.0, 1.0)
    cheb = np.polynomial.chebyshev
    slope = cheb.chebder(rate.data, axis=0) if rate.n_temperature > 1 else np.zeros((1, rate.n_pressure))
    return cheb.chebval(inside, rate.data).T + (x - inside)[:, None] * cheb.chebval(inside, slope).T


def f_center(r, T):
    """F_cent(T) of Troe's broadening factor; a zero T1 or T3 drops its term, as in Cantera."""
    if r.law == 'falloff-Tsang':
        A, B = r.rate.falloff_coeffs
        return A + B * T
    a, T3, T1, *T2 = r.rate.falloff_coeffs
    with np.errstate(over='ignore', under='ignore'):
        def term(c, Tc):
            return c * np.exp(-T / Tc) if abs(Tc) > TINY else np.zeros_like(T)
        F = term(1.0 - a, T3) + term(a, T1)
        if T2 and T2[0] != 0.0:
            F = F + np.exp(-T2[0] / T)
    return F


def sri_factors(rate, T):
    """G(T), D(T) of the SRI broadening factor F = D * G**(1/(1 + log10(Pr)**2))"""
    a, b, c, *de = rate.falloff_coeffs
    d, e = de or (1.0, 0.0)
    with np.errstate(over='ignore', under='ignore'):
        G = a * np.exp(-b / T)
        if c != 0.0:
            G = G + np.exp(-T / c)
        return G, d * T**e


def bounded(x):
    """Finite, and zero below the normal range: what every Fortran reader takes."""
    x = np.clip(np.nan_to_num(x, nan=np.nan, posinf=BIG, neginf=-BIG), -BIG, BIG)
    return np.where(np.abs(x) < TINY, 0.0, x)


def extend(T, y, lo, hi):
    """y(T) (first axis T) continued outside [lo, hi] with the power law of T it has at the bound."""
    inside = np.flatnonzero((T >= lo) & (T <= hi))
    if len(inside) < 2:
        raise Refused(f'the temperature range has no overlap with the {lo:g}-{hi:g} K of the transport data')
    a, b = inside[0], inside[-1]
    for i, j, out in ((a, a + 1, slice(0, a)), (b, b - 1, slice(b + 1, None))):
        n = np.log(y[j] / y[i]) / np.log(T[j] / T[i])
        y[out] = y[i] * np.power.outer(T[out] / T[i], n)
    return y


def transport_tables(gas, T, diffusion):
    """Viscosity and conductivity of the pure species (nT, ns), and D_ij at 1 atm (nT, npairs) or None."""
    ns = gas.n_species
    lo, hi = gas.min_temp, gas.max_temp
    inside = np.flatnonzero((T >= lo) & (T <= hi))
    mu, k = np.ones((len(T), ns)), np.ones((len(T), ns))
    pairs = np.triu_indices(ns, 1)
    D = np.ones((len(T), len(pairs[0]))) if diffusion else None
    pure = np.eye(ns)
    for i in inside:
        gas.TP = T[i], ct.one_atm
        mu[i] = gas.species_viscosities
        if diffusion:
            D[i] = gas.binary_diff_coeffs[pairs]
        for n in range(ns):
            gas.TPX = T[i], ct.one_atm, pure[n]
            k[i, n] = gas.thermal_conductivity
    for y in (mu, k, D):
        if y is not None:
            extend(T, y, lo, hi)
    return mu, k, D


# ---------------------------------------------------------------------------
# Files
# ---------------------------------------------------------------------------
def write_tecplot(path, title, variables, T, zones):
    """zones: (title, columns) of each zone, the columns being arrays over T."""
    row = '%.1f' + ' %.15E' * (len(variables) - 1) + '\n'
    with open(path, 'w') as f:
        f.write(f'TITLE = "{title}"\nVARIABLES = ' + ', '.join(f'"{v}"' for v in variables) + '\n')
        for zone, columns in zones:
            data = np.column_stack([T, *columns])
            f.write(f'ZONE T="{zone}"\nI={len(T)}, F=POINT\n')
            f.write(row * len(T) % tuple(data.ravel()))


def write_species(gas, outdir, T, cp, h, s):
    elements = sorted(gas.element_names)
    with open(os.path.join(outdir, 'phase.txt'), 'w') as f:
        f.write('ideal-gas phase\n')
        f.writelines(f'{n} {w:.9f}\n' for n, w in zip(gas.species_names, gas.molecular_weights))
    with open(os.path.join(outdir, 'composition.txt'), 'w') as f:
        f.write(f'{len(elements)}\n' + '\n'.join(elements) + '\n\ncomposition\n')
        f.writelines(' '.join(f'{sp.composition.get(el, 0.0):g}' for el in elements) + '\n' for sp in gas.species())
    W = gas.molecular_weights
    dcp = np.gradient(cp, T, axis=0)
    write_tecplot(os.path.join(outdir, 'thermo.dat'), 'Mass Thermodynamic Properties',
                  ('Temperature', 'Cp', 'Enthalpy', 'Entropy', 'dCp'), T,
                  ((n, [y[:, k] / W[k] for y in (cp, h, s, dcp)]) for k, n in enumerate(gas.species_names)))


def write_chemistry_info(mech, outdir):
    def token(sp):   # FLINT reads the rows list-directed: a separator in a name needs quotes
        return "'" + sp.replace("'", "''") + "'" if re.search(r"[,;/*'\"]", sp) else sp
    reactions = mech.reactions
    orders = [(r.number, sp, o) for r in reactions for sp, o in r.orders.items()]
    with open(os.path.join(outdir, 'chemistry-info.txt'), 'w') as f:
        f.write(f'{mech.name}\nN.ro species = {len(mech.species)}\nN.ro reactions = {len(reactions)}\n\n')
        f.write('General loop info. They are not used if the mechanism is explicitly defined\n\nReaction type\n')
        f.writelines(f'{r.number} {r.label}\n' for r in reactions)
        f.write('\nReaction definition\n')
        for r in reactions:
            tb = r.third_body
            for sp in mech.species:
                eff = tb.efficiency(sp) if tb else 0.0
                f.write(f'{r.number} {token(sp)} {r.reactants.get(sp, 0.0)!r} {r.products.get(sp, 0.0)!r} {float(eff)!r}\n')
            m = 1.0 if tb else 0.0
            f.write(f'{r.number} M {m} {m} 0.0\n')
        f.write(f'\nReaction orders\n{len(orders)}\n')
        f.writelines(f'{i} {token(sp)} {o!r}\n' for i, sp, o in orders)


def arrhenius_columns(r, T, lnkc, dH):
    """kf and kb of a rate that depends on T only; kb in logarithms: kf and Kc may both underflow where their
    ratio does not"""
    sign = 1.0
    if r.law == 'Chebyshev':
        lnkf = LN10 * chebyshev_columns(r.rate, T)[:, 0]
    else:
        lnkf = log_arrhenius(r.rate, T, blowers_masel_energy(r.rate, dH) if r.law == 'Blowers-Masel' else None)
        sign = math.copysign(1.0, r.rate.pre_exponential_factor)
    with np.errstate(over='ignore', under='ignore'):
        kf = arrhenius(r.rate, T) if r.law == 'Arrhenius' else sign * np.exp(lnkf)
        kb = sign * np.exp(lnkf - lnkc) if r.reversible else np.zeros_like(T)
    return [kf, kb]


def write_rates(mech, outdir, T, h, s):
    """The rate tables, one zone per reaction of the class in the order of the mechanism."""
    lnkc = log_kc(mech, T, h, s)
    zones = {kind: [] for kind in CLASSES}
    for j, r in enumerate(mech.reactions):
        if r.kind == 'arrhenius':
            dH = sum(dnu * h[:, mech.slot[sp] - 1] for sp, dnu in r.net().items())
            zones[r.kind].append(arrhenius_columns(r, T, lnkc[:, j], dH))
            continue
        # 0 marks an irreversible reaction: the constant of a reversible one never gets there
        kc = np.exp(np.clip(lnkc[:, j], math.log(TINY), math.log(BIG))) if r.reversible else np.zeros_like(T)
        limits = []   # the rate constants, which must not be negative
        if r.kind == 'chebyshev':
            zones[r.kind].append((*r.rate.pressure_range, kc, chebyshev_columns(r.rate, T)))
        elif r.kind == 'plog':
            levels = collections.defaultdict(lambda: np.zeros_like(T))
            for p, rate in r.rate.rates:
                levels[p] = levels[p] + arrhenius(rate, T)
            pressures = sorted(levels)
            limits = [levels[p] for p in pressures]
            zones[r.kind].append((pressures, kc, limits))
        else:
            limits = [arrhenius(r.rate.high_rate, T), arrhenius(r.rate.low_rate, T)]
            broadening = {'troe': lambda: [f_center(r, T)], 'sri': lambda: list(sri_factors(r.rate, T)), 'lindemann': list}
            zones[r.kind].append(limits + [kc] + broadening[r.kind]())
        negative = [T[k < 0.0] for k in limits if (k < 0.0).any()]
        if negative:
            raise Refused(f'reaction {r.number} ({r.equation}; {r.type}) has a negative rate constant at '
                          f'{negative[0][0]:g} K, which FLINT refuses')

    for kind, stem, title, variables in (
            ('arrhenius', 'Arrhenius', 'Arrhenius data', ('Temperature', 'kf', 'kb')),
            ('troe', 'Troe', 'Fall-off Troe data', ('Temperature', 'k_inf', 'k_0', 'k_c', 'F_cent')),
            ('lindemann', 'Lindemann', 'Fall-off Lindemann data', ('Temperature', 'k_inf', 'k_0', 'k_c')),
            ('sri', 'SRI', 'Fall-off SRI data', ('Temperature', 'k_inf', 'k_0', 'k_c', 'G', 'D'))):
        if zones[kind]:
            write_tecplot(os.path.join(outdir, f'chemistry-{stem}.dat'), title, variables, T,
                          ((f'Reaction {i}', [bounded(c) for c in columns]) for i, columns in enumerate(zones[kind], 1)))
    write_pressure_table(os.path.join(outdir, 'chemistry-Plog.dat'), T, [
        ([f'pressures {len(pressures)}'] + [f'{p:.16E}' for p in pressures], kc, [bounded(k) for k in limits])
        for pressures, kc, limits in zones['plog']])
    write_pressure_table(os.path.join(outdir, 'chemistry-Chebyshev.dat'), T, [
        ([f'pressures {lo:.16E} {hi:.16E} {c.shape[1]}'], kc, list(c.T)) for lo, hi, kc, c in zones['chebyshev']])


def write_pressure_table(path, T, reactions):
    """The text format 1 of the pressure-dependent rates; reactions: (header lines, Kc, columns) of each one"""
    if not reactions:
        return
    with open(path, 'w') as f:
        f.write(f'format 1\nreactions {len(reactions)}\n')
        for i, (header, kc, columns) in enumerate(reactions, 1):
            f.write(f'reaction {i}\n' + '\n'.join(header) + f'\ntemperatures {int(T[0])} {int(T[-1])}\ndata\n')
            data = np.column_stack([T, kc, *columns])
            f.write(('%.1f' + ' %.15E' * (data.shape[1] - 1) + '\n') * len(T) % tuple(data.ravel()))
            f.write('end reaction\n')


def write_transport(gas, outdir, T, diffusion):
    """transport.dat (and diffusion.dat); returns a message when the YAML does not allow it."""
    try:
        gas.transport_model = 'mixture-averaged'
    except ct.CanteraError:
        without = [sp.name for sp in gas.species() if sp.transport is None]
        return 'no transport data for ' + ', '.join(without[:10]) + (' ...' if len(without) > 10 else '') if without \
            else 'Cantera cannot build the mixture-averaged model'
    names = gas.species_names
    mu, k, D = transport_tables(gas, T, diffusion and len(names) > 1)
    write_tecplot(os.path.join(outdir, 'transport.dat'), 'Transport Properties',
                  ('Temperature', 'Viscosity', 'Conductivity'), T, ((n, [mu[:, i], k[:, i]]) for i, n in enumerate(names)))
    if D is not None:
        pairs = zip(*np.triu_indices(len(names), 1))
        write_tecplot(os.path.join(outdir, 'diffusion.dat'), f'Binary Diffusion Coefficients (Pref={ct.one_atm:.6f} Pa)',
                      ('Temperature', 'Dij'), T, ((f'{names[i]}-{names[j]}', [D[:, p]]) for p, (i, j) in enumerate(pairs)))
    return None


def write(mech, outdir, T, transport=True, diffusion=False):
    """Every input file into outdir; returns the message of write_transport."""
    gas = mech.gas
    cp, h, s = thermo_tables(gas, T)
    write_species(gas, outdir, T, cp, h, s)
    if gas.n_reactions:
        write_chemistry_info(mech, outdir)
        write_rates(mech, outdir, T, h, s)
    return write_transport(gas, outdir, T, diffusion) if transport else None
