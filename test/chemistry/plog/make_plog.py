#!/usr/bin/env python3
"""Generate FLINT native tables (including chemistry-Plog.dat) and fixtures for test-plog.

Provides ``write_native_tables`` (usable standalone or imported by other scripts)
to write FLINT's native files from a Cantera 3.x YAML mechanism on a 1 K grid:
  phase.txt, composition.txt, chemistry-info.txt, chemistry-Arrhenius.dat,
  chemistry-Troe.dat, chemistry-Lindemann.dat, chemistry-Plog.dat, and
  (optionally) thermo.dat.

Run from the repository root:
  python3 test/chemistry/plog/make_plog.py
"""
import collections
import math
import os
import sys
import numpy as np
import cantera as ct

HERE = os.path.dirname(os.path.abspath(__file__))
RU = ct.gas_constant  # 8314.46261815324 J/(kmol*K)
KC_MAX = 1.0e300


def _clamp_kc(val: float) -> float:
    if not math.isfinite(val) or val > KC_MAX:
        return KC_MAX
    return val


def write_native_tables(gas, outdir, Tmin, Tmax, mech_name=None,
                        include_thermo=False, include_orders=True):
    """Write FLINT native tables for ``gas`` on integer grid ``Tmin..Tmax`` [K]."""
    os.makedirs(outdir, exist_ok=True)
    name = mech_name if mech_name is not None else gas.name
    ns = gas.n_species
    nr = gas.n_reactions
    sp_names = list(gas.species_names)
    mw = gas.molecular_weights
    rxns = list(gas.reactions())

    # 1. phase.txt
    with open(os.path.join(outdir, 'phase.txt'), 'w') as f:
        f.write('ideal-gas phase\n')
        for s, w in zip(sp_names, mw):
            f.write(f'{s} {w:.12f}\n')

    # 2. composition.txt
    els = list(gas.element_names)
    with open(os.path.join(outdir, 'composition.txt'), 'w') as f:
        f.write(f'{len(els)}\n')
        for el in els:
            f.write(f'{el}\n')
        f.write('\ncomposition\n')
        for s in sp_names:
            comp = gas.species(s).composition
            row = ' '.join(str(int(round(comp.get(el, 0.0)))) for el in els)
            f.write(row + '\n')

    # 3. thermo.dat (optional)
    Ts = np.arange(Tmin, Tmax + 1, dtype=np.float64)
    nT = len(Ts)
    if include_thermo:
        with open(os.path.join(outdir, 'thermo.dat'), 'w') as f:
            f.write('TITLE = "Mass Thermodynamic Properties"\n')
            f.write('VARIABLES = "Temperature", "Cp", "Enthalpy", "Entropy", "dCp"\n')
            cp_all = np.empty((nT, ns))
            h_all = np.empty((nT, ns))
            s_all = np.empty((nT, ns))
            # Evaluate via gas.TP for exact Cantera consistency (including NASA7/NASA9)
            for iT, T in enumerate(Ts):
                gas.TP = float(T), ct.one_atm
                cp_all[iT, :] = gas.standard_cp_R * RU / mw
                h_all[iT, :] = gas.standard_enthalpies_RT * RU * T / mw
                s_all[iT, :] = gas.standard_entropies_R * RU / mw
            for isp, s in enumerate(sp_names):
                f.write(f'ZONE T="{s}"\nI={nT}, F=POINT\n')
                lines = [
                    f'{Ts[iT]:.1f} {cp_all[iT, isp]:.12f} {h_all[iT, isp]:.12f} '
                    f'{s_all[iT, isp]:.12f} 0.000000\n'
                    for iT in range(nT)
                ]
                f.writelines(lines)

    # Classify reactions
    idx_arrh, idx_troe, idx_lind, idx_plog = [], [], [], []
    for ir, r in enumerate(rxns):
        rt = r.reaction_type
        if rt in ('Arrhenius', 'three-body-Arrhenius'):
            idx_arrh.append(ir)
        elif rt == 'falloff-Troe':
            idx_troe.append(ir)
        elif rt == 'falloff-Lindemann':
            idx_lind.append(ir)
        elif rt == 'pressure-dependent-Arrhenius':
            idx_plog.append(ir)
        else:
            raise ValueError(f'Unsupported reaction type {rt!r} in reaction {ir+1}: {r.equation}')

    # 4. chemistry-info.txt
    with open(os.path.join(outdir, 'chemistry-info.txt'), 'w') as f:
        f.write(f'{name}\n')
        f.write(f'N.ro species = {ns}\n')
        f.write(f'N.ro reactions = {nr}\n\n')
        f.write('General loop info. They are not used if the mechanism is exlplicitly defined\n\n')
        f.write('Reaction type\n')
        for ir, r in enumerate(rxns):
            f.write(f'{ir+1} {r.reaction_type}\n')
        f.write('\nReaction definition\n')
        for ir, r in enumerate(rxns):
            tb = getattr(r, 'third_body', None)
            has_tb = tb is not None and r.reaction_type in (
                'three-body-Arrhenius', 'falloff-Troe', 'falloff-Lindemann'
            )
            for s in sp_names:
                nr_s = r.reactants.get(s, 0.0)
                np_s = r.products.get(s, 0.0)
                eff = tb.efficiency(s) if has_tb else 0.0
                f.write(f'{ir+1} {s} {nr_s!r} {np_s!r} {eff!r}\n')
            mflag = '1.0' if has_tb else '0.0'
            f.write(f'{ir+1} M {mflag} {mflag} 0.0\n')
        if include_orders:
            orders_rows = []
            for ir, r in enumerate(rxns):
                if r.orders:
                    for s, o in r.orders.items():
                        orders_rows.append((ir + 1, s, o))
            f.write('\nReaction orders\n')
            f.write(f'{len(orders_rows)}\n')
            for ir1, s, o in orders_rows:
                f.write(f'{ir1} {s} {o!r}\n')

    # Precompute equilibrium constants Kc(T, ir)
    kc_all = np.zeros((nT, nr), dtype=np.float64)
    for iT, T in enumerate(Ts):
        gas.TP = float(T), ct.one_atm
        kc_all[iT, :] = gas.equilibrium_constants
    for ir, r in enumerate(rxns):
        if not r.reversible:
            kc_all[:, ir] = 0.0
        else:
            col = kc_all[:, ir]
            bad = ~np.isfinite(col) | (col > KC_MAX)
            if np.any(bad):
                col[bad] = KC_MAX

    def eval_arrhenius_vec(rate, Tvec):
        A = rate.pre_exponential_factor
        b = rate.temperature_exponent
        Ea = rate.activation_energy
        with np.errstate(over='ignore', under='ignore'):
            arg = np.clip(-Ea / (RU * Tvec), -745.0, 709.0)
            return A * (Tvec ** b) * np.exp(arg)

    # 5. chemistry-Arrhenius.dat
    if idx_arrh:
        with open(os.path.join(outdir, 'chemistry-Arrhenius.dat'), 'w') as f:
            f.write('TITLE = "Arrhenius data"\n')
            f.write('VARIABLES = "Temperature", "kf", "kb"\n')
            for j, ir in enumerate(idx_arrh, 1):
                r = rxns[ir]
                kf = eval_arrhenius_vec(r.rate, Ts)
                if r.reversible:
                    kc = kc_all[:, ir]
                    with np.errstate(over='ignore', under='ignore', divide='ignore'):
                        kb = np.where(kc > 0.0, kf / kc, 0.0)
                        kb = np.where(np.isfinite(kb), kb, KC_MAX)
                else:
                    kb = np.zeros_like(kf)
                f.write(f'ZONE T="Reaction {j}"\nI={nT}, F=POINT\n')
                f.writelines(
                    f'{Ts[iT]:10.3f}  {kf[iT]: .16E}  {kb[iT]: .16E}\n'
                    for iT in range(nT)
                )

    # 6. chemistry-Troe.dat
    if idx_troe:
        with open(os.path.join(outdir, 'chemistry-Troe.dat'), 'w') as f:
            f.write('TITLE = "Fall-off Troe data"\n')
            f.write('VARIABLES = "Temperature", "k_inf", "k_0", "k_c", "F_cent"\n')
            for j, ir in enumerate(idx_troe, 1):
                r = rxns[ir]
                kinf = eval_arrhenius_vec(r.rate.high_rate, Ts)
                k0 = eval_arrhenius_vec(r.rate.low_rate, Ts)
                kc = kc_all[:, ir]
                coeffs = list(r.rate.falloff_coeffs)
                a, t3, t1 = coeffs[0], coeffs[1], coeffs[2]
                t2 = coeffs[3] if len(coeffs) > 3 else 0.0
                with np.errstate(over='ignore', under='ignore'):
                    fc = (1.0 - a) * np.exp(-Ts / t3) + a * np.exp(-Ts / t1)
                    if t2 != 0.0:
                        fc = fc + np.exp(-t2 / Ts)
                f.write(f'ZONE T="Reaction {j}"\nI={nT}, F=POINT\n')
                f.writelines(
                    f'{Ts[iT]:10.3f}  {kinf[iT]:.16E}  {k0[iT]:.16E}  '
                    f'{kc[iT]:.16E}  {fc[iT]: .16E}\n'
                    for iT in range(nT)
                )

    # 7. chemistry-Lindemann.dat
    if idx_lind:
        with open(os.path.join(outdir, 'chemistry-Lindemann.dat'), 'w') as f:
            f.write('TITLE = "Fall-off Lindemann data"\n')
            f.write('VARIABLES = "Temperature", "k_inf", "k_0", "k_c"\n')
            for j, ir in enumerate(idx_lind, 1):
                r = rxns[ir]
                kinf = eval_arrhenius_vec(r.rate.high_rate, Ts)
                k0 = eval_arrhenius_vec(r.rate.low_rate, Ts)
                kc = kc_all[:, ir]
                f.write(f'ZONE T="Reaction {j}"\nI={nT}, F=POINT\n')
                f.writelines(
                    f'{Ts[iT]:10.3f}  {kinf[iT]:.16E}  {k0[iT]:.16E}  {kc[iT]:.16E}\n'
                    for iT in range(nT)
                )

    # 8. chemistry-Plog.dat (plain-text format 1)
    if idx_plog:
        with open(os.path.join(outdir, 'chemistry-Plog.dat'), 'w') as f:
            f.write('format 1\n')
            f.write(f'reactions {len(idx_plog)}\n')
            for j, ir in enumerate(idx_plog, 1):
                r = rxns[ir]
                grouped = collections.defaultdict(list)
                for p_pa, ar in r.rate.rates:
                    grouped[float(p_pa)].append(ar)
                ps = sorted(grouped.keys())
                np_lev = len(ps)
                kmat = np.zeros((nT, np_lev), dtype=np.float64)
                for ip, p_pa in enumerate(ps):
                    for ar in grouped[p_pa]:
                        kmat[:, ip] += eval_arrhenius_vec(ar, Ts)
                    if np.any(kmat[:, ip] < 0.0):
                        bad_i = int(np.argmax(kmat[:, ip] < 0.0))
                        raise ValueError(
                            f'PLOG reaction {ir+1} ({r.equation}) has negative summed '
                            f'rate {kmat[bad_i, ip]:.3e} at P={p_pa:.6e} Pa, T={Ts[bad_i]:.1f} K'
                        )
                kc = kc_all[:, ir]
                f.write(f'reaction {j}\n')
                f.write(f'pressures {np_lev}\n')
                f.write(' '.join(f'{p:.16E}' for p in ps) + '\n')
                f.write(f'temperatures {Tmin} {Tmax}\n')
                f.write('data\n')
                for iT in range(nT):
                    kstr = ' '.join(f'{kmat[iT, ip]:.16E}' for ip in range(np_lev))
                    f.write(f'{Ts[iT]:.1f} {kc[iT]:.16E} {kstr}\n')
                f.write('end reaction\n')

    return {'arrh': idx_arrh, 'troe': idx_troe, 'lind': idx_lind, 'plog': idx_plog}


PLOG_BASIC_YAML = """
units: {length: m, quantity: kmol, activation-energy: J/kmol}
phases:
- name: plog-basic
  thermo: ideal-gas
  elements: [H, O, N]
  species: [{h2o2.yaml/species: [H2, O2, H, O, OH, H2O, H2O2, N2]}]
  kinetics: gas
  reactions: [R]
  state: {T: 1200.0, P: 1 atm}
R:
- equation: H + O2 <=> O + OH
  rate-constant: {A: 3.52e13, b: -0.7, Ea: 7.1e7}
- equation: H2 + O2 <=> 2 OH
  type: pressure-dependent-Arrhenius
  duplicate: true
  rate-constants:
  - {P: 0.1 bar, A: 1.0e8, b: 0.2, Ea: 1.5e8}
  - {P: 1.0 bar, A: 5.0e8, b: 0.1, Ea: 1.4e8}
  - {P: 10.0 bar, A: 2.0e9, b: 0.0, Ea: 1.3e8}
- equation: H2 + O2 <=> 2 OH
  type: pressure-dependent-Arrhenius
  duplicate: true
  rate-constants:
  - {P: 0.5 bar, A: 2.0e7, b: 0.5, Ea: 1.2e8}
  - {P: 5.0 bar, A: 8.0e7, b: 0.3, Ea: 1.1e8}
  - {P: 50.0 bar, A: 3.0e8, b: 0.2, Ea: 1.0e8}
- equation: H + OH <=> H2O
  type: pressure-dependent-Arrhenius
  rate-constants:
  - {P: 1.0 bar, A: 1.0e10, b: 0.0, Ea: 2.0e7}
  - {P: 1.0 bar, A: -3.0e9, b: 0.0, Ea: 2.0e7}
  - {P: 10.0 bar, A: 4.0e10, b: -0.2, Ea: 1.0e7}
- equation: H2 + 0.5 O2 => H2O
  type: pressure-dependent-Arrhenius
  rate-constants:
  - {P: 0.2 bar, A: 1.0e7, b: 0.5, Ea: 1.0e8}
  - {P: 20.0 bar, A: 1.0e8, b: 0.5, Ea: 1.0e8}
- equation: 2 OH <=> H2O2
  type: pressure-dependent-Arrhenius
  rate-constants:
  - {P: 5.0 bar, A: 5.0e9, b: -0.3, Ea: 5.0e6}
"""

PLOG_ONLY_YAML = """
units: {length: m, quantity: kmol, activation-energy: J/kmol}
phases:
- name: plog-only
  thermo: ideal-gas
  elements: [H, O, N]
  species: [{h2o2.yaml/species: [H2, O2, H2O, N2]}]
  kinetics: gas
  reactions: [R]
  state: {T: 1200.0, P: 1 atm}
R:
- equation: 2 H2 + O2 <=> 2 H2O
  type: pressure-dependent-Arrhenius
  rate-constants:
  - {P: 1.0 bar, A: 1.0e9, b: 0.0, Ea: 8.0e7}
  - {P: 10.0 bar, A: 1.0e10, b: 0.0, Ea: 7.0e7}
"""


PLOG_ORDERS_YAML = """
units: {length: m, quantity: kmol, activation-energy: J/kmol}
phases:
- name: plog-orders
  thermo: ideal-gas
  elements: [H, O, N]
  species: [{h2o2.yaml/species: [H2, O2, H2O, H2O2, N2]}]
  kinetics: gas
  reactions: [R]
  state: {T: 1200.0, P: 1 atm}
R:
- equation: O2 + 1.5 H2 => 0.5 H2O2 + H2O
  type: pressure-dependent-Arrhenius
  orders: {H2O2: 1.0, O2: 1.0, H2: 0.0}
  negative-orders: true
  nonreactant-orders: true
  rate-constants:
  - {P: 0.1 bar, A: 1.0e5, b: 0.0, Ea: 5.0e7}
  - {P: 1.0 bar, A: 3.0e5, b: 0.1, Ea: 4.5e7}
  - {P: 10.0 bar, A: 1.0e6, b: 0.2, Ea: 4.0e7}
  - {P: 100.0 bar, A: 2.5e6, b: 0.2, Ea: 4.0e7}
- equation: 0.5 H2O2 + H2O => O2 + 1.5 H2
  type: pressure-dependent-Arrhenius
  orders: {H2O2: 1.5, H2O: 1.0, H2: -1.5, O2: 1.0}
  negative-orders: true
  nonreactant-orders: true
  rate-constants:
  - {P: 0.1 bar, A: 2.0e4, b: 0.0, Ea: 6.0e7}
  - {P: 1.0 bar, A: 6.0e4, b: 0.1, Ea: 5.5e7}
  - {P: 10.0 bar, A: 2.0e5, b: 0.2, Ea: 5.0e7}
  - {P: 100.0 bar, A: 5.0e5, b: 0.2, Ea: 5.0e7}
"""


def write_fixture(name, yml, Tmin, Tmax, states):
    gas = ct.Solution(yaml=yml)
    outdir = os.path.join(HERE, name)
    idx = write_native_tables(gas, outdir, Tmin, Tmax, mech_name=name)
    plog_idx = idx['plog']
    W = gas.molecular_weights
    lines = [
        f'# {name}: Cantera {ct.__version__}; ns nplog nstate; names; W; per state: T p / roi / wdot / gross / kf_plog / kb_plog',
        f'{gas.n_species} {len(plog_idx)} {len(states)}',
        ' '.join(gas.species_names),
        ' '.join(f'{w:.16e}' for w in W),
    ]
    for T, p, X in states:
        gas.TPX = T, p, X
        wd = W * gas.net_production_rates
        gr = W * (gas.creation_rates + gas.destruction_rates)
        kf_p = [gas.forward_rate_constants[ir] for ir in plog_idx]
        kb_p = [gas.reverse_rate_constants[ir] for ir in plog_idx]
        lines.append(f'{T:.4f} {p:.12e}')
        lines.append(' '.join(f'{v:.16e}' for v in gas.density * gas.Y))
        lines.append(' '.join(f'{v:.16e}' for v in wd))
        lines.append(' '.join(f'{v:.16e}' for v in gr))
        lines.append(' '.join(f'{v:.16e}' for v in kf_p))
        lines.append(' '.join(f'{v:.16e}' for v in kb_p))
    with open(os.path.join(outdir, 'reference.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'{name}: wrote {outdir} ({gas.n_species} sp, {gas.n_reactions} rxn, {len(plog_idx)} PLOG, {len(states)} states)')


def main():
    X1 = {'H2': 0.15, 'O2': 0.10, 'H': 1e-3, 'O': 5e-4, 'OH': 2e-3, 'H2O': 0.12, 'H2O2': 1e-4, 'N2': 0.6264}
    X2 = {'H2': 0.30, 'O2': 0.05, 'H': 5e-3, 'O': 2e-4, 'OH': 4e-3, 'H2O': 0.20, 'H2O2': 5e-5, 'N2': 0.44075}
    states_basic = [
        (1000.0, 0.01e5, X1),   # below min P of all reactions
        (1000.0, 0.10e5, X1),   # exact level
        (1100.0, 0.30e5, X2),   # between levels
        (1200.0, 1.00e5, X1),   # exact duplicate-P level (with negative A)
        (1250.0, 3.00e5, X2),   # between levels for multiple rxns
        (1300.0, 10.0e5, X1),   # exact level
        (1400.0, 15.0e5, X2),   # between 5 and 50 / 0.2 and 20, above 10
        (1500.0, 100.0e5, X1),  # above max P of all reactions
        (1234.5, 2.50e5, X1),   # fractional T (between 1 K rows)
    ]
    write_fixture('plog-basic', PLOG_BASIC_YAML, 1000, 1501, states_basic)

    X3 = {'H2': 0.20, 'O2': 0.10, 'H2O': 0.10, 'N2': 0.60}
    states_only = [
        (1000.0, 0.5e5, X3),
        (1100.0, 3.0e5, X3),
        (1200.0, 20.0e5, X3),
    ]
    write_fixture('plog-only', PLOG_ONLY_YAML, 1000, 1201, states_only)

    Xo_all = {'H2': 0.12, 'O2': 0.08, 'H2O': 0.18, 'H2O2': 0.02, 'N2': 0.60}
    Xo_zero_h2 = {'H2': 0.0, 'O2': 0.08, 'H2O': 0.18, 'H2O2': 0.02, 'N2': 0.72}  # H2 has order -1.5 in R2 and 0.0 in R1
    Xo_zero_h2o2 = {'H2': 0.12, 'O2': 0.08, 'H2O': 0.18, 'H2O2': 0.0, 'N2': 0.62}  # H2O2 non-reactant order 1.0 in R1
    states_orders = [
        (1000.0, 0.05e5, Xo_all),
        (1050.0, 3.00e5, Xo_all),
        (1100.0, 25.0e5, Xo_all),
        (1150.0, 200.0e5, Xo_all),
        (1100.0, 3.00e5, Xo_zero_h2),
        (1100.0, 3.00e5, Xo_zero_h2o2),
    ]
    write_fixture('plog-orders', PLOG_ORDERS_YAML, 1000, 1151, states_orders)


if __name__ == '__main__':
    main()
