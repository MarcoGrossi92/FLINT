#!/usr/bin/env python3
"""Generate the synthetic ytf-mix fixture and compiled Fortran module for test-ytf.

Covers: Arrhenius (rev/irrev), three-body (efficiencies & specific collider),
falloff-Troe (default_efficiency != 1 & fractional stoich), falloff-Lindemann
(irreversible & specific collider), PLOG (duplicates, duplicate-P with negative A,
irreversible with explicit zero/negative/non-reactant orders), and tiny fractional
stoichiometry (0.001).

Run from the repository root:
  python3 test/chemistry/ytf/make_ytf.py
"""
import os
import subprocess
import sys
import cantera as ct

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, 'test', 'chemistry', 'plog'))
from make_plog import write_native_tables

YTF_MIX_YAML = """
units: {length: m, quantity: kmol, activation-energy: J/kmol}
phases:
- name: ytf-mix
  thermo: ideal-gas
  elements: [H, O, N]
  species: [{h2o2.yaml/species: [H2, O2, H, O, OH, H2O, H2O2, N2]}]
  kinetics: gas
  reactions: [R]
  state: {T: 1200.0, P: 1 atm}
R:
# 1. Reversible Arrhenius
- equation: H + O2 <=> O + OH
  rate-constant: {A: 3.52e13, b: -0.7, Ea: 7.1e7}
# 2. Irreversible Arrhenius (tested with poisoned kb_tab)
- equation: H2 + O => H + OH
  rate-constant: {A: 1.0e11, b: 0.0, Ea: 4.0e7}
# 3. Three-body with efficiencies (default 1.0)
- equation: H + H + M <=> H2 + M
  type: three-body
  rate-constant: {A: 1.0e12, b: -1.0, Ea: 0.0}
  efficiencies: {H2: 2.5, H2O: 12.0}
# 4. Three-body with specific collider (default 0.0)
- equation: H + OH + H2O <=> H2O + H2O
  type: three-body
  rate-constant: {A: 2.0e13, b: -1.5, Ea: 0.0}
  default-efficiency: 0.0
  efficiencies: {H2O: 1.0}
# 5. Falloff-Troe with default_efficiency != 1 and fractional stoich
- equation: 1.5 H2 + 0.75 O2 (+M) <=> 1.5 H2O (+M)
  type: falloff
  low-P-rate-constant: {A: 1.0e13, b: 0.0, Ea: 1.0e8}
  high-P-rate-constant: {A: 1.0e10, b: 0.0, Ea: 1.2e8}
  Troe: {A: 0.5, T3: 100.0, T1: 2000.0, T2: 5000.0}
  default-efficiency: 0.5
  efficiencies: {H2O: 4.0}
# 6. Falloff-Lindemann irreversible with specific collider
- equation: H2O2 (+N2) => 2 OH (+N2)
  type: falloff
  low-P-rate-constant: {A: 1.0e14, b: 0.0, Ea: 1.8e8}
  high-P-rate-constant: {A: 1.0e11, b: 0.0, Ea: 1.9e8}
  default-efficiency: 0.0
  efficiencies: {N2: 2.0}
# 7. PLOG duplicate 1
- equation: H2 + O2 <=> 2 OH
  type: pressure-dependent-Arrhenius
  duplicate: true
  rate-constants:
  - {P: 0.1 bar, A: 1.0e8, b: 0.2, Ea: 1.5e8}
  - {P: 10.0 bar, A: 2.0e9, b: 0.0, Ea: 1.3e8}
# 8. PLOG duplicate 2
- equation: H2 + O2 <=> 2 OH
  type: pressure-dependent-Arrhenius
  duplicate: true
  rate-constants:
  - {P: 0.5 bar, A: 2.0e7, b: 0.5, Ea: 1.2e8}
  - {P: 50.0 bar, A: 3.0e8, b: 0.2, Ea: 1.0e8}
# 9. PLOG with duplicate P and negative A (positive sum)
- equation: 2 OH <=> H2O2
  type: pressure-dependent-Arrhenius
  rate-constants:
  - {P: 1.0 bar, A: 1.0e10, b: 0.0, Ea: 1.0e7}
  - {P: 1.0 bar, A: -3.0e9, b: 0.0, Ea: 1.0e7}
  - {P: 10.0 bar, A: 4.0e10, b: -0.2, Ea: 5.0e6}
# 10. PLOG irreversible with explicit orders (0 override, non-reactant)
- equation: O2 + 1.5 H2 => 0.5 H2O2 + H2O
  type: pressure-dependent-Arrhenius
  orders: {H2O2: 1.0, O2: 1.0, H2: 0.0}
  negative-orders: true
  nonreactant-orders: true
  rate-constants:
  - {P: 0.1 bar, A: 1.0e5, b: 0.0, Ea: 5.0e7}
  - {P: 10.0 bar, A: 1.0e6, b: 0.2, Ea: 4.0e7}
# 11. PLOG irreversible with explicit orders (negative order on product)
- equation: 0.5 H2O2 + H2O => O2 + 1.5 H2
  type: pressure-dependent-Arrhenius
  orders: {H2O2: 1.5, H2O: 1.0, H2: -1.5, O2: 1.0}
  negative-orders: true
  nonreactant-orders: true
  rate-constants:
  - {P: 0.1 bar, A: 2.0e4, b: 0.0, Ea: 6.0e7}
  - {P: 10.0 bar, A: 2.0e5, b: 0.2, Ea: 5.0e7}
# 12. Tiny fractional stoichiometry (0.001)
- equation: 0.001 H2 + 0.0005 O2 => 0.001 H2O
  rate-constant: {A: 1.0e6, b: 0.0, Ea: 2.0e7}
"""


def main():
    outdir = os.path.join(HERE, 'ytf-mix')
    os.makedirs(outdir, exist_ok=True)
    yaml_path = os.path.join(outdir, 'ytf-mix.yaml')
    with open(yaml_path, 'w') as f:
        f.write(YTF_MIX_YAML.lstrip())

    gas = ct.Solution(yaml_path)
    write_native_tables(gas, outdir, 1100, 1201, mech_name='ytf-mix', include_thermo=True)

    # Generate the Fortran modules
    f90_path = os.path.join(HERE, 'ytf_mix.f90')
    subprocess.check_call([
        sys.executable, os.path.join(ROOT, 'utils', 'yaml2flint.py'),
        yaml_path, '--no-input', '--source', f90_path, '--routine-name', 'ytf_mix', '--jacobian', '--force',
    ])
    coria_yaml = os.path.join(ROOT, 'database', 'CORIA', 'coria.yaml')
    coria_f90 = os.path.join(HERE, 'coria_ytf.f90')
    subprocess.check_call([
        sys.executable, os.path.join(ROOT, 'utils', 'yaml2flint.py'),
        coria_yaml, '--no-input', '--source', coria_f90, '--routine-name', 'coria_ytf', '--jacobian', '--force',
    ])

    X1 = {'H2': 0.15, 'O2': 0.10, 'H': 2e-3, 'O': 1e-3, 'OH': 3e-3, 'H2O': 0.12, 'H2O2': 5e-4, 'N2': 0.6235}
    X_noh2 = {'H2': 0.0, 'O2': 0.10, 'H': 2e-3, 'O': 1e-3, 'OH': 3e-3, 'H2O': 0.12, 'H2O2': 5e-4, 'N2': 0.7735}
    X_noh2o2 = {'H2': 0.15, 'O2': 0.10, 'H': 2e-3, 'O': 1e-3, 'OH': 3e-3, 'H2O': 0.12, 'H2O2': 0.0, 'N2': 0.6240}
    states = [
        (1100.0, 0.05e5, X1),
        (1100.0, 1.00e5, X1),
        (1150.0, 3.00e5, X1),
        (1200.0, 20.0e5, X1),
        (1200.0, 100.0e5, X1),
        (1150.0, 3.00e5, X_noh2),
        (1150.0, 3.00e5, X_noh2o2),
    ]
    W = gas.molecular_weights
    lines = [
        f'# ytf-mix: Cantera {ct.__version__}; ns nstate; names; W; per state: T p / roi / wdot / gross',
        f'{gas.n_species} {len(states)}',
        ' '.join(gas.species_names),
        ' '.join(f'{w:.16e}' for w in W),
    ]
    for T, p, X in states:
        gas.TPX = T, p, X
        wd = W * gas.net_production_rates
        gr = W * (gas.creation_rates + gas.destruction_rates)
        lines.append(f'{T:.4f} {p:.12e}')
        lines.append(' '.join(f'{v:.16e}' for v in gas.density * gas.Y))
        lines.append(' '.join(f'{v:.16e}' for v in wd))
        lines.append(' '.join(f'{v:.16e}' for v in gr))
    with open(os.path.join(outdir, 'reference.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f'ytf-mix: wrote {outdir} and {f90_path} ({gas.n_species} sp, {gas.n_reactions} rxn, {len(states)} states)')


if __name__ == '__main__':
    main()
