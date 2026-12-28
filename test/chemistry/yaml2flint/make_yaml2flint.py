#!/usr/bin/env python3
"""Generate the fixture of test-yaml2flint from rates-mix/rates-mix.yaml: the input files (1100-1200 K) and the routine
with its Jacobian, both written by utils/yaml2flint.py, and the reference source terms of Cantera.

Run from the repository root:
  python3 test/chemistry/yaml2flint/make_yaml2flint.py
"""
import os
import subprocess
import sys

import cantera as ct

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
OUT = os.path.join(HERE, 'rates-mix')
YAML = os.path.join(OUT, 'rates-mix.yaml')
# all species present; pressures inside the ranges of the Chebyshev fits (0.1-10 atm), where Cantera and FLINT agree
X = {'H2': 0.15, 'O2': 0.10, 'H': 2e-3, 'O': 1e-3, 'OH': 3e-3, 'H2O': 0.12, 'H2O2': 5e-4, 'HO2': 1e-4, 'N2': 0.6234}
STATES = [(1100.0, 0.2e5), (1125.0, 1.0e5), (1150.0, 3.0e5), (1175.0, 9.5e5), (1199.0, 6.0e5)]


def main():
    subprocess.check_call([sys.executable, os.path.join(ROOT, 'utils', 'yaml2flint.py'), YAML, '-o', OUT, '--force',
                           '--Tmin', '1100', '--Tmax', '1200', '--no-transport',
                           '--source', os.path.join(HERE, 'ytf_rates_mix.f90'), '--jacobian'])
    gas = ct.Solution(YAML)
    W = gas.molecular_weights
    with open(os.path.join(OUT, 'reference.txt'), 'w') as f:
        f.write(f'# rates-mix: Cantera {ct.__version__}; number of states; per state: T p / roi / wdot / gross\n{len(STATES)}\n')
        for T, p in STATES:
            gas.TPX = T, p, X
            f.write(f'{T:.1f} {p:.12e}\n')
            for row in (gas.density * gas.Y, W * gas.net_production_rates, W * (gas.creation_rates + gas.destruction_rates)):
                f.write(' '.join(f'{v:.16e}' for v in row) + '\n')


if __name__ == '__main__':
    main()
