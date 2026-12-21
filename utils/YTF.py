#!/usr/bin/env python3
"""Generate a compiled FLINT chemistry subroutine from a Cantera YAML mechanism.

Supports:
  - Arrhenius and three-body-Arrhenius
  - falloff-Troe and falloff-Lindemann (honoring third_body.default_efficiency)
  - pressure-dependent-Arrhenius (PLOG) via f_k_plog and ideal-gas pressure
  - Explicit forward reaction orders (including negative, zero-override, and
    non-reactant orders) via FLINT_Lib_Chemistry_data::pow_order (Cantera 3.x
    convention: zero concentration with negative order gives zero rate)
  - Exact double-precision fractional stoichiometric coefficients
  - Irreversibility read from reaction.reversible (no reverse term emitted)
  - Duplicate reactions (each reaction keeps its own index and contribution)

Usage:
  python3 utils/YTF.py <mech>                        # reads <mech>.yaml, writes <mech>.f90
  python3 utils/YTF.py path/to/mech.yaml -o out.f90 --name my_mech
"""
# Original prototype: m.fabiani, 05/05/2025
# FLINT workspace adaptation (Lindemann/Troe, CLI): m.grossi, summer 2025

import argparse
import os
import re
import sys
import cantera as ct

CHUNK_SIZE = 6  # reaction terms per omegadot accumulation statement


def freal(val: float) -> str:
    """Format a Python float as a full-precision Fortran real(8) literal."""
    s = f'{float(val):.17g}'
    if 'e' in s or 'E' in s:
        return s.replace('E', 'd').replace('e', 'd')
    if '.' not in s:
        s += '.0'
    return s + 'd0'


def order_factor(var: str, exp: float):
    """Return a Fortran expression for var**exp, or None when exp == 0."""
    if exp == 0.0:
        return None
    n = round(exp)
    if exp > 0.0 and abs(exp - n) == 0.0 and 1 <= n <= 3:
        if n == 1:
            return var
        return '*'.join([var] * n)
    return f'pow_order({var},{freal(exp)})'


def format_third_body(tb, sp_index, ns_r: int) -> str:
    """Build a compact Fortran expression for the third-body concentration M."""
    def_eff = float(tb.default_efficiency)
    effs = {sp: float(v) for sp, v in tb.efficiencies.items() if sp in sp_index}
    terms = []
    if def_eff == 0.0:
        for sp in sorted(effs, key=lambda s: sp_index[s]):
            eff = effs[sp]
            if eff == 0.0:
                continue
            slot = sp_index[sp]
            if eff == 1.0:
                terms.append(f'coi({slot})')
            else:
                terms.append(f'coi({slot})*{freal(eff)}')
        return 'M=' + ('+'.join(terms) if terms else '0.0d0')

    if def_eff == 1.0:
        base = f'sum(coi(1:{ns_r}))'
    else:
        base = f'{freal(def_eff)}*sum(coi(1:{ns_r}))'
    parts = [base]
    for sp in sorted(effs, key=lambda s: sp_index[s]):
        delta = effs[sp] - def_eff
        if delta == 0.0:
            continue
        slot = sp_index[sp]
        if delta == 1.0:
            parts.append(f'+coi({slot})')
        elif delta == -1.0:
            parts.append(f'-coi({slot})')
        elif delta > 0.0:
            parts.append(f'+coi({slot})*{freal(delta)}')
        else:
            parts.append(f'-coi({slot})*{freal(-delta)}')
    return 'M=' + ''.join(parts)


def generate(infilename: str, outfilename: str, mechname: str) -> None:
    if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', mechname):
        raise ValueError(
            f'Invalid Fortran identifier {mechname!r} for module/subroutine name; '
            'pass --name with letters, digits, and underscores only.'
        )

    gas = ct.Solution(infilename)
    species = list(gas.species_names)
    ns_r = len(species)
    sp_index = {s: i + 1 for i, s in enumerate(species)}
    all_reactions = list(gas.reactions())
    nr = len(all_reactions)

    has_tb = any(
        r.reaction_type in ('three-body-Arrhenius', 'falloff-Troe', 'falloff-Lindemann')
        for r in all_reactions
    )
    has_k2 = any(
        r.reaction_type in ('falloff-Troe', 'falloff-Lindemann', 'pressure-dependent-Arrhenius')
        for r in all_reactions
    )
    has_plog = any(r.reaction_type == 'pressure-dependent-Arrhenius' for r in all_reactions)
    has_rev = any(r.reversible for r in all_reactions)

    with open(outfilename, 'w') as f:
        f.write(f'module {mechname}_mod\n')
        f.write('implicit none\n')
        f.write('contains\n')
        f.write(f'subroutine {mechname}(roi,temp,omegadot)\n')
        f.write('use FLINT_Lib_Thermodynamic\n')
        f.write('use FLINT_Lib_Chemistry_data\n')
        if has_k2:
            f.write('use FLINT_Lib_Chemistry_falloff\n')
        f.write('implicit none\n')
        f.write('real(8), intent(inout) :: roi(ns)\n')
        f.write('real(8), intent(in)    :: temp\n')
        f.write('real(8), intent(out)   :: omegadot(ns)\n\n')
        f.write('real(8) :: coi(ns), Tdiff\n')
        if has_tb:
            f.write('real(8) :: M !< Third body\n')
        if has_plog:
            f.write('real(8) :: pres, lnp !< Ideal-gas pressure [Pa] and ln(p) for PLOG\n')
        f.write('integer :: is, T_i, Tint(2)\n')
        if nr > 0:
            f.write(f'real(8) :: prodf(1:{nr})\n')
        if has_rev:
            f.write(f'real(8) :: prodb(1:{nr})\n')
        if has_k2:
            f.write('real(8) :: k(2) !< Pressure-dependent rate coefficients\n')
        f.write('\n')
        f.write('! Define the whole INTENT(OUT) block first: an INTENT(OUT) dummy is undefined on\n')
        f.write('! entry, so species after this routine\'s own slots (allowed by the mechanism\n')
        f.write('! contract: they are inert) would otherwise receive whatever the caller passed.\n')
        f.write('omegadot = 0.0d0\n\n')

        f.write('do is = 1, ns\n')
        f.write('  coi(is) = roi(is)/Wm_tab(is) ! kmol/m^3\n')
        f.write('enddo\n')
        f.write('T_i = int(temp)\n')
        f.write('Tdiff = temp - T_i\n')
        f.write('Tint(1) = T_i\n')
        f.write('Tint(2) = T_i + 1\n')
        if has_plog:
            f.write('pres = sum(coi(1:ns))*Runiv*temp\n')
            f.write('if (pres > 0.0d0) then\n')
            f.write('  lnp = log(pres)\n')
            f.write('else\n')
            f.write('  lnp = -huge(1.0d0)\n')
            f.write('endif\n')

        ir_arrh = 0
        ir_troe = 0
        ir_lind = 0
        ir_plog = 0
        sp_terms = [[] for _ in range(ns_r)]  # (dnu, ir1, reversible)

        for ir, R in enumerate(all_reactions):
            ir1 = ir + 1
            rt = R.reaction_type
            f.write(f'! reac n. {ir1}: {R.equation}\n')

            if rt in ('falloff-Troe', 'falloff-Lindemann') and R.orders:
                raise ValueError(
                    f'Reaction {ir1} ({R.equation}): explicit reaction orders are not supported on {rt}'
                )

            if rt in ('Arrhenius', 'three-body-Arrhenius'):
                ir_arrh += 1
                if rt == 'three-body-Arrhenius':
                    f.write(format_third_body(R.third_body, sp_index, ns_r) + '\n')
                fwd_head = f'f_kf({ir_arrh},Tint,Tdiff)'
                rev_head = f'f_kb({ir_arrh},Tint,Tdiff)'
            elif rt == 'falloff-Troe':
                ir_troe += 1
                f.write(format_third_body(R.third_body, sp_index, ns_r) + '\n')
                f.write(f'k = f_k_troe({ir_troe},Tint,Tdiff,M)\n')
                fwd_head = 'k(1)'
                rev_head = 'k(2)'
            elif rt == 'falloff-Lindemann':
                ir_lind += 1
                f.write(format_third_body(R.third_body, sp_index, ns_r) + '\n')
                f.write(f'k = f_k_lindemann({ir_lind},Tint,Tdiff,M)\n')
                fwd_head = 'k(1)'
                rev_head = 'k(2)'
            elif rt == 'pressure-dependent-Arrhenius':
                ir_plog += 1
                f.write(f'k = f_k_plog({ir_plog},Tint,Tdiff,lnp)\n')
                fwd_head = 'k(1)'
                rev_head = 'k(2)'
            else:
                raise ValueError(f'Reaction {ir1} ({R.equation}): unsupported reaction type {rt!r}')

            # Forward concentration factors (reactants overridden by explicit orders)
            fwd_orders = {sp: float(nu) for sp, nu in R.reactants.items()}
            if R.orders:
                for sp, o in R.orders.items():
                    fwd_orders[sp] = float(o)
            fwd_factors = []
            for sp in sorted(fwd_orders, key=lambda s: sp_index[s]):
                fac = order_factor(f'coi({sp_index[sp]})', fwd_orders[sp])
                if fac is not None:
                    fwd_factors.append(f'({fac})')
            s_fwd = f'prodf({ir1})=' + fwd_head
            if fwd_factors:
                s_fwd += '*' + '*'.join(fwd_factors)
            if rt == 'three-body-Arrhenius':
                s_fwd += '*M'
            f.write(s_fwd + '\n')

            if R.reversible:
                rev_factors = []
                for sp in sorted(R.products, key=lambda s: sp_index[s]):
                    fac = order_factor(f'coi({sp_index[sp]})', float(R.products[sp]))
                    if fac is not None:
                        rev_factors.append(f'({fac})')
                s_rev = f'prodb({ir1})=' + rev_head
                if rev_factors:
                    s_rev += '*' + '*'.join(rev_factors)
                if rt == 'three-body-Arrhenius':
                    s_rev += '*M'
                f.write(s_rev + '\n')

            # Net stoichiometric contributions
            involved = set(R.reactants.keys()) | set(R.products.keys())
            for sp in involved:
                dnu = float(R.products.get(sp, 0.0)) - float(R.reactants.get(sp, 0.0))
                if dnu != 0.0:
                    sp_terms[sp_index[sp] - 1].append((dnu, ir1, R.reversible))

        f.write('! species source terms\n')
        for idx, terms in enumerate(sp_terms):
            isp = idx + 1
            if not terms:
                continue
            for start in range(0, len(terms), CHUNK_SIZE):
                chunk = terms[start:start + CHUNK_SIZE]
                pieces = []
                for dnu, ir1, rev in chunk:
                    rate_expr = f'(prodf({ir1})-prodb({ir1}))' if rev else f'prodf({ir1})'
                    if dnu == 1.0:
                        pieces.append(f'+{rate_expr}')
                    elif dnu == -1.0:
                        pieces.append(f'-{rate_expr}')
                    elif dnu > 0.0:
                        pieces.append(f'+{freal(dnu)}*{rate_expr}')
                    else:
                        pieces.append(f'-{freal(-dnu)}*{rate_expr}')
                f.write(f'omegadot({isp})=omegadot({isp})' + ''.join(pieces) + '\n')
            f.write(f'omegadot({isp})=Wm_tab({isp})*omegadot({isp})\n')

        f.write(f'end subroutine {mechname}\n')
        f.write(f'end module {mechname}_mod\n')


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description='Generate a FLINT Fortran chemistry module from Cantera YAML.')
    parser.add_argument('mech', help='Mechanism base name (<mech>.yaml -> <mech>.f90) or path to a .yaml file')
    parser.add_argument('-o', '--output', default=None, help='Output Fortran file path (default: <mech>.f90)')
    parser.add_argument('--name', default=None, help='Fortran subroutine/module base name (default: stem of <mech>)')
    args = parser.parse_args(argv)

    if args.mech.endswith(('.yaml', '.yml')):
        infilename = args.mech
        stem = os.path.splitext(os.path.basename(args.mech))[0]
        default_out = os.path.splitext(args.mech)[0] + '.f90'
    else:
        infilename = args.mech + '.yaml'
        stem = os.path.basename(args.mech)
        default_out = args.mech + '.f90'

    outfilename = args.output if args.output is not None else default_out
    mechname = args.name if args.name is not None else stem

    generate(infilename, outfilename, mechname)
    print(f'YTF: wrote {outfilename} (module {mechname}_mod, subroutine {mechname})')
    return 0


if __name__ == '__main__':
    sys.exit(main())