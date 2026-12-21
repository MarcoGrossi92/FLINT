#!/usr/bin/env python3
"""Generate a compiled FLINT chemistry subroutine (and optional analytical Jacobian)
from a Cantera YAML mechanism.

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
  - Optional exact analytical Jacobian (--jacobian) matching chemjac_if in
    FLINT_Lib_Chemistry_wdot (exact derivatives of the generated source routine)

Usage:
  python3 utils/YTF.py <mech>                        # reads <mech>.yaml, writes <mech>.f90
  python3 utils/YTF.py path/to/mech.yaml -o out.f90 --name my_mech --jacobian
"""
# Original prototype: m.fabiani, 05/05/2025
# FLINT workspace adaptation (Lindemann/Troe, CLI): m.grossi, summer 2025

import argparse
import os
import re
import sys
import cantera as ct

CHUNK_SIZE = 6       # reaction terms per omegadot accumulation statement
JAC_BLOCK_SIZE = 200 # reactions per private block helper in large Jacobians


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


def factor_val_deriv(var: str, exp: float):
    """Return (val_expr, deriv_expr, is_cheap) for var**exp, or None if exp == 0."""
    if exp == 0.0:
        return None
    n = round(exp)
    if exp > 0.0 and abs(exp - n) == 0.0 and 1 <= n <= 3:
        if n == 1:
            return var, '1.0d0', True
        if n == 2:
            return f'{var}*{var}', f'2.0d0*{var}', True
        return f'{var}*{var}*{var}', f'3.0d0*{var}*{var}', True
    e = freal(exp)
    return f'pow_order({var},{e})', f'dpow_order({var},{e})', False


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


def _scale_signed(coeff: float, expr: str) -> str:
    """Return '+expr', '-expr', '+c*expr', or '-c*expr' for non-zero coeff."""
    if coeff == 1.0:
        return f'+{expr}'
    if coeff == -1.0:
        return f'-{expr}'
    if coeff > 0.0:
        return f'+{freal(coeff)}*{expr}'
    return f'-{freal(-coeff)}*{expr}'


def _mul_expr(a: str, b: str) -> str:
    if a == '1.0d0':
        return b
    if b == '1.0d0':
        return a
    a_s = f'({a})' if ('+' in a or '-' in a) else a
    b_s = f'({b})' if ('+' in b or '-' in b) else b
    return f'{a_s}*{b_s}'


def _emit_product_and_derivs(factors, prefix: str, lines: list, meta: dict):
    """Emit Fortran code for a concentration product P and its partial derivatives.

    factors: sorted list of (slot, exp) with exp != 0.0.
    Returns (P_expr, [(slot, dP_expr), ...]).
    """
    m = len(factors)
    if m == 0:
        return '1.0d0', []
    parsed = [(slot, *factor_val_deriv(f'coi({slot})', exp)) for slot, exp in factors]
    if m == 1:
        slot, ve, de, cheap = parsed[0]
        if cheap:
            return ve, [(slot, de)]
        pvar = f'{prefix}p'
        meta['vars'].add(pvar)
        lines.append(f'{pvar} = {ve}')
        return pvar, [(slot, de)]
    if m == 2 and parsed[0][3] and parsed[1][3]:
        (s1, v1, d1, _), (s2, v2, d2, _) = parsed
        pvar = f'{prefix}p'
        meta['vars'].add(pvar)
        lines.append(f'{pvar} = ({v1})*({v2})')
        return pvar, [(s1, _mul_expr(d1, v2)), (s2, _mul_expr(v1, d2))]
    # General case (m >= 2 with pow_order, or m >= 3): store each factor once in fv(1:m)
    meta['max_fv'] = max(meta['max_fv'], m)
    pvar = f'{prefix}p'
    meta['vars'].add(pvar)
    for k, (_, ve, _, _) in enumerate(parsed, 1):
        lines.append(f'fv({k}) = {ve}')
    lines.append(f'{pvar} = ' + '*'.join(f'fv({k})' for k in range(1, m + 1)))
    derivs = []
    for k, (slot, _, de, _) in enumerate(parsed, 1):
        others = [f'fv({l})' for l in range(1, m + 1) if l != k]
        prod_others = '*'.join(others)
        derivs.append((slot, _mul_expr(de, prod_others)))
    return pvar, derivs


def _build_jac_block(rxn_entries, sp_index, ns_r: int):
    """Build lines and metadata for a slice of reactions in the analytical Jacobian.

    rxn_entries: list of (ir1, R, tab_idx) where tab_idx is the per-type 1-based index.
    Returns (lines, meta) where meta tracks used local variables and flags.
    """
    lines = []
    meta = {
        'vars': set(),
        'max_fv': 0,
        'uses_k2': False,
        'uses_dk_M': False,
        'uses_dk_lnp': False,
        'uses_dk_T': False,
        'uses_row_tb': False,
        'uses_plog': False,
        'uses_M': False,
        'uses_T_i': False,
        'uses_Tint': False,
        'uses_Tdiff': False,
    }

    for ir1, R, tab_idx in rxn_entries:
        rt = R.reaction_type
        involved = sorted(set(R.reactants.keys()) | set(R.products.keys()), key=lambda s: sp_index[s])
        stoich = []
        for sp in involved:
            dnu = float(R.products.get(sp, 0.0)) - float(R.reactants.get(sp, 0.0))
            if dnu != 0.0:
                stoich.append((sp_index[sp], dnu))
        if not stoich:
            continue

        lines.append(f'! reac n. {ir1}: {R.equation}')

        # Forward concentration factors (reactants overridden by explicit orders)
        fwd_orders = {sp: float(nu) for sp, nu in R.reactants.items()}
        if R.orders:
            for sp, o in R.orders.items():
                fwd_orders[sp] = float(o)
        fwd_factors = [(sp_index[sp], fwd_orders[sp])
                       for sp in sorted(fwd_orders, key=lambda s: sp_index[s])
                       if fwd_orders[sp] != 0.0]
        pf_expr, dpf = _emit_product_and_derivs(fwd_factors, 'f', lines, meta)

        pb_expr, dpb = '0.0d0', []
        if R.reversible:
            rev_factors = [(sp_index[sp], float(R.products[sp]))
                           for sp in sorted(R.products, key=lambda s: sp_index[s])
                           if float(R.products[sp]) != 0.0]
            pb_expr, dpb = _emit_product_and_derivs(rev_factors, 'b', lines, meta)

        # Third-body / falloff / PLOG rate evaluation + derivatives
        col_terms = {}  # slot -> list of signed Fortran terms for dq / d coi(slot)
        dq_T_expr = None
        dq_M_var = None
        tb_def_eff = 0.0
        tb_deltas = []  # (slot, delta)

        if rt in ('three-body-Arrhenius', 'falloff-Troe', 'falloff-Lindemann'):
            meta['uses_M'] = True
            lines.append(format_third_body(R.third_body, sp_index, ns_r))
            tb_def_eff = float(R.third_body.default_efficiency)
            effs = {sp: float(v) for sp, v in R.third_body.efficiencies.items() if sp in sp_index}
            if tb_def_eff == 0.0:
                for sp in sorted(effs, key=lambda s: sp_index[s]):
                    if effs[sp] != 0.0:
                        tb_deltas.append((sp_index[sp], effs[sp]))
            else:
                for sp in sorted(effs, key=lambda s: sp_index[s]):
                    delta = effs[sp] - tb_def_eff
                    if delta != 0.0:
                        tb_deltas.append((sp_index[sp], delta))

        if rt in ('Arrhenius', 'three-body-Arrhenius'):
            meta['uses_T_i'] = True
            meta['uses_Tdiff'] = True
            meta['vars'].update(['kf', 'dkf_T'])
            lines.append(f'dkf_T = kf_tab(T_i+1,{tab_idx}) - kf_tab(T_i,{tab_idx})')
            lines.append(f'kf = kf_tab(T_i,{tab_idx}) + Tdiff*dkf_T')
            if R.reversible:
                meta['vars'].update(['kb', 'dkb_T'])
                lines.append(f'dkb_T = kb_tab(T_i+1,{tab_idx}) - kb_tab(T_i,{tab_idx})')
                lines.append(f'kb = kb_tab(T_i,{tab_idx}) + Tdiff*dkb_T')

            if rt == 'Arrhenius':
                kf_eff, kb_eff = 'kf', 'kb'
                if R.reversible:
                    dq_T_expr = f'{_mul_expr("dkf_T", pf_expr)} - {_mul_expr("dkb_T", pb_expr)}'
                else:
                    dq_T_expr = _mul_expr('dkf_T', pf_expr)
            else:
                meta['vars'].update(['kfM', 'dq_M'])
                lines.append('kfM = kf*M')
                kf_eff = 'kfM'
                if R.reversible:
                    meta['vars'].add('kbM')
                    lines.append('kbM = kb*M')
                    kb_eff = 'kbM'
                    lines.append(f'dq_M = {_mul_expr("kf", pf_expr)} - {_mul_expr("kb", pb_expr)}')
                    dq_T_expr = f'({_mul_expr("dkf_T", pf_expr)} - {_mul_expr("dkb_T", pb_expr)})*M'
                else:
                    kb_eff = '0.0d0'
                    lines.append(f'dq_M = {_mul_expr("kf", pf_expr)}')
                    dq_T_expr = f'{_mul_expr("dkf_T", pf_expr)}*M'
                dq_M_var = 'dq_M'

        elif rt in ('falloff-Troe', 'falloff-Lindemann'):
            meta['uses_Tint'] = True
            meta['uses_Tdiff'] = True
            meta['uses_k2'] = True
            meta['uses_dk_M'] = True
            meta['uses_dk_T'] = True
            meta['vars'].add('dq_M')
            fn = 'f_k_troe_deriv' if rt == 'falloff-Troe' else 'f_k_lindemann_deriv'
            lines.append(f'call {fn}({tab_idx},Tint,Tdiff,M,k,dk_M,dk_T)')
            kf_eff, kb_eff = 'k(1)', 'k(2)'
            if R.reversible:
                lines.append(f'dq_M = {_mul_expr("dk_M(1)", pf_expr)} - {_mul_expr("dk_M(2)", pb_expr)}')
                dq_T_expr = f'{_mul_expr("dk_T(1)", pf_expr)} - {_mul_expr("dk_T(2)", pb_expr)}'
            else:
                lines.append(f'dq_M = {_mul_expr("dk_M(1)", pf_expr)}')
                dq_T_expr = _mul_expr('dk_T(1)', pf_expr)
            dq_M_var = 'dq_M'

        elif rt == 'pressure-dependent-Arrhenius':
            meta['uses_Tint'] = True
            meta['uses_Tdiff'] = True
            meta['uses_k2'] = True
            meta['uses_dk_lnp'] = True
            meta['uses_dk_T'] = True
            meta['uses_plog'] = True
            lines.append(f'call f_k_plog_deriv({tab_idx},Tint,Tdiff,temp,lnp,k,dk_lnp,dk_T)')
            kf_eff, kb_eff = 'k(1)', 'k(2)'
            meta['vars'].add('tmp')
            if R.reversible:
                lines.append(f'tmp = ({_mul_expr("dk_lnp(1)", pf_expr)} - {_mul_expr("dk_lnp(2)", pb_expr)})*inv_ctot')
                dq_T_expr = f'{_mul_expr("dk_T(1)", pf_expr)} - {_mul_expr("dk_T(2)", pb_expr)}'
            else:
                lines.append(f'tmp = ({_mul_expr("dk_lnp(1)", pf_expr)})*inv_ctot')
                dq_T_expr = _mul_expr('dk_T(1)', pf_expr)
            for isp, dnu in stoich:
                lines.append(f'row_plog({isp}) = row_plog({isp}){_scale_signed(dnu, "tmp")}')

        # Uniform third-body contribution across 1:ns_r (when default_efficiency != 0)
        if dq_M_var is not None and tb_def_eff != 0.0:
            meta['uses_row_tb'] = True
            if tb_def_eff == 1.0:
                uvar = dq_M_var
            else:
                meta['vars'].add('tmp')
                lines.append(f'tmp = {freal(tb_def_eff)}*{dq_M_var}')
                uvar = 'tmp'
            for isp, dnu in stoich:
                lines.append(f'row_tb({isp}) = row_tb({isp}){_scale_signed(dnu, uvar)}')

        # Sparse column derivatives: combine forward, reverse, and third-body delta terms per species
        for slot, de in dpf:
            col_terms.setdefault(slot, []).append('+' + _mul_expr(kf_eff, de))
        for slot, de in dpb:
            col_terms.setdefault(slot, []).append('-' + _mul_expr(kb_eff, de))
        if dq_M_var is not None:
            for slot, delta in tb_deltas:
                col_terms.setdefault(slot, []).append(_scale_signed(delta, dq_M_var))

        for slot in sorted(col_terms):
            rhs = ''.join(col_terms[slot])
            if rhs.startswith('+'):
                rhs = rhs[1:]
            meta['vars'].add('tmp')
            lines.append(f'tmp = {rhs}')
            for isp, dnu in stoich:
                lines.append(f'dwdr({isp},{slot}) = dwdr({isp},{slot}){_scale_signed(dnu, "tmp")}')

        # Temperature derivative contribution
        meta['vars'].add('dq_T')
        lines.append(f'dq_T = {dq_T_expr}')
        for isp, dnu in stoich:
            lines.append(f'dwdT({isp}) = dwdT({isp}){_scale_signed(dnu, "dq_T")}')

    return lines, meta


def _write_block_decls(f, meta: dict, is_helper: bool) -> None:
    """Write local declarations for either the inline Jacobian body or a block helper."""
    scalars = sorted(meta['vars'])
    if scalars:
        f.write('real(8) :: ' + ', '.join(scalars) + '\n')
    if meta['max_fv'] > 0:
        f.write(f'real(8) :: fv({meta["max_fv"]})\n')
    if meta['uses_M']:
        f.write('real(8) :: M\n')
    if meta['uses_k2']:
        f.write('real(8) :: k(2)\n')
    if meta['uses_dk_M']:
        f.write('real(8) :: dk_M(2)\n')
    if meta['uses_dk_lnp']:
        f.write('real(8) :: dk_lnp(2)\n')
    if meta['uses_dk_T']:
        f.write('real(8) :: dk_T(2)\n')
    if is_helper and meta['uses_T_i']:
        f.write('integer :: T_i\n')


def _write_jacobian(f, mechname: str, all_reactions, sp_index, ns_r: int, has_k2: bool, has_plog: bool) -> None:
    """Write subroutine <mechname>_jac (and private block helpers for large mechanisms)."""
    # Build (ir1, R, per-type index) for every reaction
    ir_arrh = ir_troe = ir_lind = ir_plog = 0
    entries = []
    for ir, R in enumerate(all_reactions):
        ir1 = ir + 1
        rt = R.reaction_type
        if rt in ('Arrhenius', 'three-body-Arrhenius'):
            ir_arrh += 1
            entries.append((ir1, R, ir_arrh))
        elif rt == 'falloff-Troe':
            ir_troe += 1
            entries.append((ir1, R, ir_troe))
        elif rt == 'falloff-Lindemann':
            ir_lind += 1
            entries.append((ir1, R, ir_lind))
        elif rt == 'pressure-dependent-Arrhenius':
            ir_plog += 1
            entries.append((ir1, R, ir_plog))

    nr = len(entries)
    use_blocks = nr > JAC_BLOCK_SIZE

    if use_blocks:
        blocks = []
        for idx, start in enumerate(range(0, nr, JAC_BLOCK_SIZE), 1):
            blines, bmeta = _build_jac_block(entries[start:start + JAC_BLOCK_SIZE], sp_index, ns_r)
            if blines:
                blocks.append((idx, blines, bmeta))
        has_tb_uniform = any(bmeta['uses_row_tb'] for _, _, bmeta in blocks)
        need_Tint = any(bmeta['uses_Tint'] for _, _, bmeta in blocks)
        need_T_i = any(bmeta['uses_T_i'] for _, _, bmeta in blocks) or need_Tint
        need_Tdiff = any(bmeta['uses_Tdiff'] for _, _, bmeta in blocks)
    else:
        inline_lines, inline_meta = _build_jac_block(entries, sp_index, ns_r)
        blocks = []
        has_tb_uniform = inline_meta['uses_row_tb']
        need_Tint = inline_meta['uses_Tint']
        need_T_i = inline_meta['uses_T_i'] or need_Tint
        need_Tdiff = inline_meta['uses_Tdiff']

    f.write('\n')
    f.write(f'subroutine {mechname}_jac(roi,temp,dwdr,dwdT)\n')
    f.write('use FLINT_Lib_Thermodynamic\n')
    f.write('use FLINT_Lib_Chemistry_data\n')
    if has_k2 and not use_blocks:
        f.write('use FLINT_Lib_Chemistry_falloff\n')
    f.write('implicit none\n')
    f.write('real(8), intent(in)  :: roi(ns), temp\n')
    f.write('real(8), intent(out) :: dwdr(ns,ns)\n')
    f.write('real(8), intent(out) :: dwdT(ns)\n\n')
    f.write('real(8) :: coi(ns), inv_wm\n')
    if need_Tdiff:
        f.write('real(8) :: Tdiff\n')
    if has_tb_uniform:
        f.write(f'real(8) :: row_tb(1:{ns_r})\n')
    if has_plog:
        f.write(f'real(8) :: ctot, pres, lnp, inv_ctot, row_plog(1:{ns_r})\n')
    idx_vars = ['is', 'i', 'j']
    if need_T_i:
        idx_vars.append('T_i')
    if need_Tint:
        idx_vars.append('Tint(2)')
    f.write('integer :: ' + ', '.join(idx_vars) + '\n')
    if not use_blocks:
        _write_block_decls(f, inline_meta, is_helper=False)
    f.write('\n')
    f.write('dwdr = 0.0d0\n')
    f.write('dwdT = 0.0d0\n')
    if has_tb_uniform:
        f.write('row_tb = 0.0d0\n')
    if has_plog:
        f.write('row_plog = 0.0d0\n')
    f.write('do is = 1, ns\n')
    f.write('  coi(is) = roi(is)/Wm_tab(is)\n')
    f.write('enddo\n')
    if need_T_i:
        f.write('T_i = int(temp)\n')
    if need_Tdiff:
        f.write('Tdiff = temp - T_i\n')
    if need_Tint:
        f.write('Tint(1) = T_i\n')
        f.write('Tint(2) = T_i + 1\n')
    if has_plog:
        f.write('ctot = sum(coi(1:ns))\n')
        f.write('pres = ctot*Runiv*temp\n')
        f.write('if (pres > 0.0d0) then\n')
        f.write('  lnp = log(pres)\n')
        f.write('  inv_ctot = 1.0d0 / ctot\n')
        f.write('else\n')
        f.write('  lnp = -huge(1.0d0)\n')
        f.write('  inv_ctot = 0.0d0\n')
        f.write('endif\n')

    if use_blocks:
        for bidx, _, bmeta in blocks:
            args = ['coi']
            if bmeta['uses_Tint'] or bmeta['uses_T_i']:
                args.append('Tint' if bmeta['uses_Tint'] else 'T_i')
            if bmeta['uses_Tdiff']:
                args.append('Tdiff')
            if bmeta['uses_plog']:
                args.extend(['temp', 'lnp', 'inv_ctot', 'row_plog'])
            if bmeta['uses_row_tb']:
                args.append('row_tb')
            args.extend(['dwdr', 'dwdT'])
            f.write(f'call {mechname}_jac_b{bidx}(' + ','.join(args) + ')\n')
    else:
        for ln in inline_lines:
            f.write(ln + '\n')

    # Add uniform third-body / PLOG row contributions and convert d(wdot_molar)/d(coi) -> d(omegadot)/d(roi)
    f.write('! Apply uniform third-body / PLOG contributions and molecular-weight scaling\n')
    uniform_terms = []
    if has_tb_uniform:
        uniform_terms.append('row_tb(i)')
    if has_plog:
        uniform_terms.append('row_plog(i)')
    uni_suffix = (' + ' + ' + '.join(uniform_terms)) if uniform_terms else ''
    f.write(f'do j = 1, {ns_r}\n')
    f.write('  inv_wm = 1.0d0 / Wm_tab(j)\n')
    f.write(f'  do i = 1, {ns_r}\n')
    f.write(f'    dwdr(i,j) = (dwdr(i,j){uni_suffix})*(Wm_tab(i)*inv_wm)\n')
    f.write('  enddo\n')
    f.write('enddo\n')
    if has_plog:
        f.write(f'if (ns > {ns_r}) then\n')
        f.write(f'  do j = {ns_r + 1}, ns\n')
        f.write('    inv_wm = 1.0d0 / Wm_tab(j)\n')
        f.write(f'    do i = 1, {ns_r}\n')
        f.write('      dwdr(i,j) = row_plog(i)*(Wm_tab(i)*inv_wm)\n')
        f.write('    enddo\n')
        f.write('  enddo\n')
        f.write('endif\n')
    f.write(f'do i = 1, {ns_r}\n')
    f.write('  dwdT(i) = dwdT(i)*Wm_tab(i)\n')
    f.write('enddo\n')
    f.write(f'end subroutine {mechname}_jac\n')

    # Emit private block helpers for large mechanisms
    for bidx, blines, bmeta in blocks:
        args = ['coi']
        if bmeta['uses_Tint'] or bmeta['uses_T_i']:
            args.append('Tint' if bmeta['uses_Tint'] else 'T_i_in')
        if bmeta['uses_Tdiff']:
            args.append('Tdiff')
        if bmeta['uses_plog']:
            args.extend(['temp', 'lnp', 'inv_ctot', 'row_plog'])
        if bmeta['uses_row_tb']:
            args.append('row_tb')
        args.extend(['dwdr', 'dwdT'])
        f.write('\n')
        f.write(f'subroutine {mechname}_jac_b{bidx}(' + ','.join(args) + ')\n')
        f.write('use FLINT_Lib_Thermodynamic, only: ns\n')
        f.write('use FLINT_Lib_Chemistry_data\n')
        if bmeta['uses_k2']:
            f.write('use FLINT_Lib_Chemistry_falloff\n')
        f.write('implicit none\n')
        f.write('real(8), intent(in) :: coi(ns)\n')
        if bmeta['uses_Tint']:
            f.write('integer, intent(in) :: Tint(2)\n')
        elif bmeta['uses_T_i']:
            f.write('integer, intent(in) :: T_i_in\n')
        if bmeta['uses_Tdiff']:
            f.write('real(8), intent(in) :: Tdiff\n')
        if bmeta['uses_plog']:
            f.write('real(8), intent(in) :: temp, lnp, inv_ctot\n')
            f.write(f'real(8), intent(inout) :: row_plog(1:{ns_r})\n')
        if bmeta['uses_row_tb']:
            f.write(f'real(8), intent(inout) :: row_tb(1:{ns_r})\n')
        f.write('real(8), intent(inout) :: dwdr(ns,ns), dwdT(ns)\n')
        _write_block_decls(f, bmeta, is_helper=True)
        if bmeta['uses_T_i']:
            if bmeta['uses_Tint']:
                f.write('T_i = Tint(1)\n')
            else:
                f.write('T_i = T_i_in\n')
        for ln in blines:
            f.write(ln + '\n')
        f.write(f'end subroutine {mechname}_jac_b{bidx}\n')


def generate(infilename: str, outfilename: str, mechname: str, jacobian: bool = False) -> None:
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
        if jacobian and nr > JAC_BLOCK_SIZE:
            f.write('private\n')
            f.write(f'public :: {mechname}, {mechname}_jac\n')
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
        if jacobian:
            _write_jacobian(f, mechname, all_reactions, sp_index, ns_r, has_k2, has_plog)
        f.write(f'end module {mechname}_mod\n')


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description='Generate a FLINT Fortran chemistry module from Cantera YAML.')
    parser.add_argument('mech', help='Mechanism base name (<mech>.yaml -> <mech>.f90) or path to a .yaml file')
    parser.add_argument('-o', '--output', default=None, help='Output Fortran file path (default: <mech>.f90)')
    parser.add_argument('--name', default=None, help='Fortran subroutine/module base name (default: stem of <mech>)')
    parser.add_argument('--jacobian', action='store_true',
                        help='Also emit the exact analytical Jacobian subroutine <name>_jac (chemjac_if)')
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

    generate(infilename, outfilename, mechname, jacobian=args.jacobian)
    jac_note = f', {mechname}_jac' if args.jacobian else ''
    print(f'YTF: wrote {outfilename} (module {mechname}_mod, subroutine {mechname}{jac_note})')
    return 0


if __name__ == '__main__':
    sys.exit(main())