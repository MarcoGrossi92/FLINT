"""The analytical Jacobian of the routine: subroutine <routine>_jac(roi, temp, dwdr, dwdT), the exact derivatives of the
generated source term (same tables, same linear interpolation in T), with the interface chemjac_if."""
from .fortran import freal, format_third_body

BLOCK_SIZE = 200   # reactions per private block helper in large Jacobians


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


def _build_jac_block(reactions, sp_index, ns_r: int):
    """Build lines and metadata for a slice of reactions in the analytical Jacobian.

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
        'uses_Tint': False,
        'uses_Tdiff': False,
    }

    for R in reactions:
        tab_idx = R.index
        net = R.net()
        stoich = [(sp_index[sp], net[sp]) for sp in sorted(net, key=sp_index.get) if net[sp] != 0.0]
        if not stoich:
            continue

        lines.append(f'! reac n. {R.number}: {R.equation}')

        fwd_orders = R.forward_orders()
        fwd_factors = [(sp_index[sp], fwd_orders[sp]) for sp in sorted(fwd_orders, key=sp_index.get) if fwd_orders[sp] != 0.0]
        pf_expr, dpf = _emit_product_and_derivs(fwd_factors, 'f', lines, meta)

        pb_expr, dpb = '0.0d0', []
        if R.reversible:
            rev_factors = [(sp_index[sp], R.products[sp]) for sp in sorted(R.products, key=sp_index.get) if R.products[sp] != 0.0]
            pb_expr, dpb = _emit_product_and_derivs(rev_factors, 'b', lines, meta)

        # Third-body / falloff / PLOG rate evaluation + derivatives
        col_terms = {}  # slot -> list of signed Fortran terms for dq / d coi(slot)
        dq_T_expr = None
        dq_M_var = None
        tb_def_eff = 0.0
        tb_deltas = []  # (slot, delta)

        if R.third_body:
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

        if R.kind == 'arrhenius':
            meta['uses_Tint'] = True
            meta['uses_Tdiff'] = True
            meta['vars'].update(['kf', 'dkf_T'])
            lines.append(f'call f_kf_deriv({tab_idx},Tint,Tdiff,kf,dkf_T)')
            if R.reversible:
                meta['vars'].update(['kb', 'dkb_T'])
                lines.append(f'call f_kb_deriv({tab_idx},Tint,Tdiff,kb,dkb_T)')

            if not R.times_M:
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

        elif R.falloff:
            meta['uses_Tint'] = True
            meta['uses_Tdiff'] = True
            meta['uses_k2'] = True
            meta['uses_dk_M'] = True
            meta['uses_dk_T'] = True
            meta['vars'].add('dq_M')
            lines.append(f'call f_k_{R.kind}_deriv({tab_idx},Tint,Tdiff,M,k,dk_M,dk_T)')
            kf_eff, kb_eff = 'k(1)', 'k(2)'
            if R.reversible:
                lines.append(f'dq_M = {_mul_expr("dk_M(1)", pf_expr)} - {_mul_expr("dk_M(2)", pb_expr)}')
                dq_T_expr = f'{_mul_expr("dk_T(1)", pf_expr)} - {_mul_expr("dk_T(2)", pb_expr)}'
            else:
                lines.append(f'dq_M = {_mul_expr("dk_M(1)", pf_expr)}')
                dq_T_expr = _mul_expr('dk_T(1)', pf_expr)
            dq_M_var = 'dq_M'

        else:   # function of T and p
            meta['uses_Tint'] = True
            meta['uses_Tdiff'] = True
            meta['uses_k2'] = True
            meta['uses_dk_lnp'] = True
            meta['uses_dk_T'] = True
            meta['uses_plog'] = True
            lines.append(f'call f_k_{R.kind}_deriv({tab_idx},Tint,Tdiff,temp,lnp,k,dk_lnp,dk_T)')
            kf_eff, kb_eff = 'k(1)', 'k(2)'
            meta['vars'].add('tmp')
            times_M = '*M' if R.times_M else ''
            if R.reversible:
                lines.append(f'tmp = ({_mul_expr("dk_lnp(1)", pf_expr)} - {_mul_expr("dk_lnp(2)", pb_expr)})*inv_ctot{times_M}')
                dq_T_expr = f'{_mul_expr("dk_T(1)", pf_expr)} - {_mul_expr("dk_T(2)", pb_expr)}'
            else:
                lines.append(f'tmp = ({_mul_expr("dk_lnp(1)", pf_expr)})*inv_ctot{times_M}')
                dq_T_expr = _mul_expr('dk_T(1)', pf_expr)
            if R.times_M:
                meta['vars'].update(['kfM', 'dq_M'])
                lines.append('kfM = k(1)*M')
                kf_eff = 'kfM'
                dq_M = _mul_expr('k(1)', pf_expr)
                if R.reversible:
                    meta['vars'].add('kbM')
                    lines.append('kbM = k(2)*M')
                    kb_eff = 'kbM'
                    dq_M += f' - {_mul_expr("k(2)", pb_expr)}'
                lines.append(f'dq_M = {dq_M}')
                dq_T_expr = f'({dq_T_expr})*M'
                dq_M_var = 'dq_M'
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


def write(f, mechname: str, entries, sp_index, ns_r: int, has_k2: bool, has_plog: bool) -> None:
    """Write subroutine <mechname>_jac (and private block helpers for large mechanisms)."""
    nr = len(entries)
    use_blocks = nr > BLOCK_SIZE

    if use_blocks:
        blocks = []
        for idx, start in enumerate(range(0, nr, BLOCK_SIZE), 1):
            blines, bmeta = _build_jac_block(entries[start:start + BLOCK_SIZE], sp_index, ns_r)
            if blines:
                blocks.append((idx, blines, bmeta))
        has_tb_uniform = any(bmeta['uses_row_tb'] for _, _, bmeta in blocks)
        need_Tint = any(bmeta['uses_Tint'] for _, _, bmeta in blocks)
        need_Tdiff = any(bmeta['uses_Tdiff'] for _, _, bmeta in blocks)
    else:
        inline_lines, inline_meta = _build_jac_block(entries, sp_index, ns_r)
        blocks = []
        has_tb_uniform = inline_meta['uses_row_tb']
        need_Tint = inline_meta['uses_Tint']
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
    if need_Tint:
        idx_vars.extend(['T_i', 'Tint(2)'])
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
    if need_Tint:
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
            if bmeta['uses_Tint']:
                args.append('Tint')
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
        if bmeta['uses_Tint']:
            args.append('Tint')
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
        if bmeta['uses_Tdiff']:
            f.write('real(8), intent(in) :: Tdiff\n')
        if bmeta['uses_plog']:
            f.write('real(8), intent(in) :: temp, lnp, inv_ctot\n')
            f.write(f'real(8), intent(inout) :: row_plog(1:{ns_r})\n')
        if bmeta['uses_row_tb']:
            f.write(f'real(8), intent(inout) :: row_tb(1:{ns_r})\n')
        f.write('real(8), intent(inout) :: dwdr(ns,ns), dwdT(ns)\n')
        _write_block_decls(f, bmeta, is_helper=True)
        for ln in blines:
            f.write(ln + '\n')
        f.write(f'end subroutine {mechname}_jac_b{bidx}\n')
