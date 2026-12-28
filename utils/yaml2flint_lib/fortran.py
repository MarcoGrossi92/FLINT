"""Pieces of Fortran source shared by the routine and its Jacobian."""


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
