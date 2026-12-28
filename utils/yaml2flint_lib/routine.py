"""The Fortran source term routine of a mechanism: module <routine>_mod, subroutine <routine>(roi, temp, omegadot), and
<routine>_jac with the analytical Jacobian. It reads the rate tables through the functions of FLINT.

utils/mechanism_contract.py parses the routine (its '! reac n.' comments, M=, k = f_k_..., prodf, prodb, omegadot).

Original prototype: m.fabiani, 05/05/2025. FLINT workspace adaptation (Lindemann/Troe, CLI): m.grossi, summer 2025.
"""
import re

from . import jacobian as jac
from .fortran import freal, order_factor, format_third_body
from .mechanism import Refused

CHUNK_SIZE = 6   # reaction terms per omegadot accumulation statement


def product(orders, slot):
    """The factors of a concentration product, in slot order"""
    factors = (order_factor(f'coi({slot[sp]})', orders[sp]) for sp in sorted(orders, key=slot.get))
    return [f'({f})' for f in factors if f is not None]


def generate(mech, path, routine, jacobian=False):
    """Write the module of the Mechanism mech into the file path."""
    if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', routine):
        raise Refused(f'{routine!r} is not a Fortran name: letters, digits and underscores, beginning with a letter')
    reactions, slot = mech.reactions, mech.slot
    ns_r, nr = len(mech.species), len(reactions)
    has_tb = any(r.third_body for r in reactions)
    has_k2 = any(r.kind != 'arrhenius' for r in reactions)
    has_p = any(r.pressure for r in reactions)
    has_rev = any(r.reversible for r in reactions)

    with open(path, 'w') as f:
        f.write(f'module {routine}_mod\n')
        f.write('implicit none\n')
        if jacobian and nr > jac.BLOCK_SIZE:
            f.write('private\n')
            f.write(f'public :: {routine}, {routine}_jac\n')
        f.write('contains\n')
        f.write(f'subroutine {routine}(roi,temp,omegadot)\n')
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
        if has_p:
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
        if has_p:
            f.write('pres = sum(coi(1:ns))*Runiv*temp\n')
            f.write('if (pres > 0.0d0) then\n')
            f.write('  lnp = log(pres)\n')
            f.write('else\n')
            f.write('  lnp = -huge(1.0d0)\n')
            f.write('endif\n')

        sp_terms = [[] for _ in mech.species]  # (dnu, reaction number, reversible)
        for r in reactions:
            n = r.number
            f.write(f'! reac n. {n}: {r.equation}\n')
            if r.third_body:
                f.write(format_third_body(r.third_body, slot, ns_r) + '\n')
            if r.kind == 'arrhenius':
                kf, kb = f'f_kf({r.index},Tint,Tdiff)', f'f_kb({r.index},Tint,Tdiff)'
            else:
                f.write(f'k = f_k_{r.kind}({r.index},Tint,Tdiff,{"M" if r.falloff else "lnp"})\n')
                kf, kb = 'k(1)', 'k(2)'
            times_M = ['M'] if r.times_M else []
            f.write(f'prodf({n})=' + '*'.join([kf] + product(r.forward_orders(), slot) + times_M) + '\n')
            if r.reversible:
                f.write(f'prodb({n})=' + '*'.join([kb] + product(r.products, slot) + times_M) + '\n')
            for sp, dnu in r.net().items():
                if dnu != 0.0:
                    sp_terms[slot[sp] - 1].append((dnu, n, r.reversible))

        f.write('! species source terms\n')
        for idx, terms in enumerate(sp_terms):
            isp = idx + 1
            if not terms:
                continue
            for start in range(0, len(terms), CHUNK_SIZE):
                chunk = terms[start:start + CHUNK_SIZE]
                pieces = []
                for dnu, n, rev in chunk:
                    rate_expr = f'(prodf({n})-prodb({n}))' if rev else f'prodf({n})'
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

        f.write(f'end subroutine {routine}\n')
        if jacobian:
            jac.write(f, routine, reactions, slot, ns_r, has_k2, has_p)
        f.write(f'end module {routine}_mod\n')
