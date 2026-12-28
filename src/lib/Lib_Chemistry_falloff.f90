! Source: https://cantera.org/3.1/reference/kinetics/rate-constants.html#sec-falloff-rate
module FLINT_Lib_Chemistry_falloff
  use FLINT_Lib_Chemistry_data
  implicit none
  private
  public :: f_k_troe
  public :: f_k_lindemann
  public :: f_k_plog
  public :: f_k_sri
  public :: f_k_chebyshev
  public :: f_k_troe_deriv
  public :: f_k_lindemann_deriv
  public :: f_k_plog_deriv
  public :: f_k_sri_deriv
  public :: f_k_chebyshev_deriv
  public :: f_reverse
  public :: f_F
  public :: f_F_deriv

  real(8), parameter :: lnk_max = 690d0   ! ln(1e300) = 690.8

contains

  ! Computes the Lindemann rates for a reaction given temperature, third-body concentration, and reaction index
  pure function f_k_lindemann(ireact, Tint, Tdiff, coM) result(rate)
    real(8), intent(in) :: coM
    integer, intent(in) :: ireact
    integer, intent(in) :: Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: rate(2)
    real(8) :: kinf, k0, kc, Pr

    ! Compute the Lindemann rate using the precomputed tables
    kinf = f_kinf_lind(ireact, Tint, Tdiff)
    k0 = f_k0_lind(ireact, Tint, Tdiff)
    kc = f_kc_lind(ireact, Tint, Tdiff)

    ! Vanished high-pressure limit (underflow of the tabulated rate at low T):
    ! k = kinf*Pr/(1+Pr) <= kinf = 0, and Pr = k0*coM/kinf would be 0/0.
    if (kinf <= 0d0) then
      rate = 0d0
      return
    endif

    ! Reduced pressure
    Pr = k0 * coM / kinf
    if (abs(1d0 + Pr) <= 0d0) then
      rate = 0d0
      return
    endif

    ! Forward rate
    rate(1) = kinf * ( Pr / (1d0+Pr) )
    ! Backward rate: kc <= 0 marks an irreversible reaction (no reverse step)
    rate(2) = f_reverse(rate(1), kc)

  end function f_k_lindemann

  !> Exact Lindemann forward/backward rates and their derivatives with respect to
  !> third-body concentration coM and temperature T (as the tables are interpolated).
  pure subroutine f_k_lindemann_deriv(ireact, Tint, Tdiff, coM, rate, drate_dM, drate_dT)
    integer, intent(in)  :: ireact
    integer, intent(in)  :: Tint(2)
    real(8), intent(in)  :: Tdiff, coM
    real(8), intent(out) :: rate(2), drate_dM(2), drate_dT(2)
    real(8) :: kinf, k0, kc, dkinf_dT, dk0_dT, dkc_dT
    real(8) :: Pr, inv1p, inv1p2, inv_kc

    call interp_deriv(kinf_lind_tab(:,ireact), Tint(1), Tdiff, kinf, dkinf_dT)
    call interp_deriv(k0_lind_tab(:,ireact), Tint(1), Tdiff, k0, dk0_dT)
    call interp_deriv(kc_lind_tab(:,ireact), Tint(1), Tdiff, kc, dkc_dT)

    if (kinf <= 0d0) then
      rate = 0d0; drate_dM = 0d0; drate_dT = 0d0
      return
    endif

    Pr = k0 * coM / kinf
    if (abs(1d0 + Pr) <= 0d0) then
      rate = 0d0; drate_dM = 0d0; drate_dT = 0d0
      return
    endif

    inv1p  = 1d0 / (1d0 + Pr)
    inv1p2 = inv1p * inv1p

    rate(1)     = kinf * (Pr * inv1p)
    drate_dM(1) = k0 * inv1p2
    drate_dT(1) = (dkinf_dT * Pr * Pr + dk0_dT * coM) * inv1p2

    if (kc > 0d0) then
      inv_kc      = 1d0 / kc
      rate(2)     = rate(1) * inv_kc
      drate_dM(2) = drate_dM(1) * inv_kc
      drate_dT(2) = (drate_dT(1) - rate(2) * dkc_dT) * inv_kc
    else
      rate(2)     = 0d0
      drate_dM(2) = 0d0
      drate_dT(2) = 0d0
    endif
  end subroutine f_k_lindemann_deriv

  ! Computes the Troe rates for a reaction given temperature, third-body concentration, and reaction index
  pure function f_k_troe(ireact, Tint, Tdiff, coM) result(rate)
    real(8), intent(in) :: coM
    integer, intent(in) :: ireact
    integer, intent(in) :: Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: rate(2)
    real(8) :: kinf, k0, kc, Fcent, Pr

    ! Compute the Troe rate using the precomputed tables
    kinf = f_kinf_troe(ireact, Tint, Tdiff)
    k0 = f_k0_troe(ireact, Tint, Tdiff)
    kc = f_kc_troe(ireact, Tint, Tdiff)
    Fcent = f_Fcent(ireact, Tint, Tdiff)

    ! Vanished high-pressure limit (underflow of the tabulated rate at low T):
    ! k = kinf*Pr/(1+Pr)*F <= kinf = 0, and Pr = k0*coM/kinf would be 0/0.
    if (kinf <= 0d0) then
      rate = 0d0
      return
    endif

    ! Reduced pressure
    Pr = k0 * coM / kinf
    if (abs(1d0 + Pr) <= 0d0) then
      rate = 0d0
      return
    endif

    ! Forward rate
    rate(1) = kinf * ( Pr / (1d0+Pr) ) * f_F(Pr, Fcent)
    ! Backward rate: kc <= 0 marks an irreversible reaction (no reverse step)
    rate(2) = f_reverse(rate(1), kc)

  end function f_k_troe

  !> Exact Troe forward/backward rates and their derivatives with respect to
  !> third-body concentration coM and temperature T (as the tables are interpolated),
  !> including the broadening factor F(Pr, Fcent) and its floor guards at 1e-300.
  pure subroutine f_k_troe_deriv(ireact, Tint, Tdiff, coM, rate, drate_dM, drate_dT)
    integer, intent(in)  :: ireact
    integer, intent(in)  :: Tint(2)
    real(8), intent(in)  :: Tdiff, coM
    real(8), intent(out) :: rate(2), drate_dM(2), drate_dT(2)
    real(8) :: kinf, k0, kc, Fcent, dkinf_dT, dk0_dT, dkc_dT, dFcent_dT
    real(8) :: Pr, inv1p, inv1p2, k_lind, dk_lind_dM, dk_lind_dT
    real(8) :: F, dF_dlnPr, dF_dFcent, inv_kc

    call interp_deriv(kinf_troe_tab(:,ireact), Tint(1), Tdiff, kinf, dkinf_dT)
    call interp_deriv(k0_troe_tab(:,ireact), Tint(1), Tdiff, k0, dk0_dT)
    call interp_deriv(kc_troe_tab(:,ireact), Tint(1), Tdiff, kc, dkc_dT)
    call interp_deriv(Fcent_tab(:,ireact), Tint(1), Tdiff, Fcent, dFcent_dT)

    if (kinf <= 0d0) then
      rate = 0d0; drate_dM = 0d0; drate_dT = 0d0
      return
    endif

    Pr = k0 * coM / kinf
    if (abs(1d0 + Pr) <= 0d0) then
      rate = 0d0; drate_dM = 0d0; drate_dT = 0d0
      return
    endif

    inv1p      = 1d0 / (1d0 + Pr)
    inv1p2     = inv1p * inv1p
    k_lind     = kinf * (Pr * inv1p)
    dk_lind_dM = k0 * inv1p2
    dk_lind_dT = (dkinf_dT * Pr * Pr + dk0_dT * coM) * inv1p2

    call f_F_deriv(Pr, Fcent, F, dF_dlnPr, dF_dFcent)

    rate(1) = k_lind * F
    ! Using dF_dlnPr = Pr * dF/dPr cancels the 1/Pr factor analytically, avoiding
    ! overflow when Pr is tiny positive (down to 1e-300).
    drate_dM(1) = dk_lind_dM * F + (k0 * inv1p) * dF_dlnPr
    drate_dT(1) = dk_lind_dT * F + inv1p * dF_dlnPr * (dk0_dT * coM - Pr * dkinf_dT) &
                  + k_lind * dF_dFcent * dFcent_dT

    if (kc > 0d0) then
      inv_kc      = 1d0 / kc
      rate(2)     = rate(1) * inv_kc
      drate_dM(2) = drate_dM(1) * inv_kc
      drate_dT(2) = (drate_dT(1) - rate(2) * dkc_dT) * inv_kc
    else
      rate(2)     = 0d0
      drate_dM(2) = 0d0
      drate_dT(2) = 0d0
    endif
  end subroutine f_k_troe_deriv

  !> Forward and backward rate coefficients of a pressure-dependent Arrhenius (PLOG)
  !> reaction at temperature (Tint, Tdiff) and natural log of pressure `lnp` = ln(p [Pa]).
  !> Follow Cantera's PlogRate convention: interpolate ln(k) linearly in ln(p) between
  !> the two bracketing pressure levels, and clamp to the nearest endpoint outside the
  !> tabulated pressure range (including single-level tables and vacuum, where callers
  !> pass lnp = -huge(1d0)). Tabulated values are stored as ln(max(k, 1d-300)), matching
  !> Cantera 3.x's underflow floor; kc <= 0 marks an irreversible reaction (rate(2) = 0).
  pure function f_k_plog(ireact, Tint, Tdiff, lnp) result(rate)
    integer, intent(in) :: ireact
    integer, intent(in) :: Tint(2)
    real(8), intent(in) :: Tdiff
    real(8), intent(in) :: lnp
    real(8) :: rate(2)
    integer :: np, lo, hi, mid
    real(8) :: lnk, lnk1, lnk2, w, kc

    np = plog_rxn(ireact)%np
    if (np == 1 .or. lnp <= plog_rxn(ireact)%lnp(1)) then
      lnk = f_lnk_plog(ireact, 1, Tint, Tdiff)
    else if (lnp >= plog_rxn(ireact)%lnp(np)) then
      lnk = f_lnk_plog(ireact, np, Tint, Tdiff)
    else
      lo = 1
      hi = np
      do while (hi - lo > 1)
        mid = (lo + hi) / 2
        if (plog_rxn(ireact)%lnp(mid) <= lnp) then
          lo = mid
        else
          hi = mid
        endif
      enddo
      w = (lnp - plog_rxn(ireact)%lnp(lo)) * plog_rxn(ireact)%inv_dlnp(lo)
      lnk1 = f_lnk_plog(ireact, lo, Tint, Tdiff)
      lnk2 = f_lnk_plog(ireact, hi, Tint, Tdiff)
      lnk = lnk1 + (lnk2 - lnk1) * w
    endif

    rate(1) = exp(lnk)
    kc = f_kc_plog(ireact, Tint, Tdiff)
    rate(2) = f_reverse(rate(1), kc)

  end function f_k_plog

  !> ln(k) of a PLOG reaction at its pressure level ip
  pure function f_lnk_plog(ireact, ip, Tint, Tdiff) result(lnk)
    integer, intent(in) :: ireact, ip, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: lnk
    associate (y => plog_rxn(ireact)%lnk)
      lnk = y(Tint(1), ip) + (y(Tint(2), ip) - y(Tint(1), ip)) * Tdiff
      if (smooth_rate_tables) lnk = lnk + &
        smooth_term(row_before(y(:,ip), Tint(1)), y(Tint(1), ip), y(Tint(2), ip), row_after(y(:,ip), Tint(1)), Tdiff)
    end associate
  end function f_lnk_plog

  !> Exact PLOG forward/backward rates and their derivatives:
  !>   drate_dlnp = (d k / d ln p)_T
  !>   drate_dT   = (d k / d T)_coi = (d k / d T)_p + (d k / d ln p)_T / T
  !> where p = Runiv * T * sum(coi). Clamped pressure intervals give drate_dlnp = 0.
  pure subroutine f_k_plog_deriv(ireact, Tint, Tdiff, temp, lnp, rate, drate_dlnp, drate_dT)
    integer, intent(in)  :: ireact
    integer, intent(in)  :: Tint(2)
    real(8), intent(in)  :: Tdiff, temp, lnp
    real(8), intent(out) :: rate(2), drate_dlnp(2), drate_dT(2)
    integer :: np, lo, hi, mid
    real(8) :: lnk, lnk1, lnk2, dlnk1_dT, dlnk2_dT, dlnk_dT, dlnk_dlnp, w
    real(8) :: kc, dkc_dT, inv_kc

    np = plog_rxn(ireact)%np
    if (np == 1 .or. lnp <= plog_rxn(ireact)%lnp(1)) then
      call interp_deriv(plog_rxn(ireact)%lnk(:,1), Tint(1), Tdiff, lnk, dlnk_dT)
      dlnk_dlnp = 0d0
    else if (lnp >= plog_rxn(ireact)%lnp(np)) then
      call interp_deriv(plog_rxn(ireact)%lnk(:,np), Tint(1), Tdiff, lnk, dlnk_dT)
      dlnk_dlnp = 0d0
    else
      lo = 1
      hi = np
      do while (hi - lo > 1)
        mid = (lo + hi) / 2
        if (plog_rxn(ireact)%lnp(mid) <= lnp) then
          lo = mid
        else
          hi = mid
        endif
      enddo
      w        = (lnp - plog_rxn(ireact)%lnp(lo)) * plog_rxn(ireact)%inv_dlnp(lo)
      call interp_deriv(plog_rxn(ireact)%lnk(:,lo), Tint(1), Tdiff, lnk1, dlnk1_dT)
      call interp_deriv(plog_rxn(ireact)%lnk(:,hi), Tint(1), Tdiff, lnk2, dlnk2_dT)
      lnk       = lnk1 + (lnk2 - lnk1) * w
      dlnk_dlnp = (lnk2 - lnk1) * plog_rxn(ireact)%inv_dlnp(lo)
      dlnk_dT   = dlnk1_dT + (dlnk2_dT - dlnk1_dT) * w
    endif

    rate(1)       = exp(lnk)
    drate_dlnp(1) = rate(1) * dlnk_dlnp
    if (abs(dlnk_dlnp) > 0d0) then
      drate_dT(1) = rate(1) * (dlnk_dT + dlnk_dlnp / temp)
    else
      drate_dT(1) = rate(1) * dlnk_dT
    endif

    call interp_deriv(kc_plog_tab(:,ireact), Tint(1), Tdiff, kc, dkc_dT)
    if (kc > 0d0) then
      inv_kc        = 1d0 / kc
      rate(2)       = rate(1) * inv_kc
      drate_dlnp(2) = drate_dlnp(1) * inv_kc
      drate_dT(2)   = (drate_dT(1) - rate(2) * dkc_dT) * inv_kc
    else
      rate(2)       = 0d0
      drate_dlnp(2) = 0d0
      drate_dT(2)   = 0d0
    endif
  end subroutine f_k_plog_deriv

  !> Falloff rates with the SRI broadening factor F = D * G**X, X = 1/(1 + log10(Pr)**2); G(T) and D(T)
  !> are tabulated. Pr and G are floored at 1e-300 in the logarithms, as F_cent and Pr in f_F.
  pure function f_k_sri(ireact, Tint, Tdiff, coM) result(rate)
    real(8), intent(in) :: coM
    integer, intent(in) :: ireact
    integer, intent(in) :: Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: rate(2)
    real(8) :: kinf, k0, kc, G, D, Pr

    kinf = comp_ch_tabT(ireact, kinf_sri_tab, Tint, Tdiff)
    k0   = comp_ch_tabT(ireact, k0_sri_tab, Tint, Tdiff)
    kc   = comp_ch_tabT(ireact, kc_sri_tab, Tint, Tdiff)
    G    = comp_ch_tabT(ireact, G_sri_tab, Tint, Tdiff)
    D    = comp_ch_tabT(ireact, D_sri_tab, Tint, Tdiff)

    rate = 0d0
    if (kinf <= 0d0) return   ! vanished high-pressure limit: see f_k_lindemann
    Pr = k0 * coM / kinf
    if (abs(1d0 + Pr) <= 0d0) return

    rate(1) = kinf * ( Pr / (1d0+Pr) ) * D * max(G, 1d-300)**(1d0 / (1d0 + log10(max(Pr, 1d-300))**2))
    rate(2) = f_reverse(rate(1), kc)
  end function f_k_sri

  !> f_k_sri and its derivatives with respect to the third-body concentration and temperature
  pure subroutine f_k_sri_deriv(ireact, Tint, Tdiff, coM, rate, drate_dM, drate_dT)
    integer, intent(in)  :: ireact
    integer, intent(in)  :: Tint(2)
    real(8), intent(in)  :: Tdiff, coM
    real(8), intent(out) :: rate(2), drate_dM(2), drate_dT(2)
    real(8), parameter :: ln10 = log(10d0)
    real(8) :: kinf, k0, kc, G, D, dkinf_dT, dk0_dT, dkc_dT, dG_dT, dD_dT
    real(8) :: Pr, inv1p, k_lind, logPr, X, GX, F, dF_dlnPr, dF_dT

    rate = 0d0; drate_dM = 0d0; drate_dT = 0d0
    call interp_deriv(kinf_sri_tab(:,ireact), Tint(1), Tdiff, kinf, dkinf_dT)
    call interp_deriv(k0_sri_tab(:,ireact), Tint(1), Tdiff, k0, dk0_dT)
    call interp_deriv(kc_sri_tab(:,ireact), Tint(1), Tdiff, kc, dkc_dT)
    call interp_deriv(G_sri_tab(:,ireact), Tint(1), Tdiff, G, dG_dT)
    call interp_deriv(D_sri_tab(:,ireact), Tint(1), Tdiff, D, dD_dT)

    if (kinf <= 0d0) return
    Pr = k0 * coM / kinf
    if (abs(1d0 + Pr) <= 0d0) return

    inv1p  = 1d0 / (1d0 + Pr)
    k_lind = kinf * (Pr * inv1p)
    logPr  = log10(max(Pr, 1d-300))
    X      = 1d0 / (1d0 + logPr**2)
    GX     = max(G, 1d-300)**X
    F      = D * GX
    dF_dlnPr = 0d0
    if (Pr > 1d-300) dF_dlnPr = F * log(max(G, 1d-300)) * (-2d0 * logPr * X**2) / ln10
    dF_dT = GX * dD_dT
    if (G > 1d-300) dF_dT = dF_dT + F * X * dG_dT / G

    rate(1)     = k_lind * F
    drate_dM(1) = k0 * inv1p**2 * F + (k0 * inv1p) * dF_dlnPr
    drate_dT(1) = (dkinf_dT * Pr**2 + dk0_dT * coM) * inv1p**2 * F &
                  + inv1p * dF_dlnPr * (dk0_dT * coM - Pr * dkinf_dT) + k_lind * dF_dT
    if (kc > 0d0) then
      rate(2)     = rate(1) / kc
      drate_dM(2) = drate_dM(1) / kc
      drate_dT(2) = (drate_dT(1) - rate(2) * dkc_dT) / kc
    endif
  end subroutine f_k_sri_deriv

  !> Forward and backward rate coefficients of a Chebyshev reaction at ln(p [Pa]) = lnp. The pressure is
  !> clamped to the range of the fit, as f_k_plog does (callers pass lnp = -huge(1d0) for vacuum).
  !> ln(k) is interpolated in T between two rows; it is capped at 1e300, which only an extrapolation to a few
  !> kelvin reaches (as the table writer does with the other rates).
  pure function f_k_chebyshev(ireact, Tint, Tdiff, lnp) result(rate)
    integer, intent(in) :: ireact
    integer, intent(in) :: Tint(2)
    real(8), intent(in) :: Tdiff, lnp
    real(8) :: rate(2)
    integer :: j
    real(8) :: x, t0, t1, t2, c, lnk

    associate (r => cheb_rxn(ireact))
      x = min(max((2d0 * min(max(lnp, r%lnp_min), r%lnp_max) - r%lnp_min - r%lnp_max) / (r%lnp_max - r%lnp_min), -1d0), 1d0)
      t0 = 1d0; t1 = x; lnk = 0d0
      do j = 1, r%np
        c = r%c(j, Tint(1)) + (r%c(j, Tint(2)) - r%c(j, Tint(1))) * Tdiff
        if (smooth_rate_tables) c = c + &
          smooth_term(row_before(r%c(j,:), Tint(1)), r%c(j, Tint(1)), r%c(j, Tint(2)), row_after(r%c(j,:), Tint(1)), Tdiff)
        lnk = lnk + c * t0
        t2 = 2d0 * x * t1 - t0; t0 = t1; t1 = t2
      enddo
    end associate
    rate(1) = exp(min(lnk, lnk_max))
    rate(2) = f_reverse(rate(1), comp_ch_tabT(ireact, kc_cheb_tab, Tint, Tdiff))
  end function f_k_chebyshev

  !> f_k_chebyshev and its derivatives, with the definitions of f_k_plog_deriv: drate_dlnp at constant
  !> T, drate_dT at constant concentrations (p = Runiv * T * sum(coi)).
  pure subroutine f_k_chebyshev_deriv(ireact, Tint, Tdiff, temp, lnp, rate, drate_dlnp, drate_dT)
    integer, intent(in)  :: ireact
    integer, intent(in)  :: Tint(2)
    real(8), intent(in)  :: Tdiff, temp, lnp
    real(8), intent(out) :: rate(2), drate_dlnp(2), drate_dT(2)
    integer :: j
    real(8) :: x, dx, t0, t1, t2, d0, d1, d2, c, dc, lnk, dlnk_dT, dlnk_dx, kc, dkc_dT

    associate (r => cheb_rxn(ireact))
      x  = min(max((2d0 * min(max(lnp, r%lnp_min), r%lnp_max) - r%lnp_min - r%lnp_max) / (r%lnp_max - r%lnp_min), -1d0), 1d0)
      dx = 0d0
      if (lnp > r%lnp_min .and. lnp < r%lnp_max) dx = 2d0 / (r%lnp_max - r%lnp_min)
      t0 = 1d0; t1 = x; d0 = 0d0; d1 = 1d0
      lnk = 0d0; dlnk_dT = 0d0; dlnk_dx = 0d0
      do j = 1, r%np
        call interp_deriv(r%c(j,:), Tint(1), Tdiff, c, dc)
        lnk     = lnk + c * t0
        dlnk_dT = dlnk_dT + dc * t0
        dlnk_dx = dlnk_dx + c * d0
        t2 = 2d0 * x * t1 - t0
        d2 = 2d0 * (t1 + x * d1) - d0
        t0 = t1; t1 = t2; d0 = d1; d1 = d2
      enddo
    end associate
    if (lnk > lnk_max) then
      lnk = lnk_max; dlnk_dT = 0d0; dlnk_dx = 0d0
    endif
    rate(1)       = exp(lnk)
    drate_dlnp(1) = rate(1) * dlnk_dx * dx
    drate_dT(1)   = rate(1) * (dlnk_dT + dlnk_dx * dx / temp)

    rate(2) = 0d0; drate_dlnp(2) = 0d0; drate_dT(2) = 0d0
    call interp_deriv(kc_cheb_tab(:,ireact), Tint(1), Tdiff, kc, dkc_dT)
    if (kc > 0d0) then
      rate(2)       = rate(1) / kc
      drate_dlnp(2) = drate_dlnp(1) / kc
      drate_dT(2)   = (drate_dT(1) - rate(2) * dkc_dT) / kc
    endif
  end subroutine f_k_chebyshev_deriv

  ! Reverse rate coefficient from the forward one and the equilibrium constant
  ! (concentration units) tabulated in the k_c column of chemistry-Troe.dat /
  ! chemistry-Lindemann.dat. Contract with the table writer (format of these files): a value
  ! kc <= 0 marks an irreversible reaction and gives no reverse step; a table
  ! written before this contract carries the equilibrium constant also for
  ! irreversible falloff reactions and keeps its (spurious) reverse rate.
  pure function f_reverse(kfwd, kc) result(krev)
    real(8), intent(in) :: kfwd, kc
    real(8) :: krev
    if (kc > 0d0) then
      krev = kfwd / kc
    else
      krev = 0d0
    endif
  end function f_reverse

  ! Computes the Troe falloff correction factor F
  pure function f_F(Pr, Fcent) result(F)
    implicit none

    real(8), intent(in)  :: Pr      ! Reduced pressure
    real(8), intent(in)  :: Fcent   ! Known center factor
    real(8)              :: F       ! Final Troe correction

    real(8) :: logFcent, logPr, c, n, f1

    ! The Troe centre factor (1-a)exp(-T/T3)+a exp(-T/T1)+exp(-T2/T) is not positive
    ! for every published parameter set (a < 0 or a > 1, T1 or T3 < 0): e.g.
    ! C2H4 + H (+M) <=> C2H5 (+M) of AramcoMech 2.0/3.0 and FFCM-1 has F_cent <= 0
    ! above 4871 K. Similarly, Pr can reach <= 0 when no third body is present or
    ! when a specific-collider concentration becomes slightly negative during stiff
    ! ODE integration. Following Cantera's TroeRate convention (SmallNumber = 1e-300),
    ! both logarithms floor their arguments at 1e-300: this avoids log10(<=0) (NaN /
    ! SIGFPE under -ffpe-trap/-fpe0) and keeps F continuous across Pr = 0 (at its
    ! Pr -> 0+ limit Fcent**(1/(1+1/0.14**2))) instead of jumping to 1.
    logFcent = log10(max(Fcent, 1d-300))
    logPr = log10(max(Pr, 1d-300))

    c = -0.4d0 - 0.67d0 * logFcent
    n = 0.75d0 - 1.27d0 * logFcent

    f1 = (logPr + c) / (n - 0.14d0* (logPr + c))

    F = 10d0**(logFcent / (1d0 + f1*f1))

  end function f_F

  !> Exact Troe broadening factor F(Pr, Fcent) and derivatives:
  !>   dF_dlnPr  = Pr * (dF / dPr)     (0 when Pr <= 1e-300)
  !>   dF_dFcent = dF / dFcent         (0 when Fcent <= 1e-300)
  pure subroutine f_F_deriv(Pr, Fcent, F, dF_dlnPr, dF_dFcent)
    implicit none
    real(8), intent(in)  :: Pr, Fcent
    real(8), intent(out) :: F, dF_dlnPr, dF_dFcent
    real(8) :: logFcent, logPr, c, n, x, inv_d, inv_d2, f1, g, df1_dL

    logFcent = log10(max(Fcent, 1d-300))
    logPr    = log10(max(Pr,    1d-300))

    c      = -0.4d0 - 0.67d0 * logFcent
    n      =  0.75d0 - 1.27d0 * logFcent
    x      = logPr + c
    inv_d  = 1d0 / (n - 0.14d0 * x)
    inv_d2 = inv_d * inv_d
    f1     = x * inv_d
    g      = 1d0 / (1d0 + f1 * f1)

    F = 10d0**(logFcent * g)

    if (Pr > 1d-300) then
      dF_dlnPr = F * logFcent * (-2d0 * f1 * g * g) * (n * inv_d2)
    else
      dF_dlnPr = 0d0
    endif

    if (Fcent > 1d-300) then
      df1_dL    = (1.27d0 * x - 0.67d0 * n) * inv_d2
      dF_dFcent = F * (g - 2d0 * logFcent * f1 * g * g * df1_dL) / Fcent
    else
      dF_dFcent = 0d0
    endif
  end subroutine f_F_deriv

end module FLINT_Lib_Chemistry_falloff