! Source: https://cantera.org/3.1/reference/kinetics/rate-constants.html#sec-falloff-rate
module FLINT_Lib_Chemistry_falloff
  use FLINT_Lib_Chemistry_data
  implicit none
  private
  public :: f_k_troe
  public :: f_k_lindemann
  public :: f_k_plog
  public :: f_k_troe_deriv
  public :: f_k_lindemann_deriv
  public :: f_k_plog_deriv
  public :: f_reverse
  public :: f_F
  public :: f_F_deriv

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
  !> third-body concentration coM and temperature T (linear table interpolation).
  pure subroutine f_k_lindemann_deriv(ireact, Tint, Tdiff, coM, rate, drate_dM, drate_dT)
    integer, intent(in)  :: ireact
    integer, intent(in)  :: Tint(2)
    real(8), intent(in)  :: Tdiff, coM
    real(8), intent(out) :: rate(2), drate_dM(2), drate_dT(2)
    real(8) :: kinf, k0, kc, dkinf_dT, dk0_dT, dkc_dT
    real(8) :: Pr, inv1p, inv1p2, inv_kc

    dkinf_dT = kinf_lind_tab(Tint(2), ireact) - kinf_lind_tab(Tint(1), ireact)
    dk0_dT   = k0_lind_tab(Tint(2), ireact)   - k0_lind_tab(Tint(1), ireact)
    dkc_dT   = kc_lind_tab(Tint(2), ireact)   - kc_lind_tab(Tint(1), ireact)
    kinf     = kinf_lind_tab(Tint(1), ireact) + dkinf_dT * Tdiff
    k0       = k0_lind_tab(Tint(1), ireact)   + dk0_dT * Tdiff
    kc       = kc_lind_tab(Tint(1), ireact)   + dkc_dT * Tdiff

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
  !> third-body concentration coM and temperature T (linear table interpolation),
  !> including the broadening factor F(Pr, Fcent) and its floor guards at 1e-300.
  pure subroutine f_k_troe_deriv(ireact, Tint, Tdiff, coM, rate, drate_dM, drate_dT)
    integer, intent(in)  :: ireact
    integer, intent(in)  :: Tint(2)
    real(8), intent(in)  :: Tdiff, coM
    real(8), intent(out) :: rate(2), drate_dM(2), drate_dT(2)
    real(8) :: kinf, k0, kc, Fcent, dkinf_dT, dk0_dT, dkc_dT, dFcent_dT
    real(8) :: Pr, inv1p, inv1p2, k_lind, dk_lind_dM, dk_lind_dT
    real(8) :: F, dF_dlnPr, dF_dFcent, inv_kc

    dkinf_dT  = kinf_troe_tab(Tint(2), ireact) - kinf_troe_tab(Tint(1), ireact)
    dk0_dT    = k0_troe_tab(Tint(2), ireact)   - k0_troe_tab(Tint(1), ireact)
    dkc_dT    = kc_troe_tab(Tint(2), ireact)   - kc_troe_tab(Tint(1), ireact)
    dFcent_dT = Fcent_tab(Tint(2), ireact)     - Fcent_tab(Tint(1), ireact)
    kinf      = kinf_troe_tab(Tint(1), ireact) + dkinf_dT * Tdiff
    k0        = k0_troe_tab(Tint(1), ireact)   + dk0_dT * Tdiff
    kc        = kc_troe_tab(Tint(1), ireact)   + dkc_dT * Tdiff
    Fcent     = Fcent_tab(Tint(1), ireact)     + dFcent_dT * Tdiff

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
      lnk = plog_rxn(ireact)%lnk(Tint(1), 1) + &
            (plog_rxn(ireact)%lnk(Tint(2), 1) - plog_rxn(ireact)%lnk(Tint(1), 1)) * Tdiff
    else if (lnp >= plog_rxn(ireact)%lnp(np)) then
      lnk = plog_rxn(ireact)%lnk(Tint(1), np) + &
            (plog_rxn(ireact)%lnk(Tint(2), np) - plog_rxn(ireact)%lnk(Tint(1), np)) * Tdiff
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
      lnk1 = plog_rxn(ireact)%lnk(Tint(1), lo) + &
             (plog_rxn(ireact)%lnk(Tint(2), lo) - plog_rxn(ireact)%lnk(Tint(1), lo)) * Tdiff
      lnk2 = plog_rxn(ireact)%lnk(Tint(1), hi) + &
             (plog_rxn(ireact)%lnk(Tint(2), hi) - plog_rxn(ireact)%lnk(Tint(1), hi)) * Tdiff
      lnk = lnk1 + (lnk2 - lnk1) * w
    endif

    rate(1) = exp(lnk)
    kc = f_kc_plog(ireact, Tint, Tdiff)
    rate(2) = f_reverse(rate(1), kc)

  end function f_k_plog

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
      dlnk_dT   = plog_rxn(ireact)%lnk(Tint(2), 1) - plog_rxn(ireact)%lnk(Tint(1), 1)
      lnk       = plog_rxn(ireact)%lnk(Tint(1), 1) + dlnk_dT * Tdiff
      dlnk_dlnp = 0d0
    else if (lnp >= plog_rxn(ireact)%lnp(np)) then
      dlnk_dT   = plog_rxn(ireact)%lnk(Tint(2), np) - plog_rxn(ireact)%lnk(Tint(1), np)
      lnk       = plog_rxn(ireact)%lnk(Tint(1), np) + dlnk_dT * Tdiff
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
      dlnk1_dT = plog_rxn(ireact)%lnk(Tint(2), lo) - plog_rxn(ireact)%lnk(Tint(1), lo)
      dlnk2_dT = plog_rxn(ireact)%lnk(Tint(2), hi) - plog_rxn(ireact)%lnk(Tint(1), hi)
      lnk1     = plog_rxn(ireact)%lnk(Tint(1), lo) + dlnk1_dT * Tdiff
      lnk2     = plog_rxn(ireact)%lnk(Tint(1), hi) + dlnk2_dT * Tdiff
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

    dkc_dT = kc_plog_tab(Tint(2), ireact) - kc_plog_tab(Tint(1), ireact)
    kc     = kc_plog_tab(Tint(1), ireact) + dkc_dT * Tdiff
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