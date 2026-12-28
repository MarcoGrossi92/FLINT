module FLINT_Lib_Chemistry_data
  implicit none

  integer                              :: nrc
  integer, dimension(:), allocatable   :: rxn_type ! 0 -> Arrhenius, 1 -> Troe, 2 -> Lindemann, 3 -> PLOG, 4 -> SRI, 5 -> Chebyshev
  !> Temperature bounds [K] of the loaded rate tables: every table below is
  !> allocated as tab(T_tab_min:T_tab_max, :) and row T holds the rate at T kelvin
  !> (the first row of chemistry-*.dat gives T_tab_min, e.g. 1 K for the tables of
  !> database/WD). Set by read_chemistry, reset by free_chemistry_data.
  integer                              :: T_tab_min = 1
  integer                              :: T_tab_max = 0
  !> Interpolation of the rate tables between two rows. .false. (default): linear, a rate has a jump of slope
  !> at every row. .true.: cubic, with a continuous slope: at tight tolerances (relative 1e-7) an implicit
  !> integrator takes fewer steps, but each evaluation costs more. Same tables; may be changed at any time.
  logical                              :: smooth_rate_tables = .false.
  ! Arrhenius
  integer                              :: nrc_arrh = 0
  real(8), dimension(:,:), allocatable :: kf_tab
  real(8), dimension(:,:), allocatable :: kb_tab
  ! Falloff-Troe
  integer                              :: nrc_troe = 0
  real(8), dimension(:,:), allocatable :: kinf_troe_tab
  real(8), dimension(:,:), allocatable :: k0_troe_tab
  real(8), dimension(:,:), allocatable :: kc_troe_tab
  real(8), dimension(:,:), allocatable :: Fcent_tab
  ! Falloff-Lindemann
  integer                              :: nrc_lindemann = 0
  real(8), dimension(:,:), allocatable :: kinf_lind_tab
  real(8), dimension(:,:), allocatable :: k0_lind_tab
  real(8), dimension(:,:), allocatable :: kc_lind_tab
  !> Pressure-dependent Arrhenius (PLOG): each reaction holds its own pressure grid
  !> (strictly ascending in Pa) and log-rate table ln(max(k_f(T, p_k), 1e-300)) on
  !> T_tab_min:T_tab_max, precomputed at load time from chemistry-Plog.dat.
  type :: plog_rxn_t
    integer                              :: np = 0
    real(8), dimension(:), allocatable   :: lnp       ! (1:np) ln(p [Pa])
    real(8), dimension(:), allocatable   :: inv_dlnp  ! (1:max(np-1,1)) 1 / (lnp(k+1) - lnp(k))
    real(8), dimension(:,:), allocatable :: lnk       ! (T_tab_min:T_tab_max, 1:np)
  end type plog_rxn_t
  integer                              :: nrc_plog = 0
  type(plog_rxn_t), allocatable        :: plog_rxn(:)
  real(8), dimension(:,:), allocatable :: kc_plog_tab
  !> Falloff-SRI: F = D * G**(1/(1 + log10(Pr)**2)), G = a exp(-b/T) + exp(-T/c), D = d T**e
  integer                              :: nrc_sri = 0
  real(8), dimension(:,:), allocatable :: kinf_sri_tab
  real(8), dimension(:,:), allocatable :: k0_sri_tab
  real(8), dimension(:,:), allocatable :: kc_sri_tab
  real(8), dimension(:,:), allocatable :: G_sri_tab
  real(8), dimension(:,:), allocatable :: D_sri_tab
  !> Chebyshev in T and p: at each temperature of the grid the sum over the polynomials of T is done
  !> (by the table writer), and ln(k_f) is a Chebyshev series of the reduced ln(p) on [lnp_min, lnp_max].
  type :: cheb_rxn_t
    integer                              :: np = 0
    real(8)                              :: lnp_min = 0d0, lnp_max = 0d0
    real(8), dimension(:,:), allocatable :: c         ! (1:np, T_tab_min:T_tab_max)
  end type cheb_rxn_t
  integer                              :: nrc_cheb = 0
  type(cheb_rxn_t), allocatable        :: cheb_rxn(:)
  real(8), dimension(:,:), allocatable :: kc_cheb_tab
  ! Arrhenius (for the general loop only)
  !> Forward reaction orders of the Arrhenius reactions from the optional 'Reaction orders' block
  !> of chemistry-info.txt: ord_arrh_tab(is, ir) = order of species is in the
  !> Arrhenius reaction ir (the explicit order where given, the stoichiometric reactant
  !> coefficient elsewhere). have_orders = .false. (no block): the general loop raises the
  !> concentrations to the real stoichiometric reactant coefficients, the same exponents as a block with
  !> no rows. A file without the block comes from an older table writer: when the general procedure is
  !> selected (general_selected, set by Assign_Mechanism) a WARNING says so once (orders_block_warned).
  logical                              :: have_orders = .false.
  logical                              :: general_selected = .false.
  logical                              :: orders_block_warned = .false.
  real(8), dimension(:,:), allocatable :: ord_arrh_tab
  real(8), dimension(:,:), allocatable :: ni1_arrh_tab
  real(8), dimension(:,:), allocatable :: ni2_arrh_tab
  real(8), dimension(:,:), allocatable :: epsch_arrh_tab
  ! Falloff-Troe (for the general loop only)
  real(8), dimension(:,:), allocatable :: ord_troe_tab
  real(8), dimension(:,:), allocatable :: ni1_troe_tab
  real(8), dimension(:,:), allocatable :: ni2_troe_tab
  real(8), dimension(:,:), allocatable :: epsch_troe_tab
  ! Falloff-Lindemann (for the general loop only)
  real(8), dimension(:,:), allocatable :: ord_lind_tab
  real(8), dimension(:,:), allocatable :: ni1_lind_tab
  real(8), dimension(:,:), allocatable :: ni2_lind_tab
  real(8), dimension(:,:), allocatable :: epsch_lind_tab
  ! PLOG (for the general loop only)
  real(8), dimension(:,:), allocatable :: ord_plog_tab
  real(8), dimension(:,:), allocatable :: ni1_plog_tab
  real(8), dimension(:,:), allocatable :: ni2_plog_tab
  real(8), dimension(:,:), allocatable :: epsch_plog_tab
  ! Falloff-SRI (for the general loop only)
  real(8), dimension(:,:), allocatable :: ord_sri_tab
  real(8), dimension(:,:), allocatable :: ni1_sri_tab
  real(8), dimension(:,:), allocatable :: ni2_sri_tab
  real(8), dimension(:,:), allocatable :: epsch_sri_tab
  ! Chebyshev (for the general loop only)
  real(8), dimension(:,:), allocatable :: ord_cheb_tab
  real(8), dimension(:,:), allocatable :: ni1_cheb_tab
  real(8), dimension(:,:), allocatable :: ni2_cheb_tab
  real(8), dimension(:,:), allocatable :: epsch_cheb_tab
  !> Compressed-row sparse reaction tables built by read_chemistry for the general
  !> procedure (one instance per reaction class: Arrhenius, Troe, Lindemann, PLOG, SRI, Chebyshev).
  !> For reaction ir = 1..nr:
  !>   fwd_ptr(ir):fwd_ptr(ir+1)-1 -> nonzero forward orders (fwd_sp, fwd_ord, fwd_kind)
  !>   rev_ptr(ir):rev_ptr(ir+1)-1 -> nonzero reverse stoich (rev_sp, rev_ord, rev_kind)
  !>   net_ptr(ir):net_ptr(ir+1)-1 -> nonzero net stoich nu_p - nu_r (net_sp, net_dnu)
  !>   has_tb(ir)                  -> .true. when the reaction has a third body
  !>   tb_base(ir)                 -> baseline efficiency (1.0 or 0.0) multiplying sum(coi)
  !>   tb_ptr(ir):tb_ptr(ir+1)-1   -> species with eff /= tb_base (tb_sp, tb_delta = eff - tb_base)
  !> fwd_kind / rev_kind: 1, 2, 3 for exact integer exponents 1..3; 0 -> pow_order fallback.
  type :: rxn_sparse_t
    integer                              :: nr = 0
    integer, dimension(:), allocatable   :: fwd_ptr, fwd_sp, fwd_kind
    real(8), dimension(:), allocatable   :: fwd_ord
    integer, dimension(:), allocatable   :: rev_ptr, rev_sp, rev_kind
    real(8), dimension(:), allocatable   :: rev_ord
    integer, dimension(:), allocatable   :: net_ptr, net_sp
    real(8), dimension(:), allocatable   :: net_dnu
    logical, dimension(:), allocatable   :: has_tb
    real(8), dimension(:), allocatable   :: tb_base
    integer, dimension(:), allocatable   :: tb_ptr, tb_sp
    real(8), dimension(:), allocatable   :: tb_delta
  end type rxn_sparse_t
  type(rxn_sparse_t) :: sp_arrh, sp_troe, sp_lind, sp_plog, sp_sri, sp_cheb

contains

  !> NaN (or infinity) test on the bit pattern (exponent bits all set): unlike isnan(x) or x /= x it
  !> is not folded away by -ffast-math / -ffinite-math-only and it raises no floating-point exception.
  elemental logical function nan_bits(x)
    real(8), intent(in) :: x
    nan_bits = iand(shiftr(transfer(x, 0_8), 52), 2047_8) == 2047_8
  end function nan_bits

  !> What smooth_rate_tables adds to the linear interpolation between the rows i and i+1, at t = T - i: with it the
  !> interpolation is the cubic Hermite polynomial with the slopes of row_slope. y0, y1, y2, y3: the rows i-1 to
  !> i+2, the first and the last from row_before and row_after.
  !> Nearly always the slopes are the plain means of the differences: this path is short, to be inlined.
  pure function smooth_term(y0,y1,y2,y3,t) result(term)
    implicit none
    real(8), intent(in) :: y0, y1, y2, y3, t
    real(8) :: term, d, s, da, db

    d = y2 - y1
    s = sign(1d0,d)
    da = s*(y1 - y0)
    db = s*(y3 - y2)
    if (3d0*min(da,db) >= s*d .and. max(da,db) <= 3d0*s*d) then
      da = 0.5d0*((y1 - y0) - d)
      db = 0.5d0*((y3 - y2) - d)
    else
      da = row_slope(y1 - y0, d) - d
      db = row_slope(d, y3 - y2) - d
    endif
    term = t*(1d0-t)*((1d0-t)*da - t*db)

  end function smooth_term

  !> The row before the row i of the column y; at the start of the table, on the line of the first interval
  pure function row_before(y,i) result(y0)
    implicit none
    real(8), intent(in) :: y(T_tab_min:)
    integer, intent(in) :: i
    real(8) :: y0
    if (i > T_tab_min) then
      y0 = y(i-1)
    else
      y0 = 2d0*y(i) - y(i+1)
    endif
  end function row_before

  !> The row after the row i+1; at the end of the table, on the line of the last interval
  pure function row_after(y,i) result(y3)
    implicit none
    real(8), intent(in) :: y(T_tab_min:)
    integer, intent(in) :: i
    real(8) :: y3
    if (i+1 < T_tab_max) then
      y3 = y(i+2)
    else
      y3 = 2d0*y(i+1) - y(i)
    endif
  end function row_after

  !> Slope at a row from the differences d1, d2 with the rows before and after: their mean, limited to twice the
  !> smaller one, and zero at an extremum. The limit keeps the interpolation between its two rows: at low
  !> temperature a rate may change by orders of magnitude in 1 K, and the plain cubic would give negative rates.
  elemental function row_slope(d1,d2) result(m)
    implicit none
    real(8), intent(in) :: d1, d2
    real(8) :: m, s

    s = sign(1d0,d1)
    m = s*max(0d0, min(0.5d0*s*(d1+d2), 2d0*s*d1, 2d0*s*d2))

  end function row_slope

  !> Value v and derivative dv with respect to T of the column y of a rate table, as the functions below
  !> interpolate it (smooth_rate_tables)
  pure subroutine interp_deriv(y,i,t,v,dv)
    implicit none
    real(8), intent(in)  :: y(T_tab_min:), t
    integer, intent(in)  :: i
    real(8), intent(out) :: v, dv
    real(8) :: d, ma, mb

    dv = y(i+1) - y(i)
    v  = y(i) + dv*t
    if (smooth_rate_tables) then
      d  = dv
      ma = row_slope(y(i) - row_before(y,i), d)
      mb = row_slope(d, row_after(y,i) - y(i+1))
      v  = v  + t*(1d0-t)*((1d0-t)*(ma-d) - t*(mb-d))
      dv = dv + (ma-d)*(1d0-t)*(1d0-3d0*t) + (mb-d)*t*(3d0*t-2d0)
    endif

  end subroutine interp_deriv

  !> f_kf and its derivative with respect to T, for the analytical Jacobians
  pure subroutine f_kf_deriv(ireact,Tint,Tdiff,k,dk_T)
    implicit none
    integer, intent(in)  :: ireact, Tint(2)
    real(8), intent(in)  :: Tdiff
    real(8), intent(out) :: k, dk_T
    call interp_deriv(kf_tab(:,ireact),Tint(1),Tdiff,k,dk_T)
  end subroutine f_kf_deriv

  !> f_kb and its derivative with respect to T, for the analytical Jacobians
  pure subroutine f_kb_deriv(ireact,Tint,Tdiff,k,dk_T)
    implicit none
    integer, intent(in)  :: ireact, Tint(2)
    real(8), intent(in)  :: Tdiff
    real(8), intent(out) :: k, dk_T
    call interp_deriv(kb_tab(:,ireact),Tint(1),Tdiff,k,dk_T)
  end subroutine f_kb_deriv

  !> Interpolation (linear, or cubic with smooth_rate_tables) of the rate of reaction `ireact` in the rate table
  !> `tab` between the rows Tint(1) = int(T) and Tint(2) = int(T)+1. `tab` is one of the
  !> module rate tables (kf_tab, kb_tab, the falloff tables) or any table on the
  !> same temperature grid: the dummy argument takes the lower bound T_tab_min of
  !> the loaded tables, so row T is the rate at T kelvin whatever the first
  !> temperature of the table. (Up to FLINT 2223136 the dummy was tab(:,:), which
  !> renumbers the rows from 1: for a table starting at T0 > 1 K that version
  !> returned the rate at T + T0 - 1; for tables starting at 1 K both versions
  !> return the same numbers.) The routines of FLINT read
  !> the tables through f_kf/f_kb and the other accessors below.
  pure function comp_ch_tabT(ireact,tab,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: tab(T_tab_min:,:), Tdiff
    ! Local
    real(8) :: a, b
    real(8) :: result

    a = tab(Tint(1),ireact)      ! int(T)   <- Tint(1)
    b = tab(Tint(2),ireact)      ! int(T)+1 <- Tint(2)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(tab(:,ireact),Tint(1)),a,b,row_after(tab(:,ireact),Tint(1)),Tdiff)

  end function comp_ch_tabT

  !> Interpolation (as comp_ch_tabT) of the forward (f_kf) / backward (f_kb) rate of the
  !> Arrhenius reaction `ireact` between the rows Tint(1) = int(T) and
  !> Tint(2) = int(T)+1 of the module tables, whose row T is the rate at T kelvin
  !> whatever the first temperature of the table.

  pure function f_kf(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result
      
    a = kf_tab(Tint(1),ireact)
    b = kf_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(kf_tab(:,ireact),Tint(1)),a,b,row_after(kf_tab(:,ireact),Tint(1)),Tdiff)

  end function f_kf

  pure function f_kb(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result
      
    a = kb_tab(Tint(1),ireact)
    b = kb_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(kb_tab(:,ireact),Tint(1)),a,b,row_after(kb_tab(:,ireact),Tint(1)),Tdiff)

  end function f_kb

  pure function f_kc_lind(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result
      
    a = kc_lind_tab(Tint(1),ireact)
    b = kc_lind_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(kc_lind_tab(:,ireact),Tint(1)),a,b,row_after(kc_lind_tab(:,ireact),Tint(1)),Tdiff)

  end function f_kc_lind

  pure function f_kinf_lind(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result
      
    a = kinf_lind_tab(Tint(1),ireact)
    b = kinf_lind_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(kinf_lind_tab(:,ireact),Tint(1)),a,b,row_after(kinf_lind_tab(:,ireact),Tint(1)),Tdiff)

  end function f_kinf_lind

  pure function f_k0_lind(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result
      
    a = k0_lind_tab(Tint(1),ireact)
    b = k0_lind_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(k0_lind_tab(:,ireact),Tint(1)),a,b,row_after(k0_lind_tab(:,ireact),Tint(1)),Tdiff)

  end function f_k0_lind

  pure function f_kc_troe(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result
      
    a = kc_troe_tab(Tint(1),ireact)
    b = kc_troe_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(kc_troe_tab(:,ireact),Tint(1)),a,b,row_after(kc_troe_tab(:,ireact),Tint(1)),Tdiff)

  end function f_kc_troe

  pure function f_kinf_troe(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result
      
    a = kinf_troe_tab(Tint(1),ireact)
    b = kinf_troe_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(kinf_troe_tab(:,ireact),Tint(1)),a,b,row_after(kinf_troe_tab(:,ireact),Tint(1)),Tdiff)

  end function f_kinf_troe

  pure function f_k0_troe(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result
      
    a = k0_troe_tab(Tint(1),ireact)
    b = k0_troe_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(k0_troe_tab(:,ireact),Tint(1)),a,b,row_after(k0_troe_tab(:,ireact),Tint(1)),Tdiff)

  end function f_k0_troe

  pure function f_Fcent(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result
      
    a = Fcent_tab(Tint(1),ireact)
    b = Fcent_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(Fcent_tab(:,ireact),Tint(1)),a,b,row_after(Fcent_tab(:,ireact),Tint(1)),Tdiff)

  end function f_Fcent

  pure function f_kc_plog(ireact,Tint,Tdiff) result(result)
    implicit none
    integer, intent(in) :: ireact, Tint(2)
    real(8), intent(in) :: Tdiff
    real(8) :: a, b
    real(8) :: result

    a = kc_plog_tab(Tint(1),ireact)
    b = kc_plog_tab(Tint(2),ireact)
    result = a+(b-a)*Tdiff
    if (smooth_rate_tables) result = result + &
      smooth_term(row_before(kc_plog_tab(:,ireact),Tint(1)),a,b,row_after(kc_plog_tab(:,ireact),Tint(1)),Tdiff)

  end function f_kc_plog

  ! Free all chemistry data
  subroutine free_chemistry_data()
    implicit none
    if (allocated(rxn_type)) deallocate(rxn_type)
    T_tab_min = 1; T_tab_max = 0
    nrc_arrh = 0; nrc_troe = 0; nrc_lindemann = 0; nrc_plog = 0; nrc_sri = 0; nrc_cheb = 0
    if (allocated(kf_tab)) deallocate(kf_tab)
    if (allocated(kb_tab)) deallocate(kb_tab)
    if (allocated(kinf_lind_tab)) deallocate(kinf_lind_tab)
    if (allocated(k0_lind_tab)) deallocate(k0_lind_tab)
    if (allocated(kc_lind_tab)) deallocate(kc_lind_tab)
    if (allocated(kinf_troe_tab)) deallocate(kinf_troe_tab)
    if (allocated(k0_troe_tab)) deallocate(k0_troe_tab)
    if (allocated(kc_troe_tab)) deallocate(kc_troe_tab)
    if (allocated(Fcent_tab)) deallocate(Fcent_tab)
    if (allocated(plog_rxn)) deallocate(plog_rxn)
    if (allocated(kc_plog_tab)) deallocate(kc_plog_tab)
    if (allocated(kinf_sri_tab)) deallocate(kinf_sri_tab)
    if (allocated(k0_sri_tab)) deallocate(k0_sri_tab)
    if (allocated(kc_sri_tab)) deallocate(kc_sri_tab)
    if (allocated(G_sri_tab)) deallocate(G_sri_tab)
    if (allocated(D_sri_tab)) deallocate(D_sri_tab)
    if (allocated(cheb_rxn)) deallocate(cheb_rxn)
    if (allocated(kc_cheb_tab)) deallocate(kc_cheb_tab)
    have_orders = .false.
    orders_block_warned = .false.
    if (allocated(ord_arrh_tab)) deallocate(ord_arrh_tab)
    if (allocated(ni1_arrh_tab)) deallocate(ni1_arrh_tab)
    if (allocated(ni2_arrh_tab)) deallocate(ni2_arrh_tab)
    if (allocated(epsch_arrh_tab)) deallocate(epsch_arrh_tab)
    if (allocated(ni1_lind_tab)) deallocate(ni1_lind_tab)
    if (allocated(ni2_lind_tab)) deallocate(ni2_lind_tab)
    if (allocated(epsch_lind_tab)) deallocate(epsch_lind_tab)
    if (allocated(ni1_troe_tab)) deallocate(ni1_troe_tab)
    if (allocated(ni2_troe_tab)) deallocate(ni2_troe_tab)
    if (allocated(epsch_troe_tab)) deallocate(epsch_troe_tab)
    if (allocated(ord_plog_tab)) deallocate(ord_plog_tab)
    if (allocated(ni1_plog_tab)) deallocate(ni1_plog_tab)
    if (allocated(ni2_plog_tab)) deallocate(ni2_plog_tab)
    if (allocated(epsch_plog_tab)) deallocate(epsch_plog_tab)
    if (allocated(ord_troe_tab)) deallocate(ord_troe_tab)
    if (allocated(ord_lind_tab)) deallocate(ord_lind_tab)
    if (allocated(ord_sri_tab)) deallocate(ord_sri_tab)
    if (allocated(ni1_sri_tab)) deallocate(ni1_sri_tab)
    if (allocated(ni2_sri_tab)) deallocate(ni2_sri_tab)
    if (allocated(epsch_sri_tab)) deallocate(epsch_sri_tab)
    if (allocated(ord_cheb_tab)) deallocate(ord_cheb_tab)
    if (allocated(ni1_cheb_tab)) deallocate(ni1_cheb_tab)
    if (allocated(ni2_cheb_tab)) deallocate(ni2_cheb_tab)
    if (allocated(epsch_cheb_tab)) deallocate(epsch_cheb_tab)
    call free_rxn_sparse(sp_arrh)
    call free_rxn_sparse(sp_troe)
    call free_rxn_sparse(sp_lind)
    call free_rxn_sparse(sp_plog)
    call free_rxn_sparse(sp_sri)
    call free_rxn_sparse(sp_cheb)
  end subroutine free_chemistry_data

  !> Release all arrays owned by a sparse reaction-list structure.
  subroutine free_rxn_sparse(sp)
    implicit none
    type(rxn_sparse_t), intent(inout) :: sp
    sp%nr = 0
    if (allocated(sp%fwd_ptr))  deallocate(sp%fwd_ptr)
    if (allocated(sp%fwd_sp))   deallocate(sp%fwd_sp)
    if (allocated(sp%fwd_kind)) deallocate(sp%fwd_kind)
    if (allocated(sp%fwd_ord))  deallocate(sp%fwd_ord)
    if (allocated(sp%rev_ptr))  deallocate(sp%rev_ptr)
    if (allocated(sp%rev_sp))   deallocate(sp%rev_sp)
    if (allocated(sp%rev_kind)) deallocate(sp%rev_kind)
    if (allocated(sp%rev_ord))  deallocate(sp%rev_ord)
    if (allocated(sp%net_ptr))  deallocate(sp%net_ptr)
    if (allocated(sp%net_sp))   deallocate(sp%net_sp)
    if (allocated(sp%net_dnu))  deallocate(sp%net_dnu)
    if (allocated(sp%has_tb))   deallocate(sp%has_tb)
    if (allocated(sp%tb_base))  deallocate(sp%tb_base)
    if (allocated(sp%tb_ptr))   deallocate(sp%tb_ptr)
    if (allocated(sp%tb_sp))    deallocate(sp%tb_sp)
    if (allocated(sp%tb_delta)) deallocate(sp%tb_delta)
  end subroutine free_rxn_sparse

  !> Build compressed-row sparse species lists from the dense reaction tables of one
  !> reaction class (Arrhenius, Troe, Lindemann, PLOG, SRI or Chebyshev) for use in `general`.
  !> For third-body reactions, stores baseline efficiency `tb_base` (1.0 for standard
  !> third-body reactions, 0.0 when more species have zero efficiency, e.g. specific
  !> colliders) plus only the species whose efficiency differs from `tb_base`.
  subroutine build_rxn_sparse(sp, ns, nr, ni1_tab, ni2_tab, ord_tab, epsch_tab)
    implicit none
    type(rxn_sparse_t), intent(inout) :: sp
    integer, intent(in)               :: ns, nr
    real(8), intent(in)               :: ni1_tab(ns+1, nr)
    real(8), intent(in)               :: ni2_tab(ns+1, nr)
    real(8), intent(in), optional     :: ord_tab(ns, nr)
    real(8), intent(in), optional     :: epsch_tab(ns+1, nr)
    integer :: ir, is, nfwd, nrev, nnet, ntb, n_one, n_zero
    integer :: kf, kr, kn, kt
    real(8) :: o, dnu, base, delta
    logical :: use_ord

    call free_rxn_sparse(sp)
    if (nr <= 0) return

    use_ord = present(ord_tab)
    sp%nr = nr
    allocate(sp%fwd_ptr(nr + 1), sp%rev_ptr(nr + 1), sp%net_ptr(nr + 1))
    if (present(epsch_tab)) then
      allocate(sp%has_tb(nr), sp%tb_base(nr), sp%tb_ptr(nr + 1))
    endif

    ! Pass 1: count nonzeros and pick third-body baseline efficiency per reaction
    nfwd = 0; nrev = 0; nnet = 0; ntb = 0
    do ir = 1, nr
      sp%fwd_ptr(ir) = nfwd + 1
      sp%rev_ptr(ir) = nrev + 1
      sp%net_ptr(ir) = nnet + 1
      do is = 1, ns
        if (use_ord) then
          o = ord_tab(is, ir)
        else
          o = ni1_tab(is, ir)
        endif
        if (abs(o) > 0d0) nfwd = nfwd + 1
        if (abs(ni2_tab(is, ir)) > 0d0) nrev = nrev + 1
        dnu = ni2_tab(is, ir) - ni1_tab(is, ir)
        if (abs(dnu) > 0d0) nnet = nnet + 1
      enddo
      if (present(epsch_tab)) then
        sp%tb_ptr(ir) = ntb + 1
        sp%has_tb(ir) = (ni1_tab(ns + 1, ir) > 0d0)
        if (sp%has_tb(ir)) then
          n_one = 0; n_zero = 0
          do is = 1, ns
            if (abs(epsch_tab(is, ir) - 1d0) <= 0d0) then
              n_one = n_one + 1
            else if (abs(epsch_tab(is, ir)) <= 0d0) then
              n_zero = n_zero + 1
            endif
          enddo
          if (n_zero > n_one) then
            base = 0d0
          else
            base = 1d0
          endif
          sp%tb_base(ir) = base
          do is = 1, ns
            if (abs(epsch_tab(is, ir) - base) > 0d0) ntb = ntb + 1
          enddo
        else
          sp%tb_base(ir) = 0d0
        endif
      endif
    enddo
    sp%fwd_ptr(nr + 1) = nfwd + 1
    sp%rev_ptr(nr + 1) = nrev + 1
    sp%net_ptr(nr + 1) = nnet + 1
    if (present(epsch_tab)) sp%tb_ptr(nr + 1) = ntb + 1

    allocate(sp%fwd_sp(nfwd), sp%fwd_kind(nfwd), sp%fwd_ord(nfwd))
    allocate(sp%rev_sp(nrev), sp%rev_kind(nrev), sp%rev_ord(nrev))
    allocate(sp%net_sp(nnet), sp%net_dnu(nnet))
    if (present(epsch_tab)) allocate(sp%tb_sp(ntb), sp%tb_delta(ntb))

    ! Pass 2: populate sparse index and coefficient arrays
    kf = 0; kr = 0; kn = 0; kt = 0
    do ir = 1, nr
      do is = 1, ns
        if (use_ord) then
          o = ord_tab(is, ir)
        else
          o = ni1_tab(is, ir)
        endif
        if (abs(o) > 0d0) then
          kf = kf + 1
          sp%fwd_sp(kf)   = is
          sp%fwd_ord(kf)  = o
          sp%fwd_kind(kf) = order_kind(o)
        endif
        o = ni2_tab(is, ir)
        if (abs(o) > 0d0) then
          kr = kr + 1
          sp%rev_sp(kr)   = is
          sp%rev_ord(kr)  = o
          sp%rev_kind(kr) = order_kind(o)
        endif
        dnu = ni2_tab(is, ir) - ni1_tab(is, ir)
        if (abs(dnu) > 0d0) then
          kn = kn + 1
          sp%net_sp(kn)  = is
          sp%net_dnu(kn) = dnu
        endif
      enddo
      if (present(epsch_tab)) then
        if (sp%has_tb(ir)) then
          base = sp%tb_base(ir)
          do is = 1, ns
            delta = epsch_tab(is, ir) - base
            if (abs(delta) > 0d0) then
              kt = kt + 1
              sp%tb_sp(kt)    = is
              sp%tb_delta(kt) = delta
            endif
          enddo
        endif
      endif
    enddo

  contains

    pure integer function order_kind(exp_val)
      real(8), intent(in) :: exp_val
      if (abs(exp_val - 1d0) <= 0d0) then
        order_kind = 1
      else if (abs(exp_val - 2d0) <= 0d0) then
        order_kind = 2
      else if (abs(exp_val - 3d0) <= 0d0) then
        order_kind = 3
      else
        order_kind = 0
      endif
    end function order_kind

  end subroutine build_rxn_sparse

  !> WARNING (once) of the general procedure for a chemistry-info.txt without the 'Reaction orders' block
  subroutine warn_no_orders_block()
    use, intrinsic :: iso_fortran_env, only: error_unit
    implicit none
    character(len=*), parameter :: msg = "[WARNING] FLINT: chemistry-info.txt has no 'Reaction orders' block"// &
      " (the file comes from an older table writer): the general procedure takes the stoichiometric reactant"// &
      " coefficients as orders; regenerate the chemistry tables so that they carry the orders of the mechanism"
    if (orders_block_warned) return
    orders_block_warned = .true.
    write(*,'(A)') msg
    write(error_unit,'(A)') msg
  end subroutine warn_no_orders_block

  !> c**o for a reaction order or a stoichiometric coefficient o: an integer-valued o goes through ipow
  !> (bit-identical to the integer powers used before), a non-integer one through the real power of
  !> max(c, 0) (Cantera also gives 0 at c <= 0 for a non-integer exponent); a negative order
  !> at zero concentration gives 0, the convention of Cantera (its forward rate of progress is 0
  !> there, verified with Cantera 3.x) so that the same mechanism gives the same rates.
  pure function pow_order(c, o) result(y)
    implicit none
    real(8), intent(in) :: c, o
    real(8) :: y
    if (c <= 0d0 .and. o < 0d0) then
      y = 0d0
    else if (o == dble(nint(o))) then
      y = ipow(c, nint(o))
    else
      y = max(c, 0d0)**o
    endif
  end function pow_order

  !> Exact derivative d/dc of pow_order(c, o). Returns 0 wherever pow_order is
  !> identically 0 by construction (c <= 0 with negative or non-integer o), and
  !> avoids evaluating 0**(negative) under floating-point exception traps.
  pure function dpow_order(c, o) result(dy)
    implicit none
    real(8), intent(in) :: c, o
    real(8) :: dy
    integer :: n
    if (abs(o) <= 0d0) then
      dy = 0d0
    else if (c <= 0d0 .and. o < 0d0) then
      dy = 0d0
    else if (abs(o - dble(nint(o))) <= 0d0) then
      n = nint(o)
      dy = dble(n) * ipow(c, n - 1)
    else if (c <= 0d0) then
      dy = 0d0
    else
      dy = o * (c**(o - 1d0))
    endif
  end function dpow_order

  !> x**n for the small integer exponents that reaction orders actually take.
  pure function ipow(x, n) result(y)
    implicit none
    real(8), intent(in) :: x
    integer, intent(in) :: n
    real(8) :: y

    select case (n)
    case (1)
      y = x
    case (2)
      y = x*x
    case (3)
      y = x*x*x
    case (0)
      y = 1.0d0
    case default
      y = x**n
    end select

  end function ipow

end module FLINT_Lib_Chemistry_data