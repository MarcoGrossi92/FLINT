
module FLINT_Lib_Thermodynamic
  implicit none
  public:: E0, H0
  public:: prim2cons, cons2prim
  private:: table_cell
  !-----------------------------------------------------------------------------------------------------------------------------------

  character(len=128)      :: FLINT_phase_prefix=''
  integer, parameter      :: s_str_len = 20
  real(kind=8), parameter :: Runiv = 8314.46261815324d0  ! Universal gas constant [J/(kmol*K)]: exact SI value N_A*k_B (CODATA 2018)

  integer                 :: ns                 ! Number of species
  integer                 :: ne                 ! Number of atomic elements
  character(len=s_str_len), allocatable :: species_names(:)
  character(len=s_str_len), allocatable :: elements_names(:)

  character(len=s_str_len)              :: real_species_names(1)

  real(kind=8), dimension(:,:), allocatable :: species_composition

  ! Ideal gas properties tables limits
  integer                 :: Tmin, Tmax

  ! Real fluid properties tables limits and step
  real(kind=8)                            :: pmin, deltap, hmin, deltah
  real(kind=8), dimension(:), allocatable :: Tmin2, deltaT

  ! Ideal gas properties tables (T, specie)
  real(kind=8), dimension(:), allocatable   :: wm_tab, Ri_tab
  real(kind=8), dimension(:,:), allocatable :: cp_tab, dcpi_tab, h_tab, s_tab
  real(kind=8), dimension(:,:), allocatable :: mi_tab, k_tab

  ! Species-contiguous transposed companions, tabT(species, T) = tab(T, species),
  ! filled once by build_transposed_tables() after the loaders. The hot per-species
  ! interpolation loops read these so the gather over species is unit-stride
  ! (vectorizable). Values are identical to the originals -> bit-identical.
  real(kind=8), dimension(:,:), allocatable :: cp_tabT, h_tabT, mi_tabT, k_tabT

  ! Real fluid properties tables (p, h). One species only
  real(kind=8), dimension(:,:), allocatable :: rho_tab, T_tab, dT_tab, rh_tab, hT_tab, rp_tab, sound_tab, s_tab2D, h_tab2D
  real(kind=8), dimension(:,:), allocatable :: mi_tab2D, k_tab2D

  ! Binary diffusion coefficient table (T, unique species pair).
  ! Stored upper-triangular: ndij = ns*(ns-1)/2 columns, ordered (1,2),(1,3),..,(1,ns),(2,3),..
  ! Binary diffusivities scale as D ~ 1/p, so the table is built at a reference pressure
  ! dij_pref [Pa] (parsed from the diffusion.dat TITLE) and rescaled by dij_pref/p at use.
  real(kind=8), dimension(:,:), allocatable :: dij_tab
  integer :: ndij = 0
  real(kind=8) :: dij_pref = 101325.d0

  ! Species-pair constants used by co_fiij (Wilke mixing rule). They depend
  ! only on molecular weights, so are precomputed once after wm_tab is loaded.
  real(kind=8), dimension(:,:), allocatable :: Mi_Mj_pow_m025 !> (Wm(i)/Wm(j))**(-0.25)
  real(kind=8), dimension(:,:), allocatable :: inv_sqrt8_1p   !> 1 / sqrt(8 * (1 + Wm(i)/Wm(j)))

contains

  !> Function for computing the total specific entalpy (per unit of mass)
  pure function H0(p,r,u) result(entalpy)
    implicit none
    real(kind=8), intent(IN):: p       !< Pressure.
    real(kind=8), intent(IN):: r(:)    !< Density (\f$\rho\f$).
    real(kind=8), intent(IN):: u       !< Module of velocity vector.
    real(kind=8)            :: entalpy !< Total specific entalpy (per unit of mass).
    entalpy = H(p,r)+0.5d0*u*u
  endfunction H0

  !> Function for computing the static specific entalpy (per unit of mass)
  pure function H(p,r) result(entalpy)
    implicit none
    real(kind=8), intent(IN):: p       !< Pressure.
    real(kind=8), intent(IN):: r(:)    !< Density (\f$\rho\f$).
    real(kind=8)            :: entalpy !< Static specific entalpy (per unit of mass).
    integer  :: s
    real(kind=8) :: rho, h_, Rgas
    entalpy = 0.d0
    rho = sum(r)
    Rgas = f_Rtot(r)
    do s = 1, ns
      h_ = f_tab(p,rho,Rgas,s,h_tab)
      entalpy = entalpy+h_*r(s)/rho
    enddo
  endfunction H


  !> Function for computing the total specific energy (per unit of mass)
  pure function E0(p,r,u) result(energy)
    real(kind=8), intent(IN):: p      !< Pressure.
    real(kind=8), intent(IN):: r(:)   !< Density (\f$\rho\f$).
    real(kind=8), intent(IN):: u      !< Module of velocity vector.
    real(kind=8)               energy !< Total specific energy (per unit of mass).
    energy = E(p,r)+0.5d0*u*u
  endfunction E0


  !> Function for computing the static specific energy (per unit of mass)
  pure function E(p,r) result(energy)
    implicit none
    real(kind=8), intent(IN):: p      !< Pressure.
    real(kind=8), intent(IN):: r(:)   !< Density (\f$\rho\f$).
    real(kind=8)               energy !< Static specific energy (per unit of mass).
    energy = H(p,r)-p/sum(r)
  endfunction E


  pure function S0i(i,T) result(s)
    implicit none
    integer, intent(IN)     :: i
    real(kind=8), intent(IN):: T
    real(kind=8)            :: s

    s = f_tabT(T,i,s_tab)

  end function S0i


  pure function H0i(i,T) result(h)
    implicit none
    integer, intent(IN)     :: i
    real(kind=8), intent(IN):: T
    real(kind=8)            :: h

    h = f_tabT(T,i,h_tab)

  end function H0i


  !> Computes the values of C_P_0, H_0 and S_0
  pure subroutine COMP_THERMO_QUANTS(temp,N_reac,C_P_0,H_0,S_0)
    use FLINT_CEA_data, only: Rr
    real(8), intent(in)  :: temp
    integer, intent(in)  :: N_reac
    real(8), intent(out) :: C_P_0(N_reac), H_0(N_reac), S_0(N_reac)
    integer :: i_reac

    do i_reac = 1, N_reac
      C_P_0(i_reac) = cpi(i_reac,temp) * wm_tab(i_reac) / (Rr)
      H_0(i_reac) = H0i(i_reac,temp) * wm_tab(i_reac) / (Rr*temp)
      S_0(i_reac) = S0i(i_reac,temp) * wm_tab(i_reac) / (Rr)
    end do

  end subroutine COMP_THERMO_QUANTS


  !> Function for the perfect gas equation of state
  pure function EOS(p,rho,R) result(T)
    implicit none
    real(kind=8), intent(IN):: p      !< Pressure.
    real(kind=8), intent(IN):: rho    !< Density (\f$\rho\f$).
    real(kind=8), intent(IN):: R      !< Gas constant.
    real(kind=8)            :: T      !< Temperature.
    T = p/(rho*R)
  endfunction EOS


  !> Check for non-physical states (negative density) and correct them if necessary
  pure subroutine check_gas_state ( rhoi, p, error )
    implicit none
    real(kind=8), intent(inout) :: rhoi(ns)
    real(kind=8), intent(in) :: p
    integer, intent(out) :: error
    integer :: s
    real(kind=8) :: T

    error = 0
    
    ! Set a minimum value for density to avoid numerical issues in the flux computation.
    do s = 1, ns
      rhoi(s) = max(rhoi(s),1d-20)
    end do

    ! Check for negative pressure and temperature out of bounds. Set error flag if non-physical state is detected.
    if (p < 0d0) error = 1
    T = EOS(p,sum(rhoi),f_Rtot(rhoi))
    if (T < Tmin .or. T > Tmax-1) error = 2    ! f_tabT holds the properties constant from Tmax-1

  end subroutine check_gas_state


  !> The primitive variables (partial densities, velocity, pressure) of the conservative ones. The temperature is the
  !> exact inverse of the tabulated energy: per unit of mass, e(T) = sum_s Y_s h_s(T) - R T, with h_s interpolated
  !> linearly between the 1 K nodes of the table (H, f_tabT), is a broken line, straight in each bin [i, i+1]. The bin
  !> whose ends bracket e gives T in one division, so prim2cons(cons2prim(cons)) returns cons to round-off, with no
  !> tolerance to choose. T is the first guess of the bin. An energy out of e([Tmin, Tmax-1]) has no temperature:
  !> beyond the table f_tabT holds h constant, so e = h - R T falls as T grows and never reaches it. T is then
  !> extrapolated along the end bin, out of [Tmin, Tmax-1], so that check_gas_state rejects the state; such a state
  !> does not go back to cons.
  pure function cons2prim(cons,T) result(prim)
    implicit none
    real(kind=8), intent(IN) :: cons(:)
    real(kind=8), intent(IN) :: T                 !< First guess of the temperature: the bin it falls in is tried first
    real(kind=8)             :: prim(size(cons))
    real(kind=8) :: Rgas, rho, rhoi(1:ns), vel, energy
    integer :: np, nui, nuf

    np = size(cons)
    nui = ns + 1
    nuf = np - 1

    Rgas = f_Rtot(cons(1:ns))
    rhoi = cons(1:ns)
    rho = sum(rhoi)
    prim(1:ns) = rhoi                        ! density
    prim(nui:nuf) = cons(nui:nuf)/rho        ! velocity

    vel = norm2(prim(nui:nuf))
    energy = cons(np)/rho-0.5d0*vel*vel
    prim(np) = rho*Rgas*T_of_energy(energy,rhoi,rho,Rgas,T)   ! pressure

  end function cons2prim


  !> The temperature at which the tabulated static energy per unit of mass of the mixture rhoi equals energy (see
  !> cons2prim). The bins are searched by Newton steps on the slope of the broken line inside a bracket of bins that
  !> shrinks at every step, with a bisection when a step leaves it: the search ends in at most about
  !> log2(Tmax-Tmin) + 2 bins, and in the first one when the guess is in the right bin.
  pure function T_of_energy(energy,rhoi,rho,Rgas,Tguess) result(T)
    implicit none
    real(kind=8), intent(IN) :: energy, rhoi(ns), rho, Rgas, Tguess
    real(kind=8)             :: T
    integer      :: lo, hi, i, inew
    real(kind=8) :: e1, e2, Tn

    ! the bins are [i, i+1], i = Tmin .. Tmax-2
    lo = Tmin
    hi = Tmax-2
    if (hi < lo) then                       ! a table of two nodes: one bin
      hi = lo
    end if

    ! out of the table: no temperature gives this energy; extrapolate along the end bin, for check_gas_state
    e1 = e_node(lo)
    if (energy <= e1) then
      T = dble(lo) + (energy-e1)/(e_node(lo+1)-e1)
      return
    end if
    e2 = e_node(hi+1)
    if (energy >= e2) then
      e1 = e_node(hi)
      T = dble(hi) + (energy-e1)/(e2-e1)
      return
    end if

    ! e_node(lo) < energy < e_node(hi+1): the bin holding it is in [lo, hi]
    i = max(lo, min(int(Tguess), hi))
    do
      e1 = e_node(i)
      e2 = e_node(i+1)
      if (energy < e1) then
        hi = i-1
      else if (energy > e2) then
        lo = i+1
      else
        T = dble(i) + (energy-e1)/(e2-e1)
        return
      end if
      ! a Newton step on the slope of this bin, kept in the bracket; else halve the bracket
      Tn = dble(i) + (energy-e1)/(e2-e1)
      if (lo > hi) then                     ! no bin brackets energy: a table whose energy does not grow with T
        T = Tn
        return
      end if
      inew = int(Tn)
      if (inew < lo .or. inew > hi) inew = (lo+hi)/2
      i = inew
    end do

  contains

    !> The static energy per unit of mass at the node j of the table
    pure function e_node(j) result(e)
      integer, intent(IN) :: j
      real(kind=8) :: e
      integer :: s
      e = 0.d0
      do s = 1, ns
        e = e + h_tab(j,s)*rhoi(s)/rho
      end do
      e = e - Rgas*dble(j)
    end function e_node

  end function T_of_energy


  !> Subroutine to compute the primitive variables starting from the conserveative ones 
  pure function prim2cons(prim) result(cons)
    implicit none
    real(kind=8), intent(IN) :: prim(:)
    real(kind=8)             :: cons(size(prim))
    real(kind=8) :: Rgas, rho, vel
    integer      :: nui, nuf

    nui = ns + 1
    nuf = size(prim) - 1

    Rgas = f_Rtot(prim(1:ns))
    rho = sum(prim(1:ns))
    vel = norm2(prim(nui:nuf))
    cons(1:ns)   = prim(1:ns)                           ! density
    cons(nui:nuf) = rho*prim(nui:nuf)                     ! momentum
    cons(nuf+1)   = rho*E0(prim(nuf+1),prim(1:ns),vel)   ! energy

  end function prim2cons


  pure subroutine co_rotot_Rtot ( rhoi, rho, R )
    implicit none
    real(8), intent(in)  :: rhoi(ns)
    real(8), intent(out) :: rho, R
  
    rho = sum(rhoi)
    R =f_Rtot(rhoi)
  
  endsubroutine co_rotot_Rtot


  pure function f_molecularWeight(rhoi) result(result)
    implicit none
    real(8), intent(in)  :: rhoi(ns)
    real(8) :: result
    integer :: s
    real(8) :: rho, inv_rho

    rho = sum(rhoi)
    result = 0.d0
    do s = 1, ns
      result = result+(rhoi(s)/rho/Wm_tab(s))
    enddo
    result = 1.d0/result

  endfunction f_molecularWeight


  pure function f_Rtot(rhoi) result(result)
    implicit none
    real(8), intent(in)  :: rhoi(ns)
    real(8) :: result
    integer :: s
    real(8) :: rho, inv_rho

    rho = sum(rhoi)
    result = 0.d0
    do s = 1, ns
      result = result+Ri_tab(s)*rhoi(s)/rho
    enddo

  endfunction f_Rtot


  pure function cpi(i,T) result(result)
    implicit none
    integer, intent(in) :: i
    real(8), intent(in) :: T
    real(8) :: Tdiff
    integer :: T_i, Tint(2), Ti1, Ti2
    real(8) :: result

    T_i = idint(T)
    Tdiff  = T-T_i
    Tint(1) = T_i
    Tint(2) = T_i + 1

    ! Same index clamp f_tabT_expr applies. Kept explicitly at every inlined
    ! site: the inline was written against the pre-clamp f_tabT_expr, and
    ! dropping it here would reintroduce the out-of-range table read the clamp
    ! was added to prevent (T overshoot in the CEA equilibrium iteration).
    Ti1 = max(Tmin, min(Tint(1), Tmax))
    Ti2 = max(Tmin, min(Tint(2), Tmax))
    result = cp_tabT(i,Ti1) + (cp_tabT(i,Ti2)-cp_tabT(i,Ti1))*Tdiff  ! = f_tabT_expr(i,cp_tab,...)

  endfunction cpi


  pure function f_cp(rhoi,T,rho) result(result)
    implicit none
    real(8), intent(in) :: rhoi(ns)
    real(8), intent(in) :: T, rho
    real(8) :: cpi(ns)
    real(8) :: Tdiff
    integer :: s, T_i, Tint(2), Ti1, Ti2
    real(8) :: result

    T_i = idint(T)
    Tdiff  = T-T_i
    Tint(1) = T_i
    Tint(2) = T_i + 1

    ! Clamp once outside the species loop (loop-invariant), so the inlined form
    ! keeps f_tabT_expr's bounds behaviour without costing the unit-stride win.
    Ti1 = max(Tmin, min(Tint(1), Tmax))
    Ti2 = max(Tmin, min(Tint(2), Tmax))

    result = 0.d0
    do s = 1, ns
      cpi(s) = cp_tabT(s,Ti1) + (cp_tabT(s,Ti2)-cp_tabT(s,Ti1))*Tdiff  ! = f_tabT_expr(s,cp_tab,...), unit-stride
      result = result+rhoi(s)/rho*cpi(s)
    enddo

  endfunction f_cp


  pure function f_cp_expr(rhoi,Tint,Tdiff,rho) result(result)
    implicit none
    real(8), intent(in) :: rhoi(ns)
    real(8), intent(in) :: Tdiff, rho
    integer, intent(in) :: Tint(2)
    real(8) :: cpi(ns)
    integer :: s, Ti1, Ti2
    real(8) :: result

    Ti1 = max(Tmin, min(Tint(1), Tmax))
    Ti2 = max(Tmin, min(Tint(2), Tmax))

    result = 0.d0
    do s = 1, ns
      cpi(s) = cp_tabT(s,Ti1) + (cp_tabT(s,Ti2)-cp_tabT(s,Ti1))*Tdiff  ! = f_tabT_expr(s,cp_tab,...), unit-stride
      result = result+rhoi(s)/rho*cpi(s)
    enddo

  endfunction f_cp_expr


  pure function f_ss(rhoi,p,rho,Rtot) result(result)
    implicit none
    real(8), intent(in) :: rhoi(ns)
    real(8), intent(in) :: p, Rtot, rho
    real(8) :: T, cp, gam
    real(8) :: result
    
    T = p/(Rtot*rho)
    cp = f_cp(rhoi,T,rho)
    gam = cp/(cp-Rtot)
    result = dsqrt(gam*Rtot*T)

  endfunction f_ss


  pure function f_gamma(rhoi,p,rho,Rtot) result(gam)
    implicit none
    real(8), intent(in)  :: rhoi(ns), p, rho, Rtot
    real(8) :: gam
    real(8) :: T, cp

    T = p/(Rtot*rho)
    cp = f_cp(rhoi,T,rho)
    gam = cp/(cp-Rtot)

  endfunction f_gamma


  pure function mass2molar(Y_species) result(x_species)
    implicit none
    real(8), intent(in) :: Y_species(ns)
    real(8)             :: x_species(ns)
    integer  :: j
    real(8)  :: n(ns)

    do j = 1, ns
       n(j) = Y_species(j) / wm_tab(j)
    end do
    x_species(:) = n(:) / sum(n)

  end function mass2molar


  pure function molar2mass(x_species) result(y_species)
    implicit none
    real(8), intent(in) :: x_species(ns)
    real(8)             :: y_species(ns)
    integer  :: j
    real(8)  :: n(ns)

    do j = 1, ns
       n(j) = x_species(j) * wm_tab(j)
    end do
    y_species(:) = n(:) / sum(n)

  end function molar2mass


  pure subroutine co_fiij(fi,mi)
    implicit none
    real(8), intent(in)  :: mi(ns)
    real(8), intent(out) :: fi(ns,ns)
    real(8) :: sqrt_mi_num(ns), inv_sqrt_mi_den(ns), ratio, one_plus
    integer :: i, j

    do i = 1, ns
      sqrt_mi_num(i)     = dsqrt(mi(i))
      inv_sqrt_mi_den(i) = 1.d0 / dsqrt(mi(i) + 1d-20)
    enddo

    do j = 1, ns
      do i = 1, ns
        ratio    = sqrt_mi_num(i) * inv_sqrt_mi_den(j) * Mi_Mj_pow_m025(i,j)
        one_plus = 1.d0 + ratio
        fi(i,j)  = one_plus * one_plus * inv_sqrt8_1p(i,j)
      enddo
    enddo

  endsubroutine co_fiij


  pure function f_laminarViscosity(rhoi,p,rho,Rtot) result(mil)
    implicit none
    real(8), intent(in)     :: rhoi(ns), p, rho, Rtot
    real(8)                 :: mil
    real(8), dimension(ns)  :: mil_den, Xi, mi_fiij
    real(8)                 :: fi(ns,ns)
    real(8)                 :: Wmtot, T, Tdiff
    integer                 :: s ,i ,j ,T_i, Tint(2), Ti1, Ti2

    T = p/(Rtot*rho)
    T_i = idint(T)
    Tdiff = T-T_i
    Tint(1) = T_i
    Tint(2) = T_i + 1

    Ti1 = max(Tmin, min(Tint(1), Tmax))
    Ti2 = max(Tmin, min(Tint(2), Tmax))

    ! Single species: Wilke is the identity -- see co_k_mi_lam_Wilke_expr for
    ! why fi(1,1) and Xi(1) are both 1 and the mixture value is the pure-species
    ! table interpolation.
    if (ns == 1) then
      mil = mi_tabT(1,Ti1) + (mi_tabT(1,Ti2)-mi_tabT(1,Ti1))*Tdiff
      return
    end if

    Wmtot = f_molecularWeight(rhoi)

    !calcolo delle frazioni molari Xi, viscosità laminare da tabella, mi(s)
    do s = 1, ns
      Xi(s) = (rhoi(s)*Wmtot)/(rho*Wm_tab(s))
      mi_fiij(s) = mi_tabT(s,Ti1) + (mi_tabT(s,Ti2)-mi_tabT(s,Ti1))*Tdiff  ! = f_tabT_expr(s,mi_tab,...)
    enddo

    ! calcolo del denominatore della legge di Wilke
    call co_fiij(fi,mi_fiij)

    do i = 1, ns
      mil_den(i)=0.d0
      do j = 1, ns
        mil_den(i) = mil_den(i)+Xi(j)*fi(i,j)
      enddo
    enddo
    
    ! calcolo della vicosità laminare
    mil = 0.d0
    do s = 1, ns
      mil = mil+Xi(s)*mi_fiij(s)/mil_den(s)
    enddo

  endfunction f_laminarViscosity


  pure subroutine co_k_mi_lam_Wilke(rhoi,rho,T,milam,klam)
    implicit none
    real(8), intent(in)  :: rhoi(ns), rho, T
    real(8), intent(out) :: milam, klam
    real(8) :: Tdiff
    integer :: T_i, Tint(2)

    T_i = idint(T)
    Tdiff  = T-T_i
    Tint(1) = T_i
    Tint(2) = T_i + 1

    call co_k_mi_lam_Wilke_expr(rhoi,rho,Tint,Tdiff,milam,klam)

  endsubroutine co_k_mi_lam_Wilke


  pure subroutine co_k_mi_lam_Wilke_expr(rhoi,rho,Tint,Tdiff,milam,klam)
    implicit none
    integer, intent(in)  :: Tint(2)
    real(8), intent(in)  :: rhoi(ns), rho, Tdiff
    real(8), intent(out) :: milam, klam
    real(8), dimension(ns) :: lam_den, Xi
    real(8)                 :: fi(ns,ns), klam_i(ns), milam_i(ns)
    real(8)                 :: Wmtot, inv_lam_den
    integer                 :: s ,i ,j, Ti1, Ti2

    Ti1 = max(Tmin, min(Tint(1), Tmax))
    Ti2 = max(Tmin, min(Tint(2), Tmax))

    ! Single species: the Wilke mixing rule is the identity, so skip it.
    if (ns == 1) then
      milam = mi_tabT(1,Ti1) + (mi_tabT(1,Ti2)-mi_tabT(1,Ti1))*Tdiff
      klam  = k_tabT (1,Ti1) + (k_tabT (1,Ti2)-k_tabT (1,Ti1))*Tdiff
      return
    end if

    Wmtot = f_molecularWeight(rhoi)

    ! calcolo delle frazioni molari Xi, viscosità laminare da tabella, mi(s)
    do s = 1, ns
      Xi(s) = rhoi(s)*Wmtot/(rho*Wm_tab(s))
      milam_i(s) = mi_tabT(s,Ti1) + (mi_tabT(s,Ti2)-mi_tabT(s,Ti1))*Tdiff  ! = f_tabT_expr(s,mi_tab,...)
      klam_i(s)  = k_tabT(s,Ti1)  + (k_tabT(s,Ti2) -k_tabT(s,Ti1)) *Tdiff  ! = f_tabT_expr(s,k_tab,...)
    enddo

    ! calcolo del denominatore della legge di Wilke (same for k and mi computations)
    call co_fiij(fi,milam_i)

    do i=1,ns
      lam_den(i)=0.d0
      do j=1,ns
        lam_den(i)=lam_den(i)+Xi(j)*fi(i,j)
      enddo
    enddo

    ! calcolo della vicosità laminare
    milam = 0.d0
    klam = 0.d0
    do s = 1, ns
      inv_lam_den = 1/lam_den(s)
      milam = milam+Xi(s)*milam_i(s)*inv_lam_den
      klam = klam+Xi(s)*klam_i(s)*inv_lam_den
    enddo

  endsubroutine co_k_mi_lam_Wilke_expr


  !> Mixture-averaged (Wilke/Wassiljewa) multicomponent diffusion coefficients.
  !> Thin wrapper: derives temperature from the EOS and forwards to co_DS_expr.
  pure subroutine co_DS(rhoi,p,rho,Rtot,Dm)
    implicit none
    real(8), intent(in)  :: rhoi(ns), p, rho, Rtot
    real(8), intent(out) :: Dm(ns)
    real(8) :: T, Tdiff
    integer :: T_i, Tint(2)

    T = p/(rho*Rtot)
    T_i = idint(T)
    Tdiff = T-T_i
    Tint(1) = T_i
    Tint(2) = T_i + 1

    call co_DS_expr(rhoi,rho,Tint,Tdiff,p,Dm)

  endsubroutine co_DS


  !> Mixture-averaged diffusion coefficients from the (Tint,Tdiff) bracket, so callers
  !> that already hold the temperature indices (e.g. the diffusive flux) avoid recomputing.
  !>   Dm(s) = (1 - X_s) / sum_{j/=s} X_j / D_sj ,  with a near-pure-cell guard.
  !> The (1 - Y_s) Chemkin/Kee/Cantera variant is kept as commented reference in the
  !> final loop; edit the source there to switch the active formulation.
  !>
  !> Single sweep over the unique species pairs in the upper-triangular storage order of
  !> dij_tab, (1,2),(1,3),..,(1,ns),(2,3),..  Each binary D_ij is interpolated and inverted
  !> exactly once and scattered to both partners, so the cost is O(ns^2/2) with no ns x ns
  !> matrix and half the divisions of a naive double loop. The T-bracket is clamped once.
  pure subroutine co_DS_expr(rhoi,rho,Tint,Tdiff,pres,Dm)
    implicit none
    integer, intent(in)  :: Tint(2)
    real(8), intent(in)  :: rhoi(ns), rho, Tdiff, pres
    real(8), intent(out) :: Dm(ns)
    real(8), dimension(ns) :: Xi, Dm_den, Dsum
    real(8) :: Wmtot, Dval, invD, d0, d1
    integer :: s, i, j, p, Ti1, Ti2

    if (ns < 2) then
      Dm = 0.d0   ! single species: molecular diffusion is undefined / irrelevant
      return
    endif

    Wmtot = f_molecularWeight(rhoi)
    do s = 1, ns
      Xi(s) = rhoi(s)*Wmtot/(rho*Wm_tab(s))
    enddo

    ! Clamp the temperature bracket once: it is shared by every species pair.
    Ti1 = max(Tmin, min(Tint(1), Tmax))
    Ti2 = max(Tmin, min(Tint(2), Tmax))

    ! One pass over unique pairs; p tracks the dij_tab column (same storage order).
    Dm_den = 0.d0
    Dsum   = 0.d0
    p = 0
    do i = 1, ns
      do j = i+1, ns
        p = p + 1
        d0 = dij_tab(Ti1,p)
        d1 = dij_tab(Ti2,p)
        Dval = d0 + (d1-d0)*Tdiff
        invD = 1.d0 / Dval
        Dm_den(i) = Dm_den(i) + Xi(j)*invD   ! Wilke denominator (D_ij shared by i and j)
        Dm_den(j) = Dm_den(j) + Xi(i)*invD
        Dsum(i)   = Dsum(i) + Dval           ! running sum for the near-pure fallback
        Dsum(j)   = Dsum(j) + Dval
      enddo
    enddo

    ! Mixture-averaged numerator. Two literature forms share the same Wilke denominator
    ! Dm_den(s) = sum_{j/=s} X_j/D_sj; they differ only in the numerator:
    !   (1 - X_s)  Curtiss-Hirschfelder, mole-fraction form  -- ACTIVE below
    !   (1 - Y_s)  Chemkin/Kee, mass-fraction form (== Cantera mix_diff_coeffs)
    ! with Y_s = rhoi(s)/rho. The two diverge by ~10-20% per species in light/heavy
    ! mixtures (light species diffuse faster under the (1-Y_s) form). To match the
    ! Chemkin/Cantera standard instead, swap the active lines for the commented ones.
    do s = 1, ns
      if (1.d0 - Xi(s) < 1.d-10) then
        ! near-pure cell: D_s is ill-defined (0/0) but barely matters since grad(Y_s)
        ! is tiny and the flux is closed by the mass-conservation correction.
        ! Fall back to the mean binary diffusivity of species s.
        Dm(s) = Dsum(s) / dble(ns-1)
      else
        Dm(s) = (1.d0 - Xi(s)) / Dm_den(s)             ! (1 - X_s)  Curtiss-Hirschfelder [active]
        ! Dm(s) = (1.d0 - rhoi(s)/rho) / Dm_den(s)     ! (1 - Y_s)  Chemkin/Kee == Cantera mix_diff_coeffs
      endif
    enddo

    ! Correct from the table reference pressure to the local pressure: D ~ 1/p exactly
    ! (kinetic theory). The factor is uniform, so D_s scales linearly with it.
    Dm(1:ns) = Dm(1:ns) * ( dij_pref / pres )

  endsubroutine co_DS_expr


  pure function f_tab(p,rho,Rtot,s,tab) result(result)
    implicit none
    real(8), intent(in) :: rho, p, Rtot, tab(Tmin:Tmax,ns)
    integer, intent(in) :: s
    real(8) :: result
    real(8) :: T
    T = p/(Rtot*rho)
    ! chiamata alla funzione di interpolazione delle proprietà di tabella
    ! le proprietà per ora dipendono solo dalla temperatura, ma in generale
    ! possono anche dipendere dalla densità, motivo per cui in input alla funzione
    ! è anche data la variabile "ro"
    result = f_tabT(T,s,tab)
  endfunction f_tab


  pure function f_tabT(T,sp,tab) result(result)
    implicit none
    real(8), intent(in) :: T, tab(Tmin:Tmax,ns)
    integer, intent(in) :: sp
    real(8) :: result
    integer :: Tint(2)
    real(8) :: Tdiff, Tc

    ! Clamp to table range to protect against overshoots
    Tc = max(dble(Tmin), min(T, dble(Tmax-1)))
    Tint(1) = idint(Tc); Tint(2) = Tint(1)+1
    Tdiff = Tc-Tint(1)
    result = f_tabT_expr(sp,tab,Tint,Tdiff)

  endfunction f_tabT


  pure function f_tabT_expr(sp,tab,Tint,Tdiff) result(result)
    implicit none
    real(8), intent(in) :: Tdiff, tab(Tmin:Tmax,ns)
    integer, intent(in) :: sp, Tint(2)
    real(8) :: result
    real(8) :: Vij,Viij
    integer :: Ti1, Ti2

    ! Clamp indices to valid range
    Ti1 = max(Tmin, min(Tint(1), Tmax))
    Ti2 = max(Tmin, min(Tint(2), Tmax))
    Vij=tab(Ti1,sp)
    Viij=tab(Ti2,sp)
    result = Vij+(Viij-Vij)*Tdiff

  endfunction f_tabT_expr


  ! Real fluid properties interpolation function.
  ! The input variables are pressure and enthalpy, the output variable is the one stored in the table.
  ! Outside the tables it continues the plane of the nearest cell, and never reads
  ! beyond their nodes: ask inside_fluid_tables whether the value can be trusted.
  pure function ph2vars ( p, h, tab2D ) result(result)
    implicit none

    ! pressure-entalpy tabulation to have wanted variables 
    real(8), intent(in) :: p, h
    real(8),intent(in) :: tab2D(0:, 0:)
    real(8) :: result
    ! Local variables
    integer :: i,j
    real(8) :: Vij, Viij, Vijj, Viijj
    real(8) :: A, B, C, D
    real(8) :: dist_p, dist_h

    i = table_cell( (p - pmin) / deltap, ubound(tab2D,1) )
    j = table_cell( (h - hmin) / deltah, ubound(tab2D,2) )

    Vij   = tab2D ( i   , j   )
    Viij  = tab2D ( i+1 , j   )
    Vijj  = tab2D ( i   , j+1 )
    Viijj = tab2D ( i+1 , j+1 )

    A = Vij
    B = ( Viij - Vij ) / deltap
    C = ( Vijj - Vij ) / deltah 
    D = ( Vij + Viijj - Viij - Vijj ) / ( deltap * deltah )

    dist_p = p - pmin - i*deltap
    dist_h = h - hmin - j*deltah

    result = A + B*dist_p + C*dist_h + D*dist_p*dist_h

  endfunction ph2vars


  !> The cell, 0 .. n-1, of a table of nodes 0 .. n that holds the position x (in cells); the first or the last one
  !> when x is outside. In 64 bits, as a state gone wrong can be more than 2**31 cells away; for a value that is not a
  !> number the conversion gives any integer, and the bounds still hold.
  elemental function table_cell ( x, n ) result(i)
    implicit none
    real(8), intent(in) :: x
    integer, intent(in) :: n
    integer :: i
    i = int( max( 0_8, min( int(n-1,8), int(x,8) ) ) )
  endfunction table_cell


  !> True when (p, h) is within the real-fluid tables, edges included; false for a value that is not a number, and
  !> when no table is loaded.
  pure logical function inside_fluid_tables ( p, h ) result(inside)
    implicit none
    real(8), intent(in) :: p, h
    ! exponent of a double all ones: infinite or not a number. By its bits, as -ffast-math drops the usual tests
    integer(8), parameter :: ones = 2047_8
    inside = .false.
    if (.not. allocated(rho_tab)) return
    if (ibits(transfer(p, 0_8), 52, 11) == ones .or. ibits(transfer(h, 0_8), 52, 11) == ones) return
    inside = p >= pmin .and. p <= pmin + ubound(rho_tab,1)*deltap .and. &
             h >= hmin .and. h <= hmin + ubound(rho_tab,2)*deltah
  endfunction inside_fluid_tables


  ! Interpolate enthalpy at (p, T) from inverse table h_tab2D.
  ! T grid is uniform per-row (Tmin2(i), deltaT(i)), p grid is uniform global.
  ! Interpolate in T on rows i and i+1 separately, then in p.
  ! Outside the table it continues the nearest cell, as ph2vars.
  pure function pT2h ( p, T ) result(result)
    implicit none
    real(8), intent(in) :: p, T
    real(8) :: result
    integer :: i, j_lo, j_hi                       ! bracketing indices (j_lo/j_hi use row-specific T grids)
    real(8) :: alpha_p, alpha_T_lo, alpha_T_hi     ! fractional positions in [0,1] within each interval
    real(8) :: h_lo, h_hi                          ! enthalpy at (p_i, T) and (p_{i+1}, T)

    i       = table_cell( (p - pmin) / deltap, ubound(h_tab2D,1) )
    alpha_p = (p - pmin - i*deltap) / deltap

    j_lo       = table_cell( (T - Tmin2(i)) / deltaT(i), ubound(h_tab2D,2) )
    alpha_T_lo = (T - Tmin2(i) - j_lo*deltaT(i)) / deltaT(i)
    h_lo = (1.d0 - alpha_T_lo) * h_tab2D(i, j_lo) + alpha_T_lo * h_tab2D(i, j_lo+1)

    j_hi       = table_cell( (T - Tmin2(i+1)) / deltaT(i+1), ubound(h_tab2D,2) )
    alpha_T_hi = (T - Tmin2(i+1) - j_hi*deltaT(i+1)) / deltaT(i+1)
    h_hi = (1.d0 - alpha_T_hi) * h_tab2D(i+1, j_hi) + alpha_T_hi * h_tab2D(i+1, j_hi+1)

    result = (1.d0 - alpha_p) * h_lo + alpha_p * h_hi
  endfunction pT2h


  ! Build the species-contiguous transposed companions from the freshly-loaded
  ! (T, species) tables. Called once after the thermo+transport loaders (either
  ! the ideal-gas ORION path or the legacy reader). An explicit element copy --
  ! tabT(s,T) = tab(T,s) -- so it is trivially correct and the hot loops that read
  ! tabT get identical values to the originals (bit-identical), just unit-stride.
  !> The thermo pair (cp_tab/h_tab) and the transport pair (mi_tab/k_tab) come
  !> from two independent loaders -- read_idealgas_thermo and
  !> read_idealgas_transport -- and an inviscid run loads only the first, so the
  !> two groups are guarded separately.  Safe to call more than once: each group
  !> is rebuilt from whatever is currently allocated.
  subroutine build_transposed_tables()
    implicit none
    integer :: s, T

    if (allocated(cp_tab) .and. allocated(h_tab)) then
      if (allocated(cp_tabT)) deallocate(cp_tabT, h_tabT)
      allocate(cp_tabT(1:ns, Tmin:Tmax))
      allocate(h_tabT, mold=cp_tabT)
      do T = Tmin, Tmax
        do s = 1, ns
          cp_tabT(s,T) = cp_tab(T,s)
          h_tabT (s,T) = h_tab (T,s)
        end do
      end do
    end if

    if (allocated(mi_tab) .and. allocated(k_tab)) then
      if (allocated(mi_tabT)) deallocate(mi_tabT, k_tabT)
      allocate(mi_tabT(1:ns, Tmin:Tmax))
      allocate(k_tabT, mold=mi_tabT)
      do T = Tmin, Tmax
        do s = 1, ns
          mi_tabT(s,T) = mi_tab(T,s)
          k_tabT (s,T) = k_tab (T,s)
        end do
      end do
    end if

  end subroutine build_transposed_tables

endmodule FLINT_Lib_Thermodynamic
