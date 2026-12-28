
!> \author Marco Grossi and Andrea Giacomi
!> \date 2026
program test
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  implicit none
  real(8) :: p_, h_
  real(8) :: p_test, T_test, h_test, T_back
  real(8) :: T_min_global, T_max_global
  real(8) :: err_max, err_curr
  integer :: err, i_test, Np_tab, Nh_tab, i_valid, ii
  integer :: n_nonfinite, n_uncovered
  integer :: n_bounds = 0   ! failed checks at the edges of the tables
  real(8), parameter :: err_max_tol = 0.5d0   ! [K], max |T(p, h(p, T)) - T| of the round trip

  ! Load data
  FLINT_phase_prefix = ''
  err = read_realfluid_thermo('INPUT/')
  write(*,*) 'Error code from reading real fluid thermo:    ', err
  if (err /= 0) stop 1
  err = read_realfluid_transport('INPUT/')
  write(*,*) 'Error code from reading real fluid transport: ', err
  if (err /= 0) stop 1

  ! Write tables size and range
  write(*,*) 'Real fluid thermo tables loaded with size:    ', size(rho_tab,1), size(rho_tab,2)
  write(*,*) 'Real fluid transport tables loaded with size: ', size(mi_tab2D,1), size(mi_tab2D,2)
  write(*,*) ''
  write(*,*) 'Pressure range: ', pmin*1e-5, ' bar, to ', pmin*1e-5 + (size(rho_tab,1)-1)*deltap*1e-5, ' bar, delta ', deltap*1e-5, ' bar'
  write(*,*) 'Enthalpy range: ', hmin, ' J/kg, to ', hmin + (size(rho_tab,2)-1)*deltah, ' J/kg, delta ', deltah, ' J/kg'
  write(*,*) ''

  ! Test interpolation function works
  p_ = 100.0d5
  h_ = 1.0d5
  write(*,*) ''
  write(*,*) 'Testing real fluid thermo properties at p = ', p_, ' Pa and h = ', h_, ' J/kg'
  write(*,*) 'Density: ', ph2vars(p_,h_,rho_tab), ' kg/m^3'
  write(*,*) 'Temperature: ', ph2vars(p_, h_, T_tab), ' K'
  write(*,*) 'Viscosity:    ', ph2vars(p_, h_, mi_tab2D), ' Pa*s'
  write(*,*) 'Conductivity: ', ph2vars(p_, h_, k_tab2D), ' W/(m*K)'


  ! Test ph2pT: build inverse table (p, T) -> h
  write(*,*) ''
  err = ph2pT()
  write(*,*) 'Error code from ph2pT: ', err
  if (err >= 1) then
    write(*,*) 'Fatal error from ph2pT, skipping validation tests'
    stop 1
  end if

  Np_tab = ubound(T_tab, 1)
  Nh_tab = ubound(T_tab, 2)

  T_min_global = minval( max(Tmin2(0:Np_tab-1), Tmin2(1:Np_tab)) )
  T_max_global = maxval( min(Tmin2(0:Np_tab-1) + Nh_tab*deltaT(0:Np_tab-1), &
                             Tmin2(1:Np_tab)   + Nh_tab*deltaT(1:Np_tab)) )

  write(*,'(A4,A12,A12,A18,A14,A14)') '  k ', '  T_in [K] ', '  p [bar] ', '  h = pT2h [J/kg]', '  T_back [K]', '  err [K]'

  err_max = 0.0d0
  n_nonfinite = 0   ! a NaN round trip never raises err_max: counted apart
  n_uncovered = 0   ! no row pair contains T_test: p_test would be below the tables
  do i_test = 0, 10
    T_test = T_min_global + (T_max_global - T_min_global) * dble(i_test) / 10.0d0

    ! find a row pair (i_valid, i_valid+1) whose T-ranges both contain T_test
    i_valid = -1
    do ii = 0, Np_tab - 1
      if (T_test >= Tmin2(ii)   .and. T_test <= Tmin2(ii)   + Nh_tab*deltaT(ii)   .and. &
          T_test >= Tmin2(ii+1) .and. T_test <= Tmin2(ii+1) + Nh_tab*deltaT(ii+1)) then
        i_valid = ii
        exit
      end if
    end do
    if (i_valid < 0) n_uncovered = n_uncovered + 1

    p_test = pmin + (dble(i_valid) + 0.5d0) * deltap   ! midpoint between p_{i_valid} and p_{i_valid+1}
    h_test = pT2h(p_test, T_test)
    T_back = ph2vars(p_test, h_test, T_tab)
    err_curr = T_back - T_test
    if (.not. ieee_is_finite(err_curr)) n_nonfinite = n_nonfinite + 1
    if (abs(err_curr) > err_max) err_max = abs(err_curr)
    write(*,'(I4,F12.2,F12.2,ES18.5,F14.4,ES14.3)') i_test, T_test, p_test*1.d-5, h_test, T_back, err_curr
  end do
  write(*,'(A,ES12.3,A)') ' Max round-trip error: ', err_max, ' K'

  call check_bounds()

  ! regression guard (CTest): 1.6e-1 K on test/thermo/INPUT, near 320 K
  if (n_nonfinite > 0 .or. n_uncovered > 0) then
    write(*,'(A,I0,A,I0,A)') ' Verdict -> fail (', n_nonfinite, ' non-finite round trips, ', n_uncovered, &
      ' temperatures outside the rows of the tables)'
    stop 1
  endif
  if (.not. (err_max <= err_max_tol)) then
    write(*,'(A,ES9.2,A)') ' Verdict -> fail (round-trip error above ', err_max_tol, ' K)'
    stop 1
  endif
  if (n_bounds > 0) then
    write(*,'(A,I0,A)') ' Verdict -> fail (', n_bounds, ' checks at the edges of the tables)'
    stop 1
  endif
  write(*,'(A)') ' Verdict -> pass'

contains

  !> At the edges of the tables ph2vars and pT2h give the nodes; outside they continue the nearest cell, without reading
  !> beyond the tables, however far the state is; inside_fluid_tables tells the two apart.
  subroutine check_bounds()
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    real(8) :: pmax, hmax, nan, x
    integer :: n, m
    n = ubound(T_tab,1); m = ubound(T_tab,2)
    pmax = pmin + n*deltap; hmax = hmin + m*deltah
    nan = ieee_value(1d0, ieee_quiet_nan)

    call check('corners of the table', same(ph2vars(pmin, hmin, T_tab), T_tab(0,0)) .and. &
      same(ph2vars(pmax, hmin, T_tab), T_tab(n,0)) .and. same(ph2vars(pmin, hmax, T_tab), T_tab(0,m)) .and. &
      same(ph2vars(pmax, hmax, T_tab), T_tab(n,m)))
    call check('one cell below and above', &
      same(ph2vars(pmin - deltap, hmin, T_tab), 2*T_tab(0,0) - T_tab(1,0)) .and. &
      same(ph2vars(pmax + deltap, hmin, T_tab), 2*T_tab(n,0) - T_tab(n-1,0)) .and. &
      same(ph2vars(pmin, hmin - deltah, T_tab), 2*T_tab(0,0) - T_tab(0,1)) .and. &
      same(ph2vars(pmin, hmax + deltah, T_tab), 2*T_tab(0,m) - T_tab(0,m-1)))
    call check('far away (1e6 cells)', &
      same(ph2vars(pmax + 1d6*deltap, hmin, T_tab), T_tab(n,0) + 1d6*(T_tab(n,0) - T_tab(n-1,0))) .and. &
      same(ph2vars(pmin, hmin - 1d6*deltah, T_tab), T_tab(0,0) - 1d6*(T_tab(0,1) - T_tab(0,0))))
    call check('pT2h at the edges and outside', same(pT2h(pmin, Tmin2(0)), h_tab2D(0,0)) .and. &
      same(pT2h(pmin, Tmin2(0) + m*deltaT(0)), h_tab2D(0,m)) .and. &
      same(pT2h(pmin, Tmin2(0) + (m+1)*deltaT(0)), 2*h_tab2D(0,m) - h_tab2D(0,m-1)) .and. &
      same(pT2h(pmax, Tmin2(n)), h_tab2D(n,0)))
    ! only that they return: an index out of the tables would stop a build with -fcheck=bounds
    x = ph2vars(1d300, -1d300, T_tab) + ph2vars(nan, nan, T_tab) + pT2h(1d300, 1d300) + pT2h(nan, nan)
    write(*,'(A,ES10.2)') ' states of 1e300 and not a number: read inside the tables, ', x
    call check('inside_fluid_tables', inside_fluid_tables(pmin, hmin) .and. &
      inside_fluid_tables(pmin + 0.5d0*n*deltap, hmin + 0.5d0*m*deltah) .and. &
      .not. inside_fluid_tables(pmin - 1d-3*deltap, hmin) .and. .not. inside_fluid_tables(pmax + 1d-3*deltap, hmin) .and. &
      .not. inside_fluid_tables(pmin, hmin - 1d-3*deltah) .and. .not. inside_fluid_tables(pmin, hmax + 1d-3*deltah) .and. &
      .not. inside_fluid_tables(nan, hmin) .and. .not. inside_fluid_tables(pmin, nan))
  end subroutine check_bounds

  pure logical function same(a, b)
    real(8), intent(in) :: a, b
    same = abs(a - b) <= 1d-9*abs(b)
  end function same

  subroutine check(what, ok)
    character(*), intent(in) :: what
    logical, intent(in) :: ok
    write(*,'(3A)') merge(' [ok]   ', ' [FAIL] ', ok), 'edges of the tables: ', what
    if (.not. ok) n_bounds = n_bounds + 1
  end subroutine check


end program test