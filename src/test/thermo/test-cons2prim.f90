!> \brief cons2prim inverts prim2cons to round-off (issue #18).
!>
!> For three mixtures of the WD mechanism (CH4/O2 at stoichiometry, whose static energy crosses zero inside the
!> table; burnt CO2/H2O, whose energy is large and negative; pure O2) and temperatures over the whole table, from
!> 0.3 K (the bin of the 0 K node the loader adds) to 14945 K, the conservative state of (rho_i, u, p) is turned back into primitives from several first guesses of the temperature:
!>   - the temperature recovered from the pressure equals the original one to 1e-12 of T + |e|/cv: the energy holds T
!>     only to its own round-off, |e| eps / cv, which near 0 K is the larger term;
!>   - prim2cons of the result gives back the energy of the conservative state to 1e-12 of rho*(|e| + cp*T).
!> The Newton iteration of FLINT 2.1.0 (stop at 1e-6 of e, slope cp - R) is run on the same states for comparison:
!> its largest errors are printed, not tested: over every guess, and from a guess half a kelvin off at T >= 200 K.
program test_cons2prim
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  implicit none
  integer, parameter :: nmix = 3, nguess = 4
  real(8), parameter :: tol = 1d-12
  real(8), parameter :: Tlow(6) = [0.3d0, 0.7d0, 1.5d0, 3.2d0, 9.6d0, 27.4d0]
  real(8) :: Y(5,nmix), rhoi(5), prim(9), cons(9), prim2(9), cons2(9)
  real(8) :: rho, Rgas, T, T2, Told, estat, cpm, scale, err_T, err_e, guesses(nguess)
  real(8) :: worst_T, worst_e, worst_T_old, worst_e_old, near_T_old, near_e_old
  character(len=20) :: names(nmix)
  integer :: err, m, k, g, n_near_zero, n_states, failures

  err = read_idealgas_thermo('../../database/WD/')
  if (err /= 0) error stop 'test-cons2prim: the WD thermo tables could not be read'
  if (ns /= 5) error stop 'test-cons2prim: WD should have 5 species'

  ! CH4 O2 CO2 H2O CO, mass fractions
  Y(:,1) = [0.2d0, 0.8d0, 0d0, 0d0, 0d0];     names(1) = 'CH4/O2 stoichiometric'
  Y(:,2) = [0d0, 0d0, 0.55d0, 0.45d0, 0d0];   names(2) = 'burnt CO2/H2O'
  Y(:,3) = [0d0, 1d0, 0d0, 0d0, 0d0];         names(3) = 'pure O2'

  failures = 0
  do m = 1, nmix
    rhoi = 2.5d0*Y(:,m)                     ! rho = 2.5 kg/m3
    rho = sum(rhoi)
    Rgas = f_Rtot(rhoi)
    worst_T = 0d0; worst_e = 0d0; worst_T_old = 0d0; worst_e_old = 0d0; near_T_old = 0d0; near_e_old = 0d0
    n_near_zero = 0; n_states = 0
    do k = -6, 2040
      if (k < 0) then                                  ! the bins from 0 K: 0.3, 0.7, 1.5, 3.2, 9.6, 27.4 K
        T = Tlow(k+7)
      else
        T = 50d0 + 7.3d0*k + 0.37d0*mod(k,7)          ! 50 .. 14945 K, off the nodes
      end if
      prim(1:5) = rhoi
      prim(6:8) = [120d0, -45d0, 30d0]
      prim(9) = rho*Rgas*T
      cons(1:9) = 0d0
      cons(1:9) = prim2cons(prim(1:9))
      estat = E(prim(9),rhoi)
      cpm = f_cp(rhoi,T,rho)
      scale = rho*(abs(estat) + cpm*T)
      if (abs(estat) < 1d-2*cpm*T) n_near_zero = n_near_zero + 1
      guesses = [T, 300d0, 14000d0, T+0.5d0]
      do g = 1, nguess
        prim2 = cons2prim(cons, guesses(g))
        T2 = prim2(9)/(rho*Rgas)
        cons2 = prim2cons(prim2)
        err_T = abs(T2-T)/(T + abs(estat)/(cpm-Rgas))   ! T is known to the round-off of e, over cv
        err_e = abs(cons2(9)-cons(9))/scale
        worst_T = max(worst_T, err_T)
        worst_e = max(worst_e, err_e)
        n_states = n_states + 1
        if (err_T > tol .or. err_e > tol) then
          failures = failures + 1
          if (failures <= 10) write(*,'(3A,F10.3,A,F9.2,A,ES10.3,A,ES10.3)') '  FAIL ', &
            trim(names(m)), ' T =', T, ' guess', guesses(g), ': error in T', err_T, &
            ', in energy', err_e
        end if
        ! FLINT 2.1.0, for comparison
        Told = old_newton(cons, guesses(g))
        worst_T_old = max(worst_T_old, abs(Told-T)/T)
        prim2(9) = rho*Rgas*Told
        cons2 = prim2cons(prim2)
        worst_e_old = max(worst_e_old, abs(cons2(9)-cons(9))/scale)
        if (g == nguess .and. T >= 200d0) then   ! the guess of a solver: half a kelvin off, at a physical T
          near_T_old = max(near_T_old, abs(Told-T)/T)
          near_e_old = max(near_e_old, abs(cons2(9)-cons(9))/scale)
        end if
      end do
    end do
    write(*,'(2X,A22,I6,A,I4,A)') names(m), n_states, ' states (', n_near_zero, ' with |e| < 1e-2 cp T)'
    write(*,'(4X,A,2ES10.2)') 'largest error in T, energy:              ', worst_T, worst_e
    write(*,'(4X,A,2ES10.2)') 'largest error in T, energy, FLINT 2.1.0: ', worst_T_old, worst_e_old
    write(*,'(4X,A,2ES10.2)') '  the same, guess T+0.5 K, T >= 200 K:   ', near_T_old, near_e_old
    if (m == 1 .and. n_near_zero == 0) error stop 'test-cons2prim: no state with e near zero in the CH4/O2 sweep'
  end do

  ! out of the table: no temperature gives an energy above e(Tmax-1) (f_tabT holds h constant beyond it), so T is
  ! extrapolated along the end bin, out of [Tmin, Tmax-1], and check_gas_state rejects the state, however small the excess
  rhoi = 2.5d0*Y(:,3); rho = sum(rhoi); Rgas = f_Rtot(rhoi)
  prim(1:5) = rhoi; prim(6:8) = 0d0; prim(9) = rho*Rgas*dble(Tmax-1)
  cons = prim2cons(prim)
  do g = 1, 2
    cons2 = cons
    cons2(9) = cons(9) + rho*merge(2d4, 1d0, g == 1)   ! 20 kJ/kg, then 1 J/kg, above the energy at Tmax-1
    prim2 = cons2prim(cons2, 1000d0)
    call check_gas_state(prim2(1:5), prim2(9), err)
    if (.not. (prim2(9)/(rho*Rgas) > dble(Tmax-1)) .or. err /= 2) then
      write(*,*) ' FAIL an energy above the table gives T =', prim2(9)/(rho*Rgas), ', check_gas_state', err
      failures = failures + 1
    end if
  end do

  if (failures > 0) then
    write(*,'(A,I0,A)') '  test-cons2prim: ', failures, ' failures'
    error stop 1
  end if
  write(*,'(A)') '  test-cons2prim: passed'

contains

  !> The temperature of FLINT 2.1.0's cons2prim
  pure function old_newton(c, Tguess) result(T_iter)
    real(8), intent(in) :: c(9), Tguess
    real(8) :: T_iter, r(5), rh, Rg, en, v, diff_en, p_iter, cv_iter, energy_iter
    integer :: it
    r = c(1:5); rh = sum(r); Rg = f_Rtot(r)
    v = norm2(c(6:8)/rh)
    en = c(9)/rh - 0.5d0*v*v
    diff_en = 1d3; it = 1; T_iter = Tguess
    do while ((abs(diff_en/en) >= 1d-6) .and. (it <= 20))
      p_iter = rh*Rg*T_iter
      cv_iter = f_cp(r,T_iter,rh) - Rg
      energy_iter = E(p_iter,r)
      diff_en = abs(energy_iter-en)
      T_iter = T_iter + (en-energy_iter)/cv_iter
      it = it + 1
    end do
  end function old_newton

end program test_cons2prim
