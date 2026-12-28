! test-nozzle: a rocket nozzle in chemical equilibrium, against Cantera (reference/ZK-nozzle.dat, test-equilCXX).
!
! CEA_solve finds the equilibrium at constant internal energy and volume, and this is all that a nozzle needs: the gas of
! the chamber expands in small steps, each at fixed composition and entropy, and after each one CEA_solve brings it to
! equilibrium at the energy and volume that it has. As the steps get smaller the entropy stays that of the chamber.
! The velocity comes from the total enthalpy, the speed of sound from the pressure and density of neighbouring steps, and
! the area from the mass flow. The same expansion without CEA_solve is the frozen flow.
!
! Checks, for the two flows: pressure, temperature, velocity, speed of sound and area ratio at the 24 densities of the
! reference, and the entropy along the nozzle. Writes nozzle/FLINT-nozzle.dat, for the figures.
program test_nozzle
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  use FLINT_CEA_setup,  only: CEA_initialize_global
  use FLINT_CEA_solver, only: CEA_solve
  implicit none
  integer, parameter      :: nstation = 24, every = 250, n = nstation*every   ! steps of the expansion
  real(kind=8), parameter :: rho_c = 6.5d0, of = 3.2d0, expansion = 500d0     ! chamber density, O2/CH4, density ratio
  real(kind=8), parameter :: tol = 2d-4                                       ! relative
  character(len=11), parameter :: flow(2) = ['equilibrium', 'frozen     ']
  character(len=14), parameter :: name(5) = ['pressure      ', 'temperature   ', 'velocity      ', 'speed of sound', &
                                             'area ratio    ']
  ! along the nozzle, for each flow: pressure, temperature, velocity, speed of sound, area ratio
  real(kind=8) :: x(0:n,5,2), rho(0:n), ds(2)
  integer :: err, i, k, u, nfail = 0

  err = read_idealgas_thermo('../../database/ZK/')
  if (err /= 0) error stop 'cannot load the thermodynamic data of ZK'
  call CEA_initialize_global()

  rho = [(rho_c*expansion**(-real(i, kind=8)/n), i = 0, n)]
  do k = 1, 2
    call expand(k == 1, x(:,:,k), ds(k))
  enddo

  call execute_command_line('mkdir -p nozzle/')
  open(newunit=u, file='nozzle/FLINT-nozzle.dat', status='replace', recl=512)
  write(u,'(A)') '# test-nozzle: ZK, nozzle from a chamber at O2/CH4 = 3.2; SI units; eq: in equilibrium, fr: frozen'
  write(u,'(A)') '# rho p_eq T_eq u_eq a_eq area_eq p_fr T_fr u_fr a_fr area_fr'
  do i = every/10, n, every/10
    write(u,'(11(ES16.9,1X))') rho(i), x(i,:,1), x(i,:,2)
  enddo
  close(u)

  ! A NaN is recognised by its bits: the comparisons below may miss it (-ffast-math)
  do k = 1, 2
    do i = 1, n
      if (any(ibits(transfer(x(i,:,k), [0_8]), 52, 11) == 2047_8)) then
        write(*,'(A,I0)') ' [FAIL] '//trim(flow(k))//': not a number at step ', i
        nfail = nfail + 1
        exit
      endif
    enddo
  enddo
  call check_reference()
  do k = 1, 2
    call report(trim(flow(k))//': entropy along the nozzle', ds(k), tol)
  enddo

  if (nfail > 0) stop 1

contains

  !> The flow at the densities rho; ds: the largest change of the entropy, relative
  subroutine expand(equilibrium, x, ds)
    logical, intent(in)       :: equilibrium
    real(kind=8), intent(out) :: x(0:n,5), ds
    real(kind=8) :: Y(ns), T, T_new, s0, h0, volume
    integer :: i, status

    ! The chamber: methane and oxygen at 1000 K burn at constant volume
    Y = 0d0
    Y(findloc(species_names, 'O2',  dim=1)) = of/(of + 1d0)
    Y(findloc(species_names, 'CH4', dim=1)) = 1d0/(of + 1d0)
    call CEA_solve(1000d0, Y*rho(0), T, Y, status)
    if (status /= 0) error stop 'no equilibrium in the chamber'
    s0 = entropy(rho(0), T, Y)
    h0 = enthalpy(T, Y)
    x(0,:) = 0d0
    x(0,1:2) = [rho(0)*f_Rtot(Y)*T, T]

    ds = 0d0
    do i = 1, n
      volume = rho(i-1)/rho(i)
      T_new = T*volume**(-(gam(T, Y) - 1d0)/2d0)          ! half a step, for the mean ratio of specific heats
      T = T*volume**(-(gam(T_new, Y) - 1d0))              ! same entropy and composition
      if (equilibrium) then
        call CEA_solve(T, Y*rho(i), T_new, Y, status)     ! same energy and volume
        if (status /= 0) error stop 'no equilibrium in the nozzle'
        T = T_new
      endif
      x(i,1) = rho(i)*f_Rtot(Y)*T
      x(i,2) = T
      x(i,3) = sqrt(2d0*(h0 - enthalpy(T, Y)))
      ds = max(ds, abs(entropy(rho(i), T, Y)/s0 - 1d0))
    enddo

    do i = 1, n - 1
      x(i,4) = sqrt((x(i+1,1) - x(i-1,1))/(rho(i+1) - rho(i-1)))
    enddo
    x(n,4) = 2d0*x(n-1,4) - x(n-2,4)
    x(1:,5) = maxval(rho(1:)*x(1:,3))/(rho(1:)*x(1:,3))
  end subroutine expand

  !> Ratio of specific heats, frozen
  real(kind=8) function gam(T, Y)
    real(kind=8), intent(in) :: T, Y(:)
    gam = f_gamma(Y, f_Rtot(Y)*T, 1d0, f_Rtot(Y))
  end function gam

  !> Enthalpy of the mixture, J/kg
  real(kind=8) function enthalpy(T, Y)
    real(kind=8), intent(in) :: T, Y(:)
    integer :: j
    enthalpy = sum([(Y(j)*f_tabT(T, j, h_tab), j = 1, ns)])
  end function enthalpy

  !> Entropy of the mixture, J/(kg K): the tables are at 1 atm
  real(kind=8) function entropy(rho, T, Y)
    real(kind=8), intent(in) :: rho, T, Y(:)
    integer :: j
    entropy = 0d0
    do j = 1, ns
      if (Y(j) > 1d-30) entropy = entropy + Y(j)*(f_tabT(T, j, s_tab) - Ri_tab(j)*log(rho*Y(j)*Ri_tab(j)*T/101325d0))
    enddo
  end function entropy

  subroutine check_reference()
    real(kind=8) :: r, xr(5,2), error(5,2)
    character(len=256) :: line
    integer :: u, ios, i, j, k
    open(newunit=u, file='reference/ZK-nozzle.dat', status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write(*,'(A)') ' [FAIL] no reference reference/ZK-nozzle.dat (test-equilCXX ZK-nozzle)'
      nfail = nfail + 1
      return
    endif
    error = 0d0; j = 0
    do
      read(u,'(A)',iostat=ios) line
      if (ios /= 0) exit
      if (line(1:1) == '#') cycle
      j = j + 1
      if (j > nstation) exit
      read(line,*) r, xr
      i = j*every
      if (abs(rho(i)/r - 1d0) > 1d-9) then
        write(*,'(A,I0,A)') ' [FAIL] state ', j, ' of the reference has another density'
        nfail = nfail + 1
      endif
      error = max(error, abs(x(i,:,:)/xr - 1d0))
    enddo
    close(u)
    if (j /= nstation) then
      write(*,'(A,I0,A)') ' [FAIL] the reference should have ', nstation, ' states'
      nfail = nfail + 1
    endif
    do k = 1, 2
      do i = 1, 5
        call report(trim(flow(k))//': '//trim(name(i))//' = Cantera', error(i,k), tol)
      enddo
    enddo
  end subroutine check_reference

  subroutine report(what, error, tol)
    character(len=*), intent(in) :: what
    real(kind=8), intent(in)     :: error, tol
    if (error <= tol) then
      write(*,'(A,ES8.1,A,ES8.1,A)') ' [ok]   '//what//' (', error, ' <= ', tol, ')'
    else
      write(*,'(A,ES8.1,A,ES8.1)')   ' [FAIL] '//what//': ', error, ' > ', tol
      nfail = nfail + 1
    endif
  end subroutine report

end program test_nozzle
