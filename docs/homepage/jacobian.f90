! The Jacobian of a mechanism at half of the temperature rise of its batch reactor, for the documentation's homepage
! (update_data.py compiles and runs it):
!
!   jacobian <folder of the mechanism> <end time [s]> <pressure [Pa]> <temperature [K]> <species> <Y> [<species> <Y> ...]
!
! Output: the state (time, temperature), the species, then one row d(omegadot_i)/d(rho_j) [1/s] for each species i
program jacobian
  use oslo
  use FLINT_Load_ThermoTransport, only: read_idealgas_thermo
  use FLINT_Load_Chemistry,       only: read_chemistry
  use FLINT_Lib_Thermodynamic,    only: ns, species_names, Ri_tab
  use FLINT_Lib_Chemistry_wdot,   only: Assign_Mechanism, chemistry_jacobian
  use FLINT_Lib_Chemistry_rhs,    only: rhs_native, jac_native, IJAC_chem, set_analytical_jacobian
  implicit none
  integer, parameter   :: nsteps = 4000
  character(len=256)   :: arg, folder
  character(len=64)    :: mech
  real(8), allocatable :: Y(:), Z(:), Zend(:), tol(:), dwdr(:,:), dwdT(:)
  real(8) :: tend, p, T0, t1, t2
  integer :: i, k, err

  call get_command_argument(1, folder)
  call get_command_argument(2, arg); read(arg,*) tend
  call get_command_argument(3, arg); read(arg,*) p
  call get_command_argument(4, arg); read(arg,*) T0
  if (read_idealgas_thermo(trim(folder)) /= 0) error stop 'cannot load the thermodynamic data'
  if (read_chemistry(trim(folder), mech) /= 0) error stop 'cannot load the chemistry'
  call Assign_Mechanism(mech)
  if (.not. associated(chemistry_jacobian)) error stop 'the mechanism has no analytical Jacobian'
  call set_analytical_jacobian(.true.)

  allocate(Y(ns), Z(ns+1), Zend(ns+1), tol(ns+1), dwdr(ns,ns), dwdT(ns))
  Y = 0d0
  do k = 5, command_argument_count(), 2
    call get_command_argument(k, arg)
    i = findloc(species_names(1:ns) == arg, .true., dim=1)
    if (i == 0) error stop 'species not in the mechanism'
    call get_command_argument(k+1, arg); read(arg,*) Y(i)
  end do

  tol = 1d-8
  call setup_odesolver(N=ns+1, solver='H-radau5', RT=tol, AT=1d-3*tol)
  call start(Zend)
  t1 = 0d0; t2 = tend
  call run_odesolver(ns+1, t1, t2, Zend, rhs_native, jac_native, IJAC_chem, err)
  if (err < 0) error stop 'the integration failed'
  call start(Z)
  do k = 1, nsteps
    t1 = tend*(k-1)/nsteps; t2 = tend*k/nsteps
    call run_odesolver(ns+1, t1, t2, Z, rhs_native, jac_native, IJAC_chem, err)
    if (err < 0) error stop 'the integration failed'
    if (Z(ns+1) > 0.5d0*(T0 + Zend(ns+1))) exit
  end do

  dwdr = 0d0; dwdT = 0d0
  call chemistry_jacobian(Z(1:ns), Z(ns+1), dwdr, dwdT)
  write(*,'(2es16.7)') tend*k/nsteps, Z(ns+1)
  write(*,'(*(a,1x))') (trim(species_names(i)), i = 1, ns)
  do i = 1, ns
    write(*,'(*(es12.4))') dwdr(i,:)
  end do

contains

  subroutine start(state)
    real(8), intent(out) :: state(:)
    state(1:ns) = Y*p/(sum(Y*Ri_tab(1:ns))*T0)
    state(ns+1) = T0
  end subroutine start

end program jacobian
