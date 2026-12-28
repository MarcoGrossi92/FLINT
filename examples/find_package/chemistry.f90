! Chemical source terms and a constant-volume reactor, from an installed FLINT and the ODE solver OSLO that it brings.
!
!   chemistry <folder of the mechanism WD>
!
! The expected values do not come from FLINT: the source terms from the rate law of WD.yaml, the final temperature of
! the reactor from Cantera (test/batch/reference/WD.dat in FLINT's repository).
program chemistry
  use FLINT_Load_ThermoTransport, only: read_idealgas_thermo
  use FLINT_Load_Chemistry,       only: read_chemistry
  use FLINT_Lib_Thermodynamic,    only: ns, species_names, Ri_tab
  use FLINT_Lib_Chemistry_wdot,   only: Assign_Mechanism, chemistry_source
  use FLINT_Lib_Chemistry_rhs,    only: rhs_native, jac_native, set_analytical_jacobian, IJAC_chem
  use oslo,                       only: setup_odesolver, run_odesolver
  implicit none
  character(len=512)   :: folder
  character(len=64)    :: mech_name
  real(8), allocatable :: Y(:), rhoi(:), wdot(:), Z(:), rtol(:), atol(:)
  real(8)              :: t0, t1
  integer              :: err
  logical              :: ok

  call get_command_argument(1, folder)
  if (read_idealgas_thermo(trim(folder)) /= 0) error stop 'cannot load the thermodynamic data'
  if (read_chemistry(trim(folder), mech_name) /= 0) error stop 'cannot load the chemistry'
  call Assign_Mechanism(mech_name)            ! the compiled routine of the mechanism

  allocate(Y(ns), rhoi(ns), wdot(ns), Z(ns+1), rtol(ns+1), atol(ns+1))
  Y = 0d0
  Y(species('CH4')) = 0.2d0
  Y(species('O2'))  = 0.8d0
  ok = .true.

  ! 1. The source terms at 1500 K and 1 atm
  rhoi = 101325d0/(sum(Y*Ri_tab)*1500d0)*Y
  call chemistry_source(rhoi, 1500d0, wdot)
  call check('source of CH4 [kg/(m3 s)]', wdot(species('CH4')), -214.761755d0, 1d-4)
  call check('source of O2  [kg/(m3 s)]', wdot(species('O2')),  -642.518230d0, 1d-4)
  call check('source of H2O [kg/(m3 s)]', wdot(species('H2O')), 482.320391d0, 1d-4)
  call check('source of CO  [kg/(m3 s)]', wdot(species('CO')),  374.959594d0, 1d-4)

  ! 2. The reactor from 1000 K and 1 bar, for 8 ms: the unknowns are the partial densities and the temperature
  Z(1:ns) = 1d5/(sum(Y*Ri_tab)*1000d0)*Y
  Z(ns+1) = 1000d0
  rtol = 1d-7
  atol = 1d-12
  call setup_odesolver(N=ns+1, solver='H-radau5', RT=rtol, AT=atol)
  call set_analytical_jacobian(.true.)
  t0 = 0d0
  t1 = 8d-3
  call run_odesolver(ns+1, t0, t1, Z, rhs_native, jac_native, IJAC_chem, err)
  call check('T after 8 ms  [K]        ', Z(ns+1), 6261.350020d0, 1d-3)

  if (.not. ok) error stop 1

contains

  integer function species(name)
    character(*), intent(in) :: name
    species = findloc(species_names, name, dim=1)
    if (species == 0) error stop 'a species is missing in the mechanism'
  end function species

  subroutine check(name, value, expected, tolerance)
    character(*), intent(in) :: name
    real(8), intent(in)      :: value, expected, tolerance
    logical                  :: good
    good = abs(value - expected) <= tolerance*abs(expected)
    print '(a,2(a,f14.6))', merge('[PASS] ', '[FAIL] ', good), name//' = ', value, '   expected ', expected
    ok = ok .and. good
  end subroutine check

end program chemistry
