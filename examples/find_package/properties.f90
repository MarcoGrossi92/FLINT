! Properties of a CH4/O2 mixture at 1500 K and 1 atm, from an installed FLINT.
!
!   properties <folder of the mechanism WD>
!
! The expected values come from the NASA polynomials of WD.yaml, not from FLINT.
program properties
  use FLINT_Load_ThermoTransport, only: read_idealgas_thermo
  use FLINT_Lib_Thermodynamic,    only: ns, species_names, Ri_tab, f_cp, f_gamma, f_ss
  implicit none
  real(8), parameter   :: p = 101325d0, T = 1500d0
  character(len=512)   :: folder
  real(8), allocatable :: rhoi(:)
  real(8)              :: R, rho
  integer              :: ich4, io2
  logical              :: ok

  call get_command_argument(1, folder)
  if (read_idealgas_thermo(trim(folder)) /= 0) error stop 'cannot load the thermodynamic data'

  ich4 = findloc(species_names, 'CH4', dim=1)
  io2  = findloc(species_names, 'O2',  dim=1)
  if (ich4 == 0 .or. io2 == 0) error stop 'the mechanism has no CH4 or O2'

  ! FLINT describes a mixture by its partial densities
  R   = 0.2d0*Ri_tab(ich4) + 0.8d0*Ri_tab(io2)
  rho = p/(R*T)
  allocate(rhoi(ns))
  rhoi = 0d0
  rhoi(ich4) = 0.2d0*rho
  rhoi(io2)  = 0.8d0*rho

  ok = .true.
  call check('gas constant   [J/(kg K)]', R,                      311.526775d0)
  call check('cp             [J/(kg K)]', f_cp(rhoi, T, rho),     2046.643685d0)
  call check('gamma          [-]       ', f_gamma(rhoi, p, rho, R), 1.179542239d0)
  call check('speed of sound [m/s]     ', f_ss(rhoi, p, rho, R),  742.420692d0)
  if (.not. ok) error stop 1

contains

  subroutine check(name, value, expected)
    character(*), intent(in) :: name
    real(8), intent(in)      :: value, expected
    logical                  :: good
    good = abs(value - expected) <= 1d-5*abs(expected)
    print '(a,2(a,f14.6))', merge('[PASS] ', '[FAIL] ', good), name//' = ', value, '   expected ', expected
    ok = ok .and. good
  end subroutine check

end program properties
