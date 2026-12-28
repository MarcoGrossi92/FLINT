! test-CEA [<folder>]: the equilibrium sweeps of WD, ZK, Ecker and, with <folder> (the folder of the external
! mechanism TSR-GP-24, database/external/TSR-Family/TSR-GP-24/, passed by CMake when it is there), TSR-GP-24.
program test_eq
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  use FLINT_CEA_setup
  use FLINT_CEA_solver
  implicit none
  integer :: err
  real(kind=8), dimension(:), allocatable :: rhoi, y_eq, y0
  real(kind=8) :: T_, rho_, teq, blessed_Teq, blessed_y
  character(len=16) :: verdict
  integer :: i, j, N, nfail = 0, status
  real(kind=8) :: of, press
  character(len=256) :: tsr_dir

  call get_command_argument(1, tsr_dir)
  ! two ifs: .and. does not short-circuit, and the substring of an empty argument would be tsr_dir(0:0)
  if (len_trim(tsr_dir) > 0) then
    if (tsr_dir(len_trim(tsr_dir):len_trim(tsr_dir)) /= '/') tsr_dir = trim(tsr_dir)//'/'
  endif

  T_ = 1000d0
  rho_ = 3.25d0

  N = 1000

  !-------------------------------------------------------------------------------------------------
  ! WD
  !-------------------------------------------------------------------------------------------------

  write(*,*)
  write(*,*) 'WD'

  call execute_command_line('mkdir -p WD/')
  err = read_idealgas_thermo('../../database/WD/')
  allocate(rhoi(ns))
  allocate(y_eq, mold=rhoi)

  ! Initialize the global variables for the CEA solver, which are needed to solve the equilibrium problem
  call CEA_initialize_global()

  write(*,*) 'Testing the equilibrium solver for different mixture ratios...'
  open(unit=313, file='WD/FLINT-CEA.txt', status='replace')
  do i = 1, N
    of = 0.01d0 * (100d0/0.01d0)**(real(i-1, kind=8)/real(N-1, kind=8))
    rhoi = 1d-20
    rhoi(2) = of/(of+1d0)   ! O2: database/WD is in the order of WD.f90 (CH4, O2, CO2, H2O, CO)
    rhoi(1) = 1d0/(of+1d0)
    rhoi = rhoi * rho_
    call CEA_solve(T_, rhoi, teq, y_eq)
    if (mod(i,100)==0) write(*,'(A,F10.3,A,F10.3,A)') ' Mixture ratio = ', of, ' -> equilibrium temperature = ', teq, ' K'
    write(313,*) of, teq
  end do
  close(313)
  call check_sweep('WD')

  write(*,*) 'Testing the equilibrium solver for a single point...'
  blessed_Teq = 4919.064001247616 
  blessed_y = 3.26511387e-01

  rhoi = 1d-20
  rhoi(2) = 0.8d0   ! O2
  rhoi(1) = 0.2d0

  call CEA_solve(T_, rhoi, teq, y_eq)

  write(*,*)'FLINT equilibrium temperature   = ', teq
  write(*,*)'Cantera equilibrium temperature = ', blessed_Teq
  write(*,*)'FLINT yCO   = ', y_eq(5)
  write(*,*)'Cantera yCO = ', blessed_y

  verdict = 'success'
  if (isnan(teq)) verdict = 'fail'
  if (abs(teq-blessed_Teq)/blessed_Teq*100d0>1d0) verdict = 'fail'
  if (abs(y_eq(5)-blessed_y)/blessed_y*100d0>1d0) verdict = 'fail'

  write(*,'(2A20)') 'Verdict -> ', verdict
  if (verdict == 'fail') nfail = nfail + 1

  ! The status of CEA_solve: 0 for the point above. A state whose energy lies beyond the thermo tables (30000 K; the
  ! WD tables end at 15000 K) does not converge: status 1, the input temperature and the mass fractions of the input
  ! state (rhoi_out held the partial densities before: rho_ /= 1 tells them apart)
  write(*,*) 'Testing the status of the equilibrium solver...'
  verdict = 'success'
  call CEA_solve(T_, rhoi, teq, y_eq, status)
  if (status /= 0 .or. abs(sum(y_eq) - 1d0) > 1d-6) verdict = 'fail'
  call CEA_solve(3d4, rhoi*rho_, teq, y_eq, status)
  if (status /= 1 .or. teq /= 3d4 .or. maxval(abs(y_eq - rhoi/sum(rhoi))) > 1d-14) verdict = 'fail'
  write(*,'(2A20)') 'Verdict -> ', verdict
  if (verdict == 'fail') nfail = nfail + 1

  call check_absent('WD, CH4 + O2', 3.25d0, [0.2d0, 0.8d0, 0d0, 0d0, 0d0], 4978.6635297931925d0)
  call check_absent('WD, CO + H2O', 3.25d0, [0d0, 0d0, 0d0, 0.5d0, 0.5d0], 1263.2207087695958d0)

  deallocate(rhoi); deallocate(y_eq)
  deallocate(wm_tab); deallocate(Ri_tab)
  deallocate(h_tab); deallocate(cp_tab); deallocate(dcpi_tab); deallocate(s_tab)
  deallocate(species_names); deallocate(elements_names)
  deallocate(species_composition)

  !-------------------------------------------------------------------------------------------------
  ! ZK
  !-------------------------------------------------------------------------------------------------

  write(*,*)
  write(*,*) 'ZK'

  call execute_command_line('mkdir -p ZK/')
  err = read_idealgas_thermo('../../database/ZK/')
  allocate(rhoi(ns))
  allocate(y_eq, mold=rhoi)

  ! Initialize the global variables for the CEA solver, which are needed to solve the equilibrium problem
  call CEA_initialize_global()

  write(*,*) 'Testing the equilibrium solver for different mixture ratios...'
  open(unit=313, file='ZK/FLINT-CEA.txt', status='replace')
  ! the composition, at the states of reference/ZK-species.dat (one in ten)
  open(unit=314, file='ZK/FLINT-CEA-species.txt', status='replace', recl=32*(ns+1))
  write(314,'(*(A,1X))') '# of', (trim(species_names(j)), j=1,ns)
  do i = 1, N
    of = 0.01d0 * (100d0/0.01d0)**(real(i-1, kind=8)/real(N-1, kind=8))
    rhoi = 1d-20
    rhoi(6) = of/(of+1d0)
    rhoi(17) = 1d0/(of+1d0)
    rhoi = rhoi * rho_
    call CEA_solve(T_, rhoi, teq, y_eq)
    if (mod(i,100)==0) write(*,'(A,F10.3,A,F10.3,A)') ' Mixture ratio = ', of, ' -> equilibrium temperature = ', teq, ' K'
    write(313,*) of, teq
    if (mod(i-1,10)==0) write(314,'(*(ES18.10E3,1X))') of, y_eq
  end do
  close(313)
  close(314)
  call check_sweep('ZK')
  call check_composition('ZK')

  write(*,*) 'Testing the equilibrium solver for a single point...'
  blessed_Teq = 3611.151626300349
  blessed_y = 1.05464743e-01

  rhoi = 1d-20
  rhoi(6) = 0.8d0
  rhoi(17) = 0.2d0

  call CEA_solve(T_, rhoi, teq, y_eq)

  write(*,*)'FLINT equilibrium temperature   = ', teq
  write(*,*)'Cantera equilibrium temperature = ', blessed_Teq
  write(*,*)'FLINT yOH   = ', y_eq(7)
  write(*,*)'Cantera yOH = ', blessed_y

  verdict = 'success'
  if (isnan(teq)) verdict = 'fail'
  if (abs(teq-blessed_Teq)/blessed_Teq*100d0>1d0) verdict = 'fail'
  if (abs(y_eq(7)-blessed_y)/blessed_y*100d0>1d0) verdict = 'fail'

  write(*,'(2A20)') 'Verdict -> ', verdict
  if (verdict == 'fail') nfail = nfail + 1

  deallocate(rhoi); deallocate(y_eq)
  deallocate(wm_tab); deallocate(Ri_tab)
  deallocate(h_tab); deallocate(cp_tab); deallocate(dcpi_tab); deallocate(s_tab)
  deallocate(species_names); deallocate(elements_names)
  deallocate(species_composition)

  !-------------------------------------------------------------------------------------------------
  ! TSR-GP-24: an external mechanism, with its folder as argument only
  !-------------------------------------------------------------------------------------------------

  write(*,*)
  write(*,*) 'TSR-GP-24'

  if (tsr_dir == '') then
    write(*,'(A)') ' [SKIP] TSR-GP-24: no folder given (an external mechanism, database/external/TSR-Family)'
  else

  call execute_command_line('mkdir -p TSR-GP-24/')
  err = read_idealgas_thermo(trim(tsr_dir))
  allocate(rhoi(ns))
  allocate(y_eq, mold=rhoi)

  ! Initialize the global variables for the CEA solver, which are needed to solve the equilibrium problem
  call CEA_initialize_global()

  write(*,*) 'Testing the equilibrium solver for different mixture ratios...'
  open(unit=313, file='TSR-GP-24/FLINT-CEA.txt', status='replace')
  do i = 1, N
    of = 0.01d0 * (100d0/0.01d0)**(real(i-1, kind=8)/real(N-1, kind=8))
    rhoi = 1d-20
    rhoi(19) = of/(of+1d0)
    rhoi(22) = 1d0/(of+1d0)
    rhoi = rhoi * rho_
    call CEA_solve(T_, rhoi, teq, y_eq)
    if (mod(i,100)==0) write(*,'(A,F10.3,A,F10.3,A)') ' Mixture ratio = ', of, ' -> equilibrium temperature = ', teq, ' K'
    write(313,*) of, teq
  end do
  close(313)
  ! its fits end at 3500 K: above, the tables hold cp constant and Cantera goes on with the polynomials (1.8e-4)
  call check_sweep('TSR-GP-24', 5d-4)

  write(*,*) 'Testing the equilibrium solver for a single point...'
  blessed_Teq = 3616.638618717671
  blessed_y = 1.00013716e-01

  rhoi = 1d-20
  rhoi(19) = 0.8d0
  rhoi(22) = 0.2d0

  call CEA_solve(T_, rhoi, teq, y_eq)

  write(*,*)'FLINT equilibrium temperature   = ', teq
  write(*,*)'Cantera equilibrium temperature = ', blessed_Teq
  write(*,*)'FLINT yOH   = ', y_eq(4)
  write(*,*)'Cantera yOH = ', blessed_y

  verdict = 'success'
  if (isnan(teq)) verdict = 'fail'
  if (abs(teq-blessed_Teq)/blessed_Teq*100d0>1d0) verdict = 'fail'
  if (abs(y_eq(4)-blessed_y)/blessed_y*100d0>1d0) verdict = 'fail'

  write(*,'(2A20)') 'Verdict -> ', verdict
  if (verdict == 'fail') nfail = nfail + 1

  deallocate(rhoi); deallocate(y_eq)
  deallocate(wm_tab); deallocate(Ri_tab)
  deallocate(h_tab); deallocate(cp_tab); deallocate(dcpi_tab); deallocate(s_tab)
  deallocate(species_names); deallocate(elements_names)
  deallocate(species_composition)

  endif   ! TSR-GP-24

  !-------------------------------------------------------------------------------------------------
  ! Ecker
  !-------------------------------------------------------------------------------------------------

  write(*,*)
  write(*,*) 'ECKER'

  call execute_command_line('mkdir -p Ecker/')
  err = read_idealgas_thermo('../../database/Ecker/')
  allocate(rhoi(ns))
  allocate(y_eq, mold=rhoi)

  rhoi = 1d-20
  rhoi(7)  = 0.5d0
  rhoi(12) = 0.2d0
  rhoi(1)  = 0.2d0
  rhoi(2)  = 0.1d0
  T_ = 3000d0

  ! Initialize the global variables for the CEA solver, which are needed to solve the equilibrium problem
  call CEA_initialize_global()

  write(*,*) 'Testing the equilibrium solver for different mixture ratios...'
  open(unit=313, file='Ecker/FLINT-CEA.txt', status='replace')
  y0 = rhoi   ! mass fractions; the partial densities of each pressure are y0*rho_
  do i = 1, N
    press = 1d5 * 1d-5 * 10d0**(real(i-1, kind=8)*log10(100d0/1d-5)/real(N-1, kind=8))   ! 1e-5 .. 100 bar
    rho_ = press/(f_rtot(y0)*T_)
    call CEA_solve(T_, y0*rho_, teq, y_eq)
    if (mod(i,100)==0) write(*,'(A,F10.3,A,F10.3,A)') ' Pressure = ', press*1e-5, ' -> equilibrium temperature = ', teq, ' K'
    write(313,*) press, teq
  end do
  close(313)
  call check_sweep('Ecker')

  write(*,*) 'Testing the equilibrium solver for a single point...'
  blessed_Teq = 1571.8416518627969
  blessed_y = 1.93015081e-01

  T_ = 1000d0
  rhoi = 1d-20
  rhoi(12) = 0.18798856d0
  rhoi(1) = 0.00534534d0
  rhoi(14) = 0.8066661d0

  call CEA_solve(T_, rhoi, teq, y_eq)

  write(*,*)'FLINT equilibrium temperature   = ', teq
  write(*,*)'Cantera equilibrium temperature = ', blessed_Teq
  write(*,*)'FLINT yHCL   = ', y_eq(11)
  write(*,*)'Cantera yHCL = ', blessed_y

  verdict = 'success'
  if (isnan(teq)) verdict = 'fail'
  if (abs(teq-blessed_Teq)/blessed_Teq*100d0>1d0) verdict = 'fail'
  if (abs(y_eq(11)-blessed_y)/blessed_y*100d0>1d0) verdict = 'fail'

  write(*,'(2A20)') 'Verdict -> ', verdict
  if (verdict == 'fail') nfail = nfail + 1

  rhoi = 0d0; rhoi(9) = 0.4d0; rhoi(2) = 0.4d0; rhoi(11) = 0.2d0
  call check_absent('Ecker, CO + O2 + HCL', 1d0, rhoi, 3132.1560150465593d0)
  rhoi = 0d0; rhoi(2) = 0.5d0; rhoi(11) = 0.5d0
  call check_absent('Ecker, O2 + HCL', 1d0, rhoi, 1203.1908027321383d0)

  deallocate(rhoi); deallocate(y_eq)
  deallocate(wm_tab); deallocate(Ri_tab)
  deallocate(h_tab); deallocate(cp_tab); deallocate(dcpi_tab); deallocate(s_tab)
  deallocate(species_names); deallocate(elements_names)
  deallocate(species_composition)

  ! exit code 1 when a case fails (CTest)
  if (nfail > 0) stop 1

contains

  !> The equilibrium from the mass fractions y at 1000 K and density rho, where some species are absent: the same,
  !> T_ref of Cantera, whether they are exactly zero or a trace. The solver took the unburnt gas for the equilibrium
  !> (status 0) from zero, and in some mixtures from 1e-20 too.
  subroutine check_absent(what, rho, y, T_ref)
    character(*), intent(in) :: what
    real(kind=8), intent(in) :: rho, y(:), T_ref
    real(kind=8), parameter :: trace(6) = [0d0, 1d-30, 1d-25, 1d-20, 1d-15, 1d-10]
    real(kind=8), parameter :: tol = 1d-5
    real(kind=8) :: t, x(size(y)), emax
    integer :: k, st
    logical :: converged
    emax = 0d0; converged = .true.
    do k = 1, size(trace)
      call CEA_solve(1000d0, max(y, trace(k))*rho, t, x, st)
      converged = converged .and. st == 0
      emax = max(emax, abs(t/T_ref - 1d0))
      if (isnan(t)) emax = huge(1d0)
    enddo
    if (converged .and. emax <= tol) then
      write(*,'(A,ES9.2,A,ES8.1,A)') ' [ok]   '//what//': the same equilibrium from absent species and traces (', emax, &
        ' <= ', tol, ')'
    else
      write(*,'(A,L1,A,ES9.2)') ' [FAIL] '//what//', absent species and traces: converged ', converged, &
        ', max |T/T_ref - 1| = ', emax
      nfail = nfail + 1
    endif
  end subroutine check_absent

  !> The sweep just written, <mech>/FLINT-CEA.txt, against the Cantera reference reference/<mech>.dat
  !> (test-equilCXX): the same swept values, equilibrium temperatures within 1e-5, or tol (relative).
  subroutine check_sweep(mech, tol)
    character(*), intent(in) :: mech
    real(kind=8), intent(in), optional :: tol
    real(kind=8) :: sweep_tol
    real(kind=8) :: x, t, xr, tr, emax
    character(len=256) :: line
    integer :: uf, ur, ios, n
    logical :: same_x
    sweep_tol = 1d-5
    if (present(tol)) sweep_tol = tol
    open(newunit=ur, file='reference/'//mech//'.dat', status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write(*,'(A)') ' [FAIL] no reference reference/'//mech//'.dat (test-equilCXX '//mech//')'
      nfail = nfail + 1
      return
    endif
    open(newunit=uf, file=mech//'/FLINT-CEA.txt', status='old', action='read')
    n = 0; emax = 0d0; same_x = .true.
    do
      read(ur,'(A)',iostat=ios) line
      if (ios /= 0) exit
      if (line(1:1) == '#') cycle
      read(line,*) xr, tr
      read(uf,*,iostat=ios) x, t
      if (ios /= 0) exit
      n = n + 1
      same_x = same_x .and. abs(x/xr - 1d0) < 1d-9
      emax = max(emax, abs(t/tr - 1d0))
      if (isnan(t)) emax = huge(1d0)
    enddo
    close(ur); close(uf)
    if (n == N .and. same_x .and. emax <= sweep_tol) then
      write(*,'(A,I0,A,ES9.2,A,ES8.1,A)') ' [ok]   '//mech//' sweep = Cantera at ', n, ' states (', emax, ' <= ', sweep_tol, ')'
    else
      write(*,'(A,I0,A,L1,A,ES9.2,A)') ' [FAIL] '//mech//' sweep: ', n, ' states, same swept values ', same_x, &
        ', max |T/T_ref - 1| = ', emax, ''
      nfail = nfail + 1
    endif
  end subroutine check_sweep

  !> The compositions just written, <mech>/FLINT-CEA-species.txt, against reference/<mech>-species.dat (test-equilCXX):
  !> the same species and swept values, mass fractions within y_tol (absolute).
  subroutine check_composition(mech)
    character(*), intent(in) :: mech
    real(kind=8), parameter :: y_tol = 1d-5
    real(kind=8) :: x, xr, y(ns), yr(ns), emax
    character(len=4096) :: line, names, names_ref
    character(len=32) :: worst
    integer :: uf, ur, ios, n
    logical :: same_x
    open(newunit=ur, file='reference/'//mech//'-species.dat', status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write(*,'(A)') ' [FAIL] no reference reference/'//mech//'-species.dat (test-equilCXX '//mech//')'
      nfail = nfail + 1
      return
    endif
    open(newunit=uf, file=mech//'/FLINT-CEA-species.txt', status='old', action='read')
    read(ur,'(A)') line; read(ur,'(A)') names_ref; read(uf,'(A)') names
    n = 0; emax = 0d0; same_x = .true.; worst = ''
    do
      read(ur,*,iostat=ios) xr, yr
      if (ios /= 0) exit
      read(uf,*,iostat=ios) x, y
      if (ios /= 0) exit
      n = n + 1
      same_x = same_x .and. abs(x/xr - 1d0) < 1d-9
      if (.not. all(abs(y - yr) <= emax)) then
        emax = maxval(abs(y - yr))
        worst = species_names(maxloc(abs(y - yr), dim=1))
        if (any(isnan(y))) emax = huge(1d0)
      endif
    enddo
    close(ur); close(uf)
    if (n == 100 .and. same_x .and. names == names_ref .and. emax <= y_tol) then
      write(*,'(A,I0,A,ES9.2,A,ES8.1,A)') ' [ok]   '//mech//' composition = Cantera at ', n, ' states (', emax, &
        ' <= ', y_tol, ', '//trim(worst)//')'
    else
      write(*,'(A,I0,A,L1,A,L1,A,ES9.2,A)') ' [FAIL] '//mech//' composition: ', n, ' states, same species ', names == names_ref, &
        ', same swept values ', same_x, ', max |Y - Y_ref| = ', emax, ' ('//trim(worst)//')'
      nfail = nfail + 1
    endif
  end subroutine check_composition

end program test_eq
