! test-batchF: constant-volume batch reactor with the dedicated routine (explicit), the dedicated routine and its
! analytical Jacobian (jacobian), the general procedure (general) and, built with Cantera, the Cantera rates (Cantera)
! for the cases of test/batch/cases.txt.
! Run from test/batch:
!   test-batchF                         asks for the mode, then runs every case
!   test-batchF verification            every case, 1000 steps: <case>/batch-<backend>.dat, time and temperature
!                                       (batch-verification.py), and <case>/species-<backend>.dat, time and mass fractions
!   test-batchF performance             every case, timed: comp-batch-<backend>.dat (case, smallest and median CPU time of
!                                       a run [s], final temperature from the initial temperature of the case and mean
!                                       final temperature of the timed runs [K]). No line if a run fails.
!                                       The time of a run is the mean over 21 initial temperatures, from that of the
!                                       case to 4% above: the number of steps of the integrator jumps by up to 50% with
!                                       a small change of the initial state, and one run compares nothing.
!                                       --calls=<n> splits the run in n calls of the integrator, which starts again at
!                                       each one, as in a flow solver that splits transport and chemistry (default 1)
!   test-batchF check <case>            one case, 1000 steps, against the Cantera reference
!                                       reference/<case>.dat (written once by test-batchCXX --reference):
!                                       final temperature, time of half the temperature rise, mean deviation,
!                                       and general = explicit; the analytical Jacobian against differences along
!                                       the run, and the run of H-radau5 with it. Needs no Cantera at run time.
!                                       Exit code 1 on failure.
!   test-batchF check <case> <folder>   the same, with the mechanism in <folder> in place of database/<case>/: an
!                                       external mechanism (database/external/<family>/<case>/, see CMakeLists.txt)
! Options, after the arguments: --solver=<name> an integrator of OSLO (default ros4, on which the tolerances of
! check are set; cvode needs SUNDIALS), --rtol=<value> the relative tolerance (default 1e-7), --atol=<value> the
! absolute tolerance (default 1e-7; performance 1e-12: at 1e-7 a run of one step passes over the ignition of
! Gerlinger and Pelucchi, and its time means nothing), --smooth the rate tables with smooth_rate_tables (in
! verification and performance the files of the series are then <series>Smooth).
! The integrators that do not take a Jacobian from the caller (cvode of OSLO up to 1.1.2, the FATODE ones) have no
! jacobian series: it would repeat the explicit one.
! The modes of every case skip a case whose mechanism is not in database/<case>/ (an external mechanism).
! Built with Cantera, the Cantera phase reads element-standard-entropies.yaml (the standard entropies of the
! elements) from the working directory, test/batch.
program test
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use oslo
# if defined (CANTERA)
  use FLINT_cantera_load
# endif
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  use FLINT_Lib_Chemistry_data
  use FLINT_Lib_Chemistry_wdot
  use FLINT_Lib_Chemistry_rhs
  use FLINT_Load_chemistry
  implicit none

  ! acceptance of test-batchF check (FLINT at RT = AT = 1e-7 against Cantera at rtol 1e-10, atol 1e-15;
  ! the worst case of the cases.txt of this commit in brackets)
  real(8), parameter :: tol_Tend = 5d-4   ! |T_end/T_end,ref - 1|                          (8.3e-5, WD)
  real(8), parameter :: tol_ign  = 2d-3   ! |t_half/t_half,ref - 1|, half the rise of T_ref  (9.2e-4, Pelucchi)
  real(8), parameter :: tol_L1   = 1d-3   ! mean |T - T_ref| / |rise of T_ref|              (2.1e-4, Pelucchi)
  real(8), parameter :: tol_gen  = 1d-5   ! max |T_general - T_explicit| / |rise of T_ref|  (1.8e-7, CORIA)
  real(8), parameter :: tol_jac  = 1d-5   ! max |J - J_fd| / |J_fd| of an entry, above the round-off of J_fd
  integer, parameter :: nstep_verification = 1000, maxY = 16
  ! performance: nbatch batches of runs, each of at least tbatch s of CPU time; the time of a batch is its mean
  integer, parameter :: nbatch = 5
  real(8), parameter :: tbatch = 0.05d0
  integer, parameter :: nT0 = 21                ! initial temperatures of a timed run, T*(1 + spread_T0*(0 ... 1))
  real(8), parameter :: spread_T0 = 0.04d0

  type :: batch_case
    character(64) :: name = '', yaml = ''
    logical       :: general = .false.
    real(8)       :: tend = 0d0, p = 0d0, T = 0d0
    integer       :: nY = 0
    character(32) :: Ysp(maxY) = ''
    real(8)       :: Yval(maxY) = 0d0
  end type batch_case

  type(batch_case), allocatable :: cases(:)
  real(8), allocatable :: sp_Y(:), Y(:), RT(:), AT(:)
  real(8)              :: timein, timeout, dt, atol = -1d0, rtol_run = 1d-7
  integer              :: neq, nstep, ncase, c, sim_type, nfail, ncalls = 1
  real(8), allocatable :: rho_run(:,:)          ! partial densities along the run (verification)
  integer              :: iopt(3), njac = 0
  character(32)        :: solver, mech_name
  character(256)       :: mode, only, folder
  logical              :: check, found

  solver = 'ros4'
  iopt = 0
  iopt(1) = 1000000

  call read_arguments()
  if (mode == '') then
    write(*,*)'what kind of simulation do you want to run?'
    write(*,*)'1) verification'
    write(*,*)'2) performance'
    read(*,*) sim_type
    if (sim_type==1) then
      mode = 'verification'
    elseif (sim_type==2) then
      mode = 'performance'
    else
      stop "choose 1 or 2!"
    endif
  endif
  check = (mode == 'check')
  if (.not.(check .or. mode == 'verification' .or. mode == 'performance') .or. (check .and. only == '')) then
    write(*,'(A)') 'usage: test-batchF [verification | performance | check <case> [folder]] [--solver=<name>] [--rtol=<value>] [--atol=<value>] [--calls=<n>] [--smooth]'
    stop 2
  endif
  nstep = merge(ncalls, nstep_verification, mode == 'performance')
  if (atol < 0d0) atol = merge(1d-12, 1d-7, mode == 'performance')

  call read_cases('cases.txt')

  if (.not. check) then
    open(unit=10, file='comp-batch-general'//suffix()//'.dat', status='replace', form='formatted')
    open(unit=20, file='comp-batch-explicit'//suffix()//'.dat', status='replace', form='formatted')
    open(unit=40, file='comp-batch-jacobian'//suffix()//'.dat', status='replace', form='formatted')
# if defined (CANTERA)
    if (.not. smooth_rate_tables) open(unit=30, file='comp-batch-canteraFor.dat', status='replace', form='formatted')
# endif
  endif

  nfail = 0
  found = .false.
  do c = 1, ncase
    if (check .and. cases(c)%name /= only) cycle
    found = .true.
    if (.not. check .and. .not. have_mechanism(cases(c)%name)) then
      write(*,'(A)') '[SKIP] case '//trim(cases(c)%name)//': not in database/ (an external mechanism)'
      cycle
    endif
    call run_case(cases(c))
  enddo

  if (check .and. .not. found) then
    write(*,'(A)') '[FAIL] case '//trim(only)//' is not in cases.txt'
    stop 1
  endif
  if (nfail > 0) then
    write(*,'(A,I0,A)') ' Verdict -> fail (', nfail, ' checks)'
    stop 1
  endif
  if (check) write(*,'(A)') ' Verdict -> pass'

contains

  !> The positional arguments and the options --<name>=<value>
  subroutine read_arguments()
    character(256) :: arg
    integer        :: i, npos, ios
    mode = ''; only = ''; folder = ''
    npos = 0
    do i = 1, command_argument_count()
      call get_command_argument(i, arg)
      ios = 0
      if (arg(1:9) == '--solver=') then
        solver = arg(10:)
      elseif (arg(1:7) == '--atol=') then
        read(arg(8:),*,iostat=ios) atol
      elseif (arg(1:7) == '--rtol=') then
        read(arg(8:),*,iostat=ios) rtol_run
      elseif (arg(1:8) == '--calls=') then
        read(arg(9:),*,iostat=ios) ncalls
        if (ncalls < 1) ios = 1
      elseif (arg == '--smooth') then
        smooth_rate_tables = .true.
      elseif (arg(1:2) == '--') then
        ios = 1
      else
        npos = npos + 1
        if (npos == 1) mode = arg
        if (npos == 2) only = arg
        if (npos == 3) folder = arg
      endif
      if (ios /= 0) then
        write(*,'(A)') '[FAIL] argument '//trim(arg)
        stop 2
      endif
    enddo
  end subroutine read_arguments

  !> Of the files of a run with --smooth
  function suffix()
    character(:), allocatable :: suffix
    suffix = ''
    if (smooth_rate_tables) suffix = 'Smooth'
  end function suffix

  !> The folder of the mechanism of a case: database/<case>/, or the folder given to check
  function mechanism_dir(name) result(dir)
    character(*), intent(in)  :: name
    character(:), allocatable :: dir
    if (check .and. folder /= '') then
      dir = trim(folder)
      if (dir(len(dir):len(dir)) /= '/') dir = dir//'/'
    else
      dir = '../../database/'//trim(name)//'/'
    endif
  end function mechanism_dir

  logical function have_mechanism(name)
    character(*), intent(in) :: name
    inquire(file=mechanism_dir(name)//'phase.txt', exist=have_mechanism)
  end function have_mechanism

  subroutine run_case(cs)
    type(batch_case), intent(in) :: cs
    character(:), allocatable    :: dir
    real(8), allocatable         :: times(:), T_expl(:), T_gen(:), T_jac(:)
    integer                      :: k, i, err

    dir = mechanism_dir(cs%name)
    call execute_command_line('mkdir -p '//trim(cs%name))
    err = read_idealgas_thermo(dir)
    ! ios = 5: no composition.txt, the elements of the species (CEA only)
    if (err /= 0 .and. err /= 5) then; write(*,'(A,I0)') '[FAIL] read_idealgas_thermo '//dir//': ios=', err; stop 1; endif
    err = read_chemistry( folder=dir, mech_name=mech_name )
    if (err /= 0) then; write(*,'(A,I0)') '[FAIL] read_chemistry '//dir//': ios=', err; stop 1; endif
# if defined (CANTERA)
    call load_phase(gas, dir//trim(cs%yaml))
# endif

    neq = ns + 1
    allocate(Y(neq), sp_Y(ns), RT(neq), AT(neq))
    allocate(times(nstep), T_expl(nstep), T_gen(nstep), T_jac(nstep), rho_run(ns,nstep))

    sp_Y = 1d-20
    do k = 1, cs%nY
      i = findloc(species_names, cs%Ysp(k), dim=1)
      if (i == 0) then; write(*,'(A)') '[FAIL] '//trim(cs%name)//': no species '//trim(cs%Ysp(k)); stop 1; endif
      sp_Y(i) = cs%Yval(k)
    enddo

    RT = rtol_run
    AT = atol
    call setup_odesolver(N=neq,solver=solver,RT=RT,AT=AT,iopt=iopt)
    dt = cs%tend/nstep

# if defined (CANTERA)
    ! the rates of Cantera do not use the tables
    if (.not. (check .or. smooth_rate_tables)) call integrate(cs, 'Cantera', 'cantera', .true., 30, times, T_gen)
# endif

    !! Native with coded mechanism
    call Assign_Mechanism(mech_name)
    call set_analytical_jacobian(.false.)
    call integrate(cs, 'explicit', 'explicit', .false., 20, times, T_expl)

    !! The same with its analytical Jacobian, if the mechanism has one and the integrator takes it
    if (associated(chemistry_jacobian)) then
      call set_analytical_jacobian(.true.)
      if (check) then
        call check_jacobian(cs)
        ! H-radau5 needs a tighter absolute tolerance than cvode for the same error, with or without the Jacobian
        AT = min(atol, 1d-12)
        call setup_odesolver(N=neq,solver='H-radau5',RT=RT,AT=AT,iopt=iopt)
        call integrate(cs, 'jacobian (H-radau5)', 'jacobian', .false., 40, times, T_jac)
        AT = atol
        call setup_odesolver(N=neq,solver=solver,RT=RT,AT=AT,iopt=iopt)
      elseif (takes_jacobian(cs)) then
        call integrate(cs, 'jacobian', 'jacobian', .false., 40, times, T_jac)
      else
        write(*,'(A)') '[SKIP] '//trim(cs%name)//' jacobian: the integrator '//trim(solver)//' does not take a Jacobian'
      endif
      call set_analytical_jacobian(.false.)
    endif

    !! Native without coded mechanism
    if (cs%general) then
      call Assign_Mechanism('nemo')
      call integrate(cs, 'general', 'general', .false., 10, times, T_gen)
    endif

    if (check) call compare(cs, times, T_expl, T_gen, T_jac)

    deallocate(Y, sp_Y, RT, AT, times, T_expl, T_gen, T_jac, rho_run)
    deallocate(wm_tab); deallocate(Ri_tab)
    deallocate(h_tab); deallocate(cp_tab); deallocate(dcpi_tab); deallocate(s_tab)
    deallocate(species_names)
    if (allocated(elements_names)) deallocate(elements_names)
    if (allocated(species_composition)) deallocate(species_composition)
    call free_chemistry_data()
  end subroutine run_case

  !> jac_native, counted
  subroutine jac_counted(nz, time, Z, DFY, LDFY, RPAR, IPAR)
    integer, intent(in)  :: nz, LDFY
    real(8), intent(in)  :: time, Z(nz)
    real(8), intent(out) :: DFY(LDFY,nz)
    real(8), intent(in)  :: RPAR(*)
    integer, intent(in)  :: IPAR(*)
    njac = njac + 1
    call jac_native(nz, time, Z, DFY, LDFY, RPAR, IPAR)
  end subroutine jac_counted

  !> Whether the integrator calls the Jacobian of the caller
  logical function takes_jacobian(cs)
    type(batch_case), intent(in) :: cs
    integer                      :: err
    call initialize(cs)
    timeout = cs%tend
    njac = 0
    call run_odesolver(neq,timein,timeout,Y,rhs_native,jac_counted,IJAC_chem,err)
    takes_jacobian = njac > 0
  end function takes_jacobian

  !> The run: nstep steps from the initial state
  subroutine advance(cs, label, cantera, times, temps)
    type(batch_case), intent(in) :: cs
    character(*), intent(in)     :: label
    logical, intent(in)          :: cantera
    real(8), intent(inout)       :: times(:), temps(:)
    integer                      :: n, err

    err = 0
    do n = 1, nstep
      timein = timeout; timeout = timeout+dt
      if (cantera) then
# if defined (CANTERA)
        call run_odesolver(neq,timein,timeout,Y,rhs_cantera,no_jacobian,0,err)
# endif
      else
        call run_odesolver(neq,timein,timeout,Y,rhs_native,jac_native,IJAC_chem,err)
      endif
      times(n) = timeout
      temps(n) = y(neq)
      if (mode == 'verification') rho_run(:,n) = Y(1:ns)
      if (err < 0) then
        write(*,'(A,I0,A,ES12.5)') '[FAIL] '//trim(cs%name)//' '//label//': solver error ', err, ' at t = ', timeout
        nfail = nfail + 1
        exit
      endif
    enddo
  end subroutine advance

  !> Integrates the case from its initial state; writes <case>/batch-<file>.dat (not in performance, which repeats the
  !> run) and the time to unit ucomp.
  subroutine integrate(cs, label, file, cantera, ucomp, times, temps)
    type(batch_case), intent(in) :: cs
    character(*), intent(in)     :: label, file
    logical, intent(in)          :: cantera
    integer, intent(in)          :: ucomp
    real(8), intent(out)         :: times(:), temps(:)
    type(batch_case)             :: cs_T
    real(8)                      :: time1, time2, tcase, tb(nbatch), x, T_end, T_mean
    integer                      :: n, u, b, i, k, nrun, nfail0

    times = 0d0
    temps = huge(1d0)

    if (mode /= 'performance') then
      call initialize(cs)
      call cpu_time(time1)
      call advance(cs, label, cantera, times, temps)
      call cpu_time(time2)
      write(*,*) trim(cs%name)//' '//label//' time =', time2-time1
      if (check) return
      open(newunit=u, file=trim(cs%name)//'/batch-'//file//suffix()//'.dat', status='replace', form='formatted')
      do n = 1, nstep
        if (temps(n) < huge(1d0)) write(u,*) times(n), temps(n)
      enddo
      close(u)
      open(newunit=u, file=trim(cs%name)//'/species-'//file//suffix()//'.dat', status='replace', form='formatted', recl=32*(ns+1))
      write(u,'(*(A,1X))') '# time[s]', (trim(species_names(i)), i=1,ns)
      do n = 1, nstep
        if (temps(n) < huge(1d0)) write(u,'(*(ES16.8E3,1X))') times(n), rho_run(:,n)/sum(rho_run(:,n))
      enddo
      close(u)
      return
    endif

    ! the first run is not timed (caches, the first check of the mechanism); it gives the final temperature of the case
    nfail0 = nfail
    call initialize(cs)
    call advance(cs, label, cantera, times, temps)
    if (nfail > nfail0) return
    T_end = temps(nstep)
    ! a pass: one run from each initial temperature. The pass b = 0 gives the number of passes of a batch
    cs_T = cs
    nrun = 1
    do b = 0, nbatch
      tcase = 0d0
      T_mean = 0d0
      do i = 1, nrun
        do k = 1, nT0
          cs_T%T = cs%T*(1d0 + spread_T0*real(k-1, 8)/real(nT0-1, 8))
          call initialize(cs_T)
          call cpu_time(time1)
          call advance(cs_T, label, cantera, times, temps)
          call cpu_time(time2)
          tcase = tcase + time2 - time1
          T_mean = T_mean + temps(nstep)
          ! a run that stops early has no time (as in test-batchCXX, where Cantera throws)
          if (nfail > nfail0) return
        enddo
      enddo
      T_mean = T_mean/(nrun*nT0)
      if (b == 0) then
        nrun = max(1, ceiling(tbatch/max(tcase, 1d-6)))
      else
        tb(b) = tcase/(nrun*nT0)
      endif
    enddo
    do b = 2, nbatch
      x = tb(b)
      do i = b-1, 1, -1
        if (tb(i) <= x) exit
        tb(i+1) = tb(i)
      enddo
      tb(i+1) = x
    enddo
    write(*,'(1X,A,2(A,ES11.4),A,F10.3)') trim(cs%name)//' '//label, ' time = ', tb(1), ' median ', tb((nbatch+1)/2), &
      '  T_end = ', T_end
    write(ucomp,'(1X,A,2ES14.6,2F12.4)') trim(cs%name), tb(1), tb((nbatch+1)/2), T_end, T_mean
  end subroutine integrate

  !> The analytical Jacobian against central differences, at 20 states along the run of the case and at 3 temperatures
  !> with every species present (a run may leave part of the reactions out: no carbon in the case of Cross)
  subroutine check_jacobian(cs)
    type(batch_case), intent(in) :: cs
    real(8)                      :: J(neq,neq), Jfd(neq,neq), noise(neq,neq), RPAR(1), worst, e
    integer                      :: kw, cw
    integer                      :: IPAR(1), k, col, err, nstate
    logical                      :: good

    nstate = 20
    RPAR = 0d0; IPAR = 0
    worst = 0d0
    good = .true.
    call initialize(cs)
    do k = 1, nstate + 3
      if (k <= nstate) then
        timein = timeout; timeout = k*cs%tend/nstate
        call run_odesolver(neq,timein,timeout,Y,rhs_native,no_jacobian,0,err)
      else
        Y(neq) = 900.4d0 + 800d0*(k - nstate - 1)
        Y(1:ns) = cs%p/(sum(Ri_tab)/ns*Y(neq))/ns
      endif
      call jac_native(neq, 0d0, Y, J, neq, RPAR, IPAR)
      call differences(Y, Jfd, noise)
      good = good .and. all(ieee_is_finite(J))
      do col = 1, neq
        ! no derivative at a density of zero with a fractional order
        if (fractional_orders() .and. col < neq .and. Y(min(col,neq-1)) <= 0d0) cycle
        ! entry by entry, what exceeds the round-off of the differences (noise)
        e = maxval((abs(J(:,col)-Jfd(:,col)) - noise(:,col))/max(abs(Jfd(:,col)), abs(J(:,col)), tiny(1d0)))
        if (e > worst) then; worst = e; kw = k; cw = col; endif
      enddo
    enddo
    call verdict('jacobian: finite', good)
    if (worst > tol_jac) write(*,'(A,2I4)') ' jacobian: the largest difference is at state, column', kw, cw
    call verdict_value('jacobian vs differences', worst, tol_jac)
  end subroutine check_jacobian

  !> A mechanism with explicit orders, or (general = no in cases.txt) with orders known to its routine only
  logical function fractional_orders()
    fractional_orders = have_orders .or. .not. cases(c)%general
  end function fractional_orders

  !> Central differences of rhs_native. The step of a species is relative to the density of the mixture, not to its own
  !> (as in jac_native_fd): the change of the rates would be below round-off for a species near zero. Smaller than its
  !> own density where a fractional order may make the rate singular at zero. The step in temperature stays in one
  !> interval of the 1 K tables.
  !> noise: the round-off of the differences, from the terms that cancel in a rate (the gross rates are bounded by the
  !> sum of |J| times the density of each species).
  subroutine differences(Z, Jfd, noise)
    real(8), intent(in)  :: Z(neq)
    real(8), intent(out) :: Jfd(neq,neq), noise(neq,neq)
    real(8)              :: Zp(neq), Fp(neq), Fm(neq), hs(neq), gross(neq), h
    integer              :: k
    do k = 1, neq
      if (k < neq) then
        h = 1d-6*sum(Z(1:neq-1))
        if (fractional_orders() .and. Z(k) > 0d0) h = min(h, 1d-4*Z(k))
      else
        h = 0.5d0*min(Z(k)-floor(Z(k)), ceiling(Z(k))-Z(k))
      endif
      Zp = Z; Zp(k) = Z(k) + h
      call rhs_native(neq, 0d0, Zp, Fp)
      Zp = Z; Zp(k) = Z(k) - h
      call rhs_native(neq, 0d0, Zp, Fm)
      Jfd(:,k) = (Fp - Fm)/(2d0*h)
      if (k == neq) then
        ! a falloff rate is not linear between two rows: Richardson, with half the step
        h = 0.5d0*h
        Zp = Z; Zp(k) = Z(k) + h
        call rhs_native(neq, 0d0, Zp, Fp)
        Zp = Z; Zp(k) = Z(k) - h
        call rhs_native(neq, 0d0, Zp, Fm)
        Jfd(:,k) = (4d0*(Fp - Fm)/(2d0*h) - Jfd(:,k))/3d0
      endif
      hs(k) = h
    enddo
    gross = matmul(abs(Jfd(:,1:neq-1)), abs(Z(1:neq-1)))
    ! the temperature equation: the enthalpies of the rates of the species, over rho cv
    gross(neq) = sum(abs(h_tab(int(Z(neq)),:) - Ri_tab*Z(neq))*gross(1:neq-1)) &
               / abs(sum(Z(1:neq-1)*(cp_tab(int(Z(neq)),:) - Ri_tab)))
    do k = 1, neq
      ! and a change of a rate below 1e-20 kg/(m3 s), as the least density of check_gas_state, is none
      noise(:,k) = (10d0*epsilon(1d0)*gross + 1d-20)/hs(k)
    enddo
  end subroutine differences

  subroutine initialize(cs)
    type(batch_case), intent(in) :: cs
    real(8) :: R, rho
    R = f_Rtot(sp_Y)
    rho = cs%p/(R*cs%T)
    Y(1:ns) = rho*sp_Y
    Y(neq) = cs%T
    timein  = 0.D0
    timeout = 0.D0
  end subroutine initialize

  !> test-batchF check: the traces against reference/<case>.dat, general against explicit.
  subroutine compare(cs, times, T_expl, T_gen, T_jac)
    type(batch_case), intent(in) :: cs
    real(8), intent(in)          :: times(:), T_expl(:), T_gen(:), T_jac(:)
    real(8), allocatable         :: times_ref(:), T_ref(:)
    character(512)               :: line
    character(:), allocatable    :: file
    real(8)                      :: rise
    integer                      :: u, ios, n

    file = 'reference/'//trim(cs%name)//'.dat'
    allocate(times_ref(nstep), T_ref(nstep))
    open(newunit=u, file=file, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      write(*,'(A)') '[FAIL] no reference '//file//' (test-batchCXX --reference '//trim(cs%name)//')'
      nfail = nfail + 1
      return
    endif
    n = 0
    do
      read(u,'(A)',iostat=ios) line
      if (ios /= 0) exit
      if (line == '' .or. line(1:1) == '#') cycle
      n = n + 1
      if (n > nstep) exit
      read(line,*) times_ref(n), T_ref(n)
    enddo
    close(u)
    call verdict('reference '//file//': the 1000 steps of test-batchF', n == nstep)
    if (n /= nstep) return
    call verdict('reference '//file//': the same output times', maxval(abs(times/times_ref - 1d0)) < 1d-9)

    rise = T_ref(nstep) - cs%T
    call check_trace('explicit', times_ref, T_ref, cs%T, rise, T_expl)
    call Assign_Mechanism(mech_name)
    if (associated(chemistry_jacobian)) &
      call check_trace('explicit + jacobian (H-radau5)', times_ref, T_ref, cs%T, rise, T_jac)
    if (cs%general) then
      call check_trace('general', times_ref, T_ref, cs%T, rise, T_gen)
      call verdict_value('general = explicit, max |dT| / rise', maxval(abs(T_gen - T_expl))/abs(rise), tol_gen)
    endif
  end subroutine compare

  subroutine check_trace(label, times_ref, T_ref, T0, rise, T)
    character(*), intent(in) :: label
    real(8), intent(in)      :: times_ref(:), T_ref(:), T0, rise, T(:)
    if (.not. all(ieee_is_finite(T)) .or. any(T == huge(1d0))) then
      call verdict(label//': finite temperature at every step', .false.)
      return
    endif
    call verdict_value(label//' vs Cantera: final temperature', abs(T(nstep)/T_ref(nstep) - 1d0), tol_Tend)
    call verdict_value(label//' vs Cantera: time of half the temperature rise', &
      abs(t_half(times_ref, T, T0, rise)/t_half(times_ref, T_ref, T0, rise) - 1d0), tol_ign)
    call verdict_value(label//' vs Cantera: mean |dT| / rise', sum(abs(T - T_ref))/nstep/abs(rise), tol_L1)
  end subroutine check_trace

  !> First time at which T reaches T0 plus half the rise (linear between the output times, from T0 at
  !> time 0); huge if it never does.
  real(8) function t_half(times, T, T0, rise)
    real(8), intent(in) :: times(:), T(:), T0, rise
    real(8) :: Th, time_prev, T_prev
    integer :: i
    Th = T0 + 0.5d0*rise
    time_prev = 0d0
    T_prev = T0
    t_half = huge(1d0)
    do i = 1, size(T)
      if ((T(i) - Th)*sign(1d0, rise) >= 0d0) then
        t_half = time_prev + (Th - T_prev)*(times(i) - time_prev)/(T(i) - T_prev)
        return
      endif
      time_prev = times(i)
      T_prev = T(i)
    enddo
  end function t_half

  subroutine verdict_value(what, value, tol)
    character(*), intent(in) :: what
    real(8), intent(in)      :: value, tol
    character(48)            :: num
    write(num,'(A,ES9.2,A,ES8.1,A)') ' (', value, ' <= ', tol, ')'
    call verdict(what//trim(num), value <= tol)
  end subroutine verdict_value

  subroutine verdict(what, good)
    character(*), intent(in) :: what
    logical, intent(in) :: good
    if (good) then
      write(*,'(A)') ' [ok]   '//what
    else
      write(*,'(A)') ' [FAIL] '//what
      nfail = nfail + 1
    endif
  end subroutine verdict

  !> Reads the cases of cases.txt (format in its header).
  subroutine read_cases(file)
    character(*), intent(in) :: file
    character(1024)          :: line
    character(64)            :: tok(6+maxY)
    character(8)             :: general
    integer                  :: u, ios, ntok, k, colon

    allocate(cases(0))
    open(newunit=u, file=file, status='old', action='read', iostat=ios)
    if (ios /= 0) then; write(*,'(A)') '[FAIL] cannot open '//file//' (run from test/batch)'; stop 1; endif
    do
      read(u,'(A)',iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (line == '' .or. line(1:1) == '#') cycle
      call split(line, tok, ntok)
      if (ntok < 7 .or. ntok > 6+maxY) then
        write(*,'(A)') '[FAIL] '//file//': a case is: case yaml general tend p T species:Y ...: '//trim(line); stop 1
      endif
      cases = [cases, batch_case()]
      associate (cs => cases(size(cases)))
        cs%name = tok(1)
        cs%yaml = tok(2)
        general = tok(3)
        cs%general = (general == 'yes')
        read(tok(4),*) cs%tend
        read(tok(5),*) cs%p
        read(tok(6),*) cs%T
        cs%nY = ntok - 6
        do k = 1, cs%nY
          colon = index(tok(6+k), ':')
          cs%Ysp(k) = tok(6+k)(:colon-1)
          read(tok(6+k)(colon+1:),*) cs%Yval(k)
        enddo
      end associate
    enddo
    close(u)
    ncase = size(cases)
  end subroutine read_cases

  !> Splits a line at blanks.
  subroutine split(line, tok, ntok)
    character(*), intent(in)  :: line
    character(*), intent(out) :: tok(:)
    integer, intent(out)      :: ntok
    integer :: i, j
    ntok = 0
    i = 1
    do while (i <= len_trim(line))
      if (line(i:i) == ' ') then; i = i + 1; cycle; endif
      j = i
      do while (j < len_trim(line) .and. line(j+1:j+1) /= ' ')
        j = j + 1
      enddo
      ntok = ntok + 1
      if (ntok <= size(tok)) tok(ntok) = line(i:j)
      i = j + 1
    enddo
  end subroutine split

end program test
