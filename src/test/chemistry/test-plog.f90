! test-plog: pressure-dependent Arrhenius (PLOG) reactions in read_chemistry, f_k_plog,
! and the general chemistry procedure, against Cantera 3.x reference values written by
! test/chemistry/plog/make_plog.py. Needs no Cantera at run time. Exit code 1 on failure.
program test
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_chemistry
  use FLINT_Lib_Chemistry_data
  use FLINT_Lib_Chemistry_falloff, only: f_k_plog
  use FLINT_Lib_Chemistry_wdot
  implicit none
  integer :: nfail, err_child
  character(len=512) :: self, arg
  character(64) :: mech_child

  call get_command_argument(0, self)
  call get_command_argument(1, arg)
  if (arg == 'child-short-row') then
    ns = 4
    allocate(wm_tab(4), Ri_tab(4), species_names(4))
    species_names = [character(len=s_str_len) :: 'H2', 'O2', 'H2O', 'N2']
    wm_tab = [2.016d0, 31.998d0, 18.015d0, 28.014d0]
    Ri_tab = Runiv / wm_tab
    err_child = read_chemistry(folder='plog/tmp-bad', mech_name=mech_child)
    call free_chemistry_data()
    if (err_child /= 4) stop 2
    stop
  endif

  nfail = 0
  call check_case('plog-basic', .true.)
  call check_case('plog-only', .false.)
  call check_case('plog-orders', .false.)
  call check_underflow_and_vacuum()
  call check_refusals()

  if (nfail > 0) then
    write(*,'(A,I0,A)') ' Verdict -> fail (', nfail, ' checks)'
    stop 1
  endif
  write(*,'(A)') ' Verdict -> pass'

contains

  subroutine check_case(name, expect_arrh)
    character(*), intent(in) :: name
    logical, intent(in) :: expect_arrh
    character(64) :: mech_name
    character(len=512) :: line
    integer :: u, err, nplog_ref, nstate, k, ir, Ti, Tint(2)
    real(8) :: T, pres, Tdiff, lnp, rate(2), rerr_w, rerr_k, emax_int, emax_frac, kmax_int, tol
    real(8), allocatable :: roi(:), w(:), wct(:), gross(:), kf_ref(:), kb_ref(:)

    open(newunit=u, file='plog/'//trim(name)//'/reference.txt', status='old', action='read')
    read(u,'(A)') line
    read(u,*) ns, nplog_ref, nstate
    if (allocated(wm_tab)) deallocate(wm_tab)
    if (allocated(Ri_tab)) deallocate(Ri_tab)
    if (allocated(species_names)) deallocate(species_names)
    allocate(wm_tab(ns), Ri_tab(ns), species_names(ns))
    read(u,*) species_names
    read(u,*) wm_tab
    Ri_tab = Runiv / wm_tab
    allocate(roi(ns), w(ns), wct(ns), gross(ns), kf_ref(nplog_ref), kb_ref(nplog_ref))

    err = read_chemistry(folder='plog/'//trim(name), mech_name=mech_name)
    call verdict(trim(name)//': read_chemistry succeeded (ios = 0)', err == 0)
    if (err /= 0) then; close(u); return; endif
    call verdict(trim(name)//': nrc_plog matches reference', nrc_plog == nplog_ref)
    if (.not. expect_arrh) call verdict(trim(name)//': pure PLOG mechanism (nrc_arrh == 0)', nrc_arrh == 0)

    call Assign_Mechanism(mech_name)
    call verdict(trim(name)//': general procedure selected', associated(chemistry_source, general))

    emax_int = 0d0; emax_frac = 0d0; kmax_int = 0d0
    do k = 1, nstate
      read(u,*) T, pres
      read(u,*) roi
      read(u,*) wct
      read(u,*) gross
      read(u,*) kf_ref
      read(u,*) kb_ref

      Ti = int(T); Tdiff = T - dble(Ti); Tint = [Ti, Ti + 1]
      lnp = log(sum(roi / wm_tab) * Runiv * T)
      tol = merge(1d-10, 1d-5, Tdiff == 0d0)

      do ir = 1, nrc_plog
        rate = f_k_plog(ir, Tint, Tdiff, lnp)
        rerr_k = abs(rate(1) - kf_ref(ir)) / max(abs(kf_ref(ir)), 1d-300)
        if (Tdiff == 0d0) kmax_int = max(kmax_int, rerr_k)
        if (rerr_k > tol) then
          write(*,'(A,I0,A,F7.2,A,ES10.3,A,ES10.3)') '  [DEBUG] kf mismatch ir=', ir, ' T=', T, &
            ' p=', pres, ' rel=', rerr_k
        endif
        call verdict(trim(name)//': f_k_plog kf matches Cantera', rerr_k <= tol)
        if (kb_ref(ir) == 0d0) then
          call verdict(trim(name)//': irreversible PLOG kb == 0', rate(2) == 0d0)
        else
          rerr_k = abs(rate(2) - kb_ref(ir)) / max(abs(kb_ref(ir)), 1d-300)
          if (Tdiff == 0d0) kmax_int = max(kmax_int, rerr_k)
          ! kc_plog_tab is linearly interpolated on the 1 K grid (matching f_kc_troe/f_kc_lind):
          ! for H + OH <=> H2O (|dH| ~ 500 kJ/mol), midpoint error at 1234.5 K is ~2.03e-4.
          call verdict(trim(name)//': f_k_plog kb matches Cantera', &
            rerr_k <= merge(1d-10, 5d-4, Tdiff == 0d0))
        endif
      enddo

      w = 0d0
      call chemistry_source(roi, T, w)
      if (maxval(gross) == 0d0) then
        call verdict(trim(name)//': general wdot is finite zero when gross rate is zero', &
          all(ieee_is_finite(w)) .and. all(w == 0d0))
      else
        rerr_w = maxval(abs(w - wct)) / maxval(gross)
        if (Tdiff == 0d0) then
          emax_int = max(emax_int, rerr_w)
        else
          emax_frac = max(emax_frac, rerr_w)
        endif
        call verdict(trim(name)//': general wdot matches Cantera', all(ieee_is_finite(w)) .and. rerr_w <= tol)
      endif
    enddo
    close(u)
    write(*,'(A,ES9.2,A,ES9.2,A,ES9.2)') ' '//trim(name)//': max rel err (int T) k = ', kmax_int, &
      ', wdot = ', emax_int, '; (frac T) wdot = ', emax_frac

    ! Vacuum state (roi = 0 -> p = 0): finite zero wdot and no log(0) trap
    roi = 0d0; w = 1d0
    call chemistry_source(roi, 1100.0d0, w)
    call verdict(trim(name)//': vacuum (p = 0) gives finite zero wdot', all(ieee_is_finite(w)) .and. all(w == 0d0))
    call verdict(trim(name)//': f_k_plog at lnp = -huge equals lowest pressure level', &
      all(f_k_plog(1, [1100, 1101], 0d0, -huge(1d0)) == f_k_plog(1, [1100, 1101], 0d0, plog_rxn(1)%lnp(1))))

    call free_chemistry_data()
  end subroutine check_case

  subroutine check_underflow_and_vacuum()
    ! Verify underflow floor (1e-300) and interpolation between underflowed (0) and positive level
    integer :: err
    real(8) :: rate(2), expected
    character(64) :: mech_name

    if (allocated(wm_tab)) deallocate(wm_tab)
    if (allocated(Ri_tab)) deallocate(Ri_tab)
    if (allocated(species_names)) deallocate(species_names)
    ns = 4
    allocate(wm_tab(4), Ri_tab(4), species_names(4))
    species_names = [character(len=s_str_len) :: 'H2', 'O2', 'H2O', 'N2']
    wm_tab = [2.016d0, 31.998d0, 18.015d0, 28.014d0]
    Ri_tab = Runiv / wm_tab

    call execute_command_line('mkdir -p plog/tmp-uf && cp plog/plog-only/chemistry-info.txt plog/tmp-uf/')
    open(unit=99, file='plog/tmp-uf/chemistry-Plog.dat', status='replace', action='write')
    write(99,'(A)') 'format 1'
    write(99,'(A)') 'reactions 1'
    write(99,'(A)') 'reaction 1'
    write(99,'(A)') 'pressures 2'
    write(99,'(A)') '1.0e5 1.0e6'
    write(99,'(A)') 'temperatures 100 101'
    write(99,'(A)') 'data'
    write(99,'(A)') '100.0 0.0 0.0 2.0e10'
    write(99,'(A)') '101.0 0.0 0.0 2.0e10'
    write(99,'(A)') 'end reaction'
    close(99)

    err = read_chemistry(folder='plog/tmp-uf', mech_name=mech_name)
    call verdict('underflow: read_chemistry accepts k = 0', err == 0)
    if (err == 0) then
      rate = f_k_plog(1, [100, 101], 0d0, log(3.0d5))
      expected = exp(log(1d-300) + (log(3d5) - log(1d5)) / (log(1d6) - log(1d5)) * (log(2d10) - log(1d-300)))
      call verdict('underflow: matches Cantera 3.x log(max(k, 1e-300)) interpolation', &
        ieee_is_finite(rate(1)) .and. abs(rate(1) - expected) <= 1d-10 * expected)
      rate = f_k_plog(1, [100, 101], 0d0, log(1.0d5))
      call verdict('underflow: lower level returns ~1e-300 floor', &
        abs(rate(1) - 1d-300) <= 1d-12 * 1d-300)
    endif
    call free_chemistry_data()
  end subroutine check_underflow_and_vacuum

  subroutine check_refusals()
    integer :: err
    logical :: ok
    character(64) :: mech_name

    if (allocated(wm_tab)) deallocate(wm_tab)
    if (allocated(Ri_tab)) deallocate(Ri_tab)
    if (allocated(species_names)) deallocate(species_names)
    ns = 4
    allocate(wm_tab(4), Ri_tab(4), species_names(4))
    species_names = [character(len=s_str_len) :: 'H2', 'O2', 'H2O', 'N2']
    wm_tab = [2.016d0, 31.998d0, 18.015d0, 28.014d0]
    Ri_tab = Runiv / wm_tab

    ! 1. Missing chemistry-Plog.dat -> ios = 3
    call execute_command_line('rm -rf plog/tmp-bad && mkdir -p plog/tmp-bad && cp plog/plog-only/chemistry-info.txt plog/tmp-bad/')
    err = read_chemistry(folder='plog/tmp-bad', mech_name=mech_name)
    call verdict('refusal: missing chemistry-Plog.dat -> ios = 3', err == 3)
    call free_chemistry_data()

    ! 2. Wrong format header -> ios = 4
    call write_bad('format 2', 'reactions 1', 'pressures 2', '1e5 1e6', 'temperatures 100 101', '100 0 1 2', '101 0 1 2', 'end reaction')
    call verdict('refusal: format 2 -> ios = 4', read_bad() == 4)

    ! 3. Wrong reaction count -> ios = 4
    call write_bad('format 1', 'reactions 2', 'pressures 2', '1e5 1e6', 'temperatures 100 101', '100 0 1 2', '101 0 1 2', 'end reaction')
    call verdict('refusal: wrong reaction count -> ios = 4', read_bad() == 4)

    ! 4. np = 0 -> ios = 4
    call write_bad('format 1', 'reactions 1', 'pressures 0', '', 'temperatures 100 101', '100 0', '101 0', 'end reaction')
    call verdict('refusal: np = 0 -> ios = 4', read_bad() == 4)

    ! 5. Missing end reaction -> ios = 4
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e5 1e6', 'temperatures 100 101', '100 0 1 2', '101 0 1 2', 'end')
    call verdict('refusal: missing end reaction -> ios = 4', read_bad() == 4)

    ! 6. Non-positive pressure -> ios = 5
    call write_bad('format 1', 'reactions 1', 'pressures 2', '0.0 1e6', 'temperatures 100 101', '100 0 1 2', '101 0 1 2', 'end reaction')
    call verdict('refusal: non-positive pressure -> ios = 5', read_bad() == 5)

    ! 7. Non-ascending pressures -> ios = 5
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e6 1e5', 'temperatures 100 101', '100 0 1 2', '101 0 1 2', 'end reaction')
    call verdict('refusal: descending pressures -> ios = 5', read_bad() == 5)

    ! 8. Duplicate pressures -> ios = 5
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e5 1e5', 'temperatures 100 101', '100 0 1 2', '101 0 1 2', 'end reaction')
    call verdict('refusal: duplicate pressures in table -> ios = 5', read_bad() == 5)

    ! 9. Negative k_f -> ios = 5
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e5 1e6', 'temperatures 100 101', '100 0 -1.0 2', '101 0 1 2', 'end reaction')
    call verdict('refusal: negative k_f -> ios = 5', read_bad() == 5)

    ! 10. Non-1-K step -> ios = 6
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e5 1e6', 'temperatures 100 101', '100 0 1 2', '102 0 1 2', 'end reaction')
    call verdict('refusal: non-1-K step -> ios = 6', read_bad() == 6)

    ! 10b. Fractional T outside 1e-8 K tolerance -> ios = 6
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e5 1e6', 'temperatures 100 101', '100.4 0 1 2', '101 0 1 2', 'end reaction')
    call verdict('refusal: fractional T = 100.4 K -> ios = 6', read_bad() == 6)

    ! 10c. Fractional T within 1e-8 K tolerance -> ios = 0
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e5 1e6', 'temperatures 100 101', '100.0000000001 0 1 2', '101 0 1 2', 'end reaction')
    call verdict('acceptance: T = 100.0000000001 K within 1e-8 -> ios = 0', read_bad() == 0)

    ! 10d. Comment and blank line between pressures <np> and values -> ios = 0 with exact values
    open(unit=99, file='plog/tmp-bad/chemistry-Plog.dat', status='replace', action='write')
    write(99,'(A)') 'format 1'
    write(99,'(A)') 'reactions 1'
    write(99,'(A)') 'reaction 1'
    write(99,'(A)') 'pressures 2'
    write(99,'(A)') '# pressures in Pa'
    write(99,'(A)') ''
    write(99,'(A)') '1.5e5 2.5e6'
    write(99,'(A)') 'temperatures 100 101'
    write(99,'(A)') 'data'
    write(99,'(A)') '100 0 1 2'
    write(99,'(A)') '101 0 1 2'
    write(99,'(A)') 'end reaction'
    close(99)
    err = read_chemistry(folder='plog/tmp-bad', mech_name=mech_name)
    ok = (err == 0)
    if (ok) ok = allocated(plog_rxn)
    if (ok) ok = (plog_rxn(1)%np == 2 .and. allocated(plog_rxn(1)%lnp))
    if (ok) ok = (abs(plog_rxn(1)%lnp(1) - log(1.5d5)) <= 1d-14 .and. abs(plog_rxn(1)%lnp(2) - log(2.5d6)) <= 1d-14)
    call verdict('acceptance: comment and blank line before pressure list -> ios = 0 with exact pressures', ok)
    call free_chemistry_data()

    ! 10e. Trailing comment on the pressure line -> ios = 0 with exact values
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1.5e5 2.5e6 # pressures in Pa', &
      'temperatures 100 101', '100 0 1 2', '101 0 1 2', 'end reaction')
    err = read_chemistry(folder='plog/tmp-bad', mech_name=mech_name)
    ok = (err == 0)
    if (ok) ok = allocated(plog_rxn)
    if (ok) ok = (plog_rxn(1)%np == 2 .and. allocated(plog_rxn(1)%lnp))
    if (ok) ok = (abs(plog_rxn(1)%lnp(1) - log(1.5d5)) <= 1d-14 .and. abs(plog_rxn(1)%lnp(2) - log(2.5d6)) <= 1d-14)
    call verdict('acceptance: trailing comment on pressure line -> ios = 0 with exact pressures', ok)
    call free_chemistry_data()

    ! 10f. Multi-line pressure list (with inline comment and blank line) -> ios = 0 with exact values
    open(unit=99, file='plog/tmp-bad/chemistry-Plog.dat', status='replace', action='write')
    write(99,'(A)') 'format 1'
    write(99,'(A)') 'reactions 1'
    write(99,'(A)') 'reaction 1'
    write(99,'(A)') 'pressures 3'
    write(99,'(A)') '1.0e5 5.0e5 # first two levels'
    write(99,'(A)') ''
    write(99,'(A)') '# third level'
    write(99,'(A)') '2.0e6'
    write(99,'(A)') 'temperatures 100 101'
    write(99,'(A)') 'data'
    write(99,'(A)') '100 0 1 2 3'
    write(99,'(A)') '101 0 1 2 3'
    write(99,'(A)') 'end reaction'
    close(99)
    err = read_chemistry(folder='plog/tmp-bad', mech_name=mech_name)
    ok = (err == 0)
    if (ok) ok = allocated(plog_rxn)
    if (ok) ok = (plog_rxn(1)%np == 3 .and. allocated(plog_rxn(1)%lnp))
    if (ok) ok = (abs(plog_rxn(1)%lnp(1) - log(1.0d5)) <= 1d-14 .and. &
      abs(plog_rxn(1)%lnp(2) - log(5.0d5)) <= 1d-14 .and. &
      abs(plog_rxn(1)%lnp(3) - log(2.0d6)) <= 1d-14)
    call verdict('acceptance: pressure list split across two lines -> ios = 0 with exact pressures', ok)
    call free_chemistry_data()

    ! 10g. Fewer than np pressures -> ios = 4
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e5', 'temperatures 100 101', '100 0 1 2', '101 0 1 2', 'end reaction')
    call verdict('refusal: pressure list with fewer than np values -> ios = 4', read_bad() == 4)

    ! 10h. More than np pressures on the line -> ios = 4
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e5 1e6 1e7', 'temperatures 100 101', '100 0 1 2', '101 0 1 2', 'end reaction')
    call verdict('refusal: pressure list with extra value on line -> ios = 4', read_bad() == 4)

    ! 10i. Short data row (missing one k value) -> ios = 4 at the offending temperature (T = 100 K, not T = 101 K)
    open(unit=99, file='plog/tmp-bad/chemistry-Plog.dat', status='replace', action='write')
    write(99,'(A)') 'format 1'
    write(99,'(A)') 'reactions 1'
    write(99,'(A)') 'reaction 1'
    write(99,'(A)') 'pressures 2'
    write(99,'(A)') '1e5 1e6'
    write(99,'(A)') 'temperatures 100 102'
    write(99,'(A)') 'data'
    write(99,'(A)') '100 0 1'
    write(99,'(A)') '101 0 1 2'
    write(99,'(A)') '102 0 1 2'
    write(99,'(A)') 'end reaction'
    close(99)
    call verdict('refusal: short data row -> ios = 4', read_bad() == 4)
    call execute_command_line(trim(self)//' child-short-row > plog/tmp-bad/short.out 2> plog/tmp-bad/short.err', exitstat=err)
    ok = (err == 0)
    if (ok) then
      call execute_command_line('command grep -q -F ''at T = 100 K'' plog/tmp-bad/short.err', exitstat=err)
      ok = (err == 0)
    endif
    call verdict('refusal: short data row reports offending temperature T = 100 K on stderr', ok)

    ! 10j. Data row with an extra value -> ios = 4
    call write_bad('format 1', 'reactions 1', 'pressures 2', '1e5 1e6', 'temperatures 100 101', '100 0 1 2 3', '101 0 1 2', 'end reaction')
    call verdict('refusal: data row with extra value -> ios = 4', read_bad() == 4)

    ! 10k. Blank line, full-line comment, and trailing comment inside data section -> ios = 0 with exact values
    open(unit=99, file='plog/tmp-bad/chemistry-Plog.dat', status='replace', action='write')
    write(99,'(A)') 'format 1'
    write(99,'(A)') 'reactions 1'
    write(99,'(A)') 'reaction 1'
    write(99,'(A)') 'pressures 2'
    write(99,'(A)') '1e5 1e6'
    write(99,'(A)') 'temperatures 100 101'
    write(99,'(A)') 'data'
    write(99,'(A)') '# first row comment'
    write(99,'(A)') ''
    write(99,'(A)') '100 3.5 10.0 20.0 # inline comment'
    write(99,'(A)') ''
    write(99,'(A)') '101 4.5 30.0 40.0'
    write(99,'(A)') 'end reaction'
    close(99)
    err = read_chemistry(folder='plog/tmp-bad', mech_name=mech_name)
    ok = (err == 0)
    if (ok) ok = (allocated(plog_rxn) .and. allocated(kc_plog_tab))
    if (ok) ok = allocated(plog_rxn(1)%lnk)
    if (ok) ok = (abs(kc_plog_tab(100, 1) - 3.5d0) <= 1d-14 .and. &
      abs(plog_rxn(1)%lnk(100, 1) - log(10.0d0)) <= 1d-14 .and. &
      abs(plog_rxn(1)%lnk(100, 2) - log(20.0d0)) <= 1d-14 .and. &
      abs(kc_plog_tab(101, 1) - 4.5d0) <= 1d-14 .and. &
      abs(plog_rxn(1)%lnk(101, 1) - log(30.0d0)) <= 1d-14 .and. &
      abs(plog_rxn(1)%lnk(101, 2) - log(40.0d0)) <= 1d-14)
    call verdict('acceptance: comments and blank lines inside data section -> ios = 0 with exact values', ok)
    call free_chemistry_data()

    ! 11. T grid mismatch with chemistry-Arrhenius.dat -> ios = 6
    deallocate(wm_tab, Ri_tab, species_names)
    ns = 8
    allocate(wm_tab(8), Ri_tab(8), species_names(8))
    species_names = [character(len=s_str_len) :: 'H2', 'O2', 'H', 'O', 'OH', 'H2O', 'H2O2', 'N2']
    wm_tab = [2.016d0, 31.998d0, 1.008d0, 15.999d0, 17.007d0, 18.015d0, 34.014d0, 28.014d0]
    Ri_tab = Runiv / wm_tab
    call execute_command_line('rm -rf plog/tmp-mis && cp -r plog/plog-basic plog/tmp-mis && ' // &
      'sed -i.bak "s/^temperatures 1000 1501/temperatures 1001 1501/" plog/tmp-mis/chemistry-Plog.dat')
    err = read_chemistry(folder='plog/tmp-mis', mech_name=mech_name)
    call verdict('refusal: T grid mismatch with Arrhenius -> ios = 6', err == 6)
    call free_chemistry_data()

    ! 12. Explicit order on a falloff-Troe reaction: accepted, and set on the right reaction 
    deallocate(wm_tab, Ri_tab, species_names)
    ns = 7
    allocate(wm_tab(7), Ri_tab(7), species_names(7))
    species_names = [character(len=s_str_len) :: 'H2', 'O2', 'H2O', 'N2', 'H', 'O', 'OH']
    wm_tab = [2.016d0, 31.998d0, 18.015d0, 28.014d0, 1.008d0, 15.999d0, 17.007d0]
    Ri_tab = Runiv / wm_tab
    call execute_command_line('rm -rf plog/tmp-fo && cp -r stoich/stoich-troe plog/tmp-fo && ' // &
      'sed -i.bak "/^Reaction orders/,\$d" plog/tmp-fo/chemistry-info.txt && ' // &
      'printf "Reaction orders\n1\n2 H2 0.7\n" >> plog/tmp-fo/chemistry-info.txt')
    err = read_chemistry(folder='plog/tmp-fo', mech_name=mech_name)
    call verdict('explicit order on falloff-Troe accepted', err == 0)
    if (err == 0) call verdict('explicit order on falloff-Troe: ord_troe_tab', abs(ord_troe_tab(1, count(rxn_type(1:2) == 1)) - 0.7d0) <= 0d0)
    call free_chemistry_data()

    call execute_command_line('rm -rf plog/tmp-uf plog/tmp-bad plog/tmp-mis plog/tmp-fo')
  end subroutine check_refusals

  subroutine write_bad(l1, l2, l3, l4, l5, l6, l7, l8)
    character(*), intent(in) :: l1, l2, l3, l4, l5, l6, l7, l8
    open(unit=99, file='plog/tmp-bad/chemistry-Plog.dat', status='replace', action='write')
    write(99,'(A)') l1
    write(99,'(A)') l2
    write(99,'(A)') 'reaction 1'
    write(99,'(A)') l3
    if (len_trim(l4) > 0) write(99,'(A)') l4
    write(99,'(A)') l5
    write(99,'(A)') 'data'
    write(99,'(A)') l6
    write(99,'(A)') l7
    write(99,'(A)') l8
    close(99)
  end subroutine write_bad

  integer function read_bad()
    character(64) :: mech_name
    read_bad = read_chemistry(folder='plog/tmp-bad', mech_name=mech_name)
    call free_chemistry_data()
  end function read_bad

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

end program test
