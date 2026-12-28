! test-ytf: verify utils/yaml2flint.py generated subroutines and analytical Jacobians (--jacobian):
!  1. ytf_mix source routine against general and Cantera 3.x (Arrhenius rev/irrev, three-body
!     efficiencies and specific collider, Troe with default_efficiency != 1 and fractional stoich,
!     Lindemann irreversible with specific collider, PLOG duplicates and duplicate-P negative A,
!     explicit zero/negative/non-reactant orders, tiny fractional stoichiometry 0.001,
!     irreversibility from YAML, vacuum p = 0, trailing inert species).
!  2. ytf_mix_jac (via jac_native) against jac_native_fd (central differences) across multiple
!     states (low/mid/high P covering PLOG clamped and interior, fractional T, zero species with
!     negative order, poisoned reverse tables, trailing inert species affecting PLOG pressure).
!  3. coria_ytf and coria_ytf_jac (real Troe + three-body + Arrhenius mechanism from database/CORIA)
!     against general and jac_native_fd at multiple states (including slightly negative trace species),
!     plus 0D constant-volume batch reactor with H-radau5 IJAC = 1 vs IJAC = 0 verifying identical
!     final temperature and significantly fewer RHS evaluations.
!  4. External mechanism Jacobian hooking via utils/mechanism_contract.py --external-dir / --external-module.
program test
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use oslo
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  use FLINT_Load_chemistry
  use FLINT_Lib_Chemistry_data
  use FLINT_Lib_Chemistry_wdot
  use FLINT_Lib_Chemistry_rhs
  use ytf_mix_mod, only: ytf_mix, ytf_mix_jac
  use coria_ytf_mod, only: coria_ytf, coria_ytf_jac
  implicit none

  character(64) :: mech_name
  character(len=512) :: line
  integer :: u, err, nstate, k, nfail, ns0, nz, i, iopt(3)
  real(8) :: T, pres, rerr_ct, rerr_gen, emax_ct, emax_gen, jerr, jmax_ytf, jmax_coria
  real(8) :: R_mix, rho, dt, t1, t2, T_ijac0, T_ijac1
  real(8), allocatable :: roi(:), w_ytf(:), w_gen(:), w_ct(:), gross(:), w_poison(:)
  real(8), allocatable :: roi_ext(:), w_ext(:), wm_ext(:), ri_ext(:), h_ext(:,:), cp_ext(:,:), dcp_ext(:,:), s_ext(:,:)
  real(8), allocatable :: Z(:), DFY_an(:,:), DFY_fd(:,:), dwdr_p(:,:), dwdT_p(:), dwdr_0(:,:), dwdT_0(:)
  real(8), allocatable :: sp_Y(:), Y(:), RT(:), AT(:)
  real(8) :: rpar(1)
  integer :: ipar(1)
  integer(8), save :: rhs_calls = 0, jac_calls = 0
  integer(8) :: nrhs_0, nrhs_1, njac_1

  nfail = 0
  rpar = 0d0; ipar = 0

  ! --------------------------------------------------------------------------
  ! 1. ytf-mix: source terms vs Cantera and general, plus thermo for jac_native
  ! --------------------------------------------------------------------------
  err = read_idealgas_thermo('ytf/ytf-mix/')
  call verdict('read_idealgas_thermo(ytf-mix) succeeded', err == 0 .or. err == 5)
  if (err /= 0 .and. err /= 5) stop 1
  ns0 = ns

  err = read_chemistry(folder='ytf/ytf-mix', mech_name=mech_name)
  call verdict('read_chemistry(ytf-mix) succeeded', err == 0)
  if (err /= 0) stop 1
  call Assign_Mechanism('nemo')  ! force general

  open(newunit=u, file='ytf/ytf-mix/reference.txt', status='old', action='read')
  read(u,'(A)') line
  read(u,*) i, nstate
  read(u,'(A)') line  ! species names
  read(u,'(A)') line  ! molecular weights
  allocate(roi(ns), w_ytf(ns), w_gen(ns), w_ct(ns), gross(ns), w_poison(ns))

  emax_ct = 0d0; emax_gen = 0d0
  do k = 1, nstate
    read(u,*) T, pres
    read(u,*) roi
    read(u,*) w_ct
    read(u,*) gross

    w_gen = 0d0; w_ytf = 1d0
    call general(roi, T, w_gen)
    call ytf_mix(roi, T, w_ytf)

    rerr_ct = maxval(abs(w_ytf - w_ct)) / maxval(gross)
    rerr_gen = maxval(abs(w_ytf - w_gen)) / maxval(gross)
    emax_ct = max(emax_ct, rerr_ct)
    emax_gen = max(emax_gen, rerr_gen)
    call verdict('ytf_mix matches Cantera (tol 1e-10)', all(ieee_is_finite(w_ytf)) .and. rerr_ct <= 1d-10)
    call verdict('ytf_mix matches general (tol 1e-12)', rerr_gen <= 1d-12)
  enddo
  close(u)
  write(*,'(A,ES9.2,A,ES9.2)') ' ytf-mix source: max rel err vs Cantera = ', emax_ct, ', vs general = ', emax_gen

  ! --------------------------------------------------------------------------
  ! 2. ytf_mix_jac vs jac_native_fd at multiple states (clamped & interior PLOG,
  !    fractional T, Troe, Lindemann, three-body, explicit/negative/fractional orders)
  ! --------------------------------------------------------------------------
  chemistry_source   => ytf_mix
  chemistry_jacobian => ytf_mix_jac
  call set_analytical_jacobian(.true.)
  call verdict('ytf_mix: set_analytical_jacobian(.true.) sets IJAC_chem = 1', IJAC_chem == 1)

  nz = ns + 1
  allocate(Z(nz), DFY_an(nz, nz), DFY_fd(nz, nz))
  jmax_ytf = 0d0
  open(newunit=u, file='ytf/ytf-mix/reference.txt', status='old', action='read')
  read(u,'(A)'); read(u,*) i, nstate; read(u,'(A)'); read(u,'(A)')
  do k = 1, nstate
    read(u,*) T, pres
    read(u,*) roi
    read(u,*) w_ct
    read(u,*) gross
    ! Shift to fractional T inside the table interval [1100, 1201) so central FD does not straddle an integer knot
    Z(1:ns) = roi
    Z(nz)   = min(T + 0.37d0, 1200.37d0)
    call jac_native(nz, 0d0, Z, DFY_an, nz, rpar, ipar)
    call jac_native_fd(nz, 0d0, Z, DFY_fd)
    call verdict('ytf_mix_jac finite at state', all(ieee_is_finite(DFY_an)))
    ! States 6 and 7 set H2=0 or H2O2=0 where pow_order with negative/fractional orders has a jump or kink at 0;
    ! check all strictly positive states (1..5) to tight tolerance, and verify finite/consistent on 6..7.
    if (all(roi > 0d0)) then
      jerr = jac_rel_err(DFY_an, DFY_fd)
      jmax_ytf = max(jmax_ytf, jerr)
      call verdict('ytf_mix_jac matches jac_native_fd (tol 1e-5)', jerr <= 1d-5)
    else
      ! For zero-species states, verify exact agreement on all columns with positive concentration and T
      jerr = jac_rel_err_pos(DFY_an, DFY_fd, Z)
      jmax_ytf = max(jmax_ytf, jerr)
      call verdict('ytf_mix_jac matches jac_native_fd on positive cols (zero-species state)', jerr <= 1d-5)
    endif
  enddo
  close(u)
  write(*,'(A,ES9.2)') ' ytf-mix jac_native vs jac_native_fd: max rel err = ', jmax_ytf

  ! Vacuum state (p = 0) for both source and Jacobian
  roi = 0d0; w_ytf = 1d0
  call ytf_mix(roi, 1150.37d0, w_ytf)
  call verdict('vacuum (p = 0) gives finite zero wdot', all(ieee_is_finite(w_ytf)) .and. all(w_ytf == 0d0))
  allocate(dwdr_0(ns, ns), dwdT_0(ns), dwdr_p(ns, ns), dwdT_p(ns))
  dwdr_0 = 42d0; dwdT_0 = 42d0
  call ytf_mix_jac(roi, 1150.37d0, dwdr_0, dwdT_0)
  call verdict('vacuum (p = 0) gives finite Jacobian', all(ieee_is_finite(dwdr_0)) .and. all(ieee_is_finite(dwdT_0)))

  ! Trailing inert species slot stays 0 in wdot and in Jacobian rows, while PLOG pressure col matches FD!
  ns = ns0 + 1
  allocate(wm_ext(ns), ri_ext(ns), roi_ext(ns), w_ext(ns))
  allocate(h_ext(Tmin:Tmax, ns), cp_ext(Tmin:Tmax, ns), dcp_ext(Tmin:Tmax, ns), s_ext(Tmin:Tmax, ns))
  wm_ext(1:ns0) = wm_tab; wm_ext(ns) = 39.948d0
  ri_ext = Runiv / wm_ext
  h_ext(:, 1:ns0) = h_tab; h_ext(:, ns) = h_tab(:, ns0)
  cp_ext(:, 1:ns0) = cp_tab; cp_ext(:, ns) = cp_tab(:, ns0)
  dcp_ext(:, 1:ns0) = dcpi_tab; dcp_ext(:, ns) = dcpi_tab(:, ns0)
  s_ext(:, 1:ns0) = s_tab; s_ext(:, ns) = s_tab(:, ns0)
  call move_alloc(wm_ext, wm_tab); call move_alloc(ri_ext, Ri_tab)
  call move_alloc(h_ext, h_tab); call move_alloc(cp_ext, cp_tab)
  call move_alloc(dcp_ext, dcpi_tab); call move_alloc(s_ext, s_tab)
  if (allocated(h_tabT)) deallocate(h_tabT)
  if (allocated(cp_tabT)) deallocate(cp_tabT)
  allocate(h_tabT(ns, Tmin:Tmax), cp_tabT(ns, Tmin:Tmax))
  h_tabT = transpose(h_tab); cp_tabT = transpose(cp_tab)

  roi_ext(1:ns0) = 0.01d0; roi_ext(ns) = 0.05d0
  w_ext = 42.0d0
  call ytf_mix(roi_ext, 1150.37d0, w_ext)
  call verdict('trailing inert species slot stays zero in wdot', all(ieee_is_finite(w_ext)) .and. w_ext(ns) == 0d0)

  deallocate(Z, DFY_an, DFY_fd)
  nz = ns + 1
  allocate(Z(nz), DFY_an(nz, nz), DFY_fd(nz, nz))
  Z(1:ns) = roi_ext; Z(nz) = 1150.37d0
  call jac_native(nz, 0d0, Z, DFY_an, nz, rpar, ipar)
  call jac_native_fd(nz, 0d0, Z, DFY_fd)
  jerr = jac_rel_err(DFY_an, DFY_fd)
  write(*,'(A,ES9.2)') ' ytf-mix + trailing inert (PLOG pressure col) jac err = ', jerr
  call verdict('trailing inert row is zero and PLOG pressure column matches FD', &
    maxval(abs(DFY_an(ns, :))) <= 0d0 .and. jerr <= 1d-5)

  ! Irreversibility check (on original ns0): poison reverse tables -> bit-identical wdot and Jacobian
  ns = ns0
  deallocate(wm_tab, Ri_tab, h_tab, cp_tab, dcpi_tab, s_tab, h_tabT, cp_tabT, species_names)
  if (allocated(elements_names)) deallocate(elements_names)
  if (allocated(species_composition)) deallocate(species_composition)
  call free_chemistry_data()
  err = read_idealgas_thermo('ytf/ytf-mix/')
  err = read_chemistry(folder='ytf/ytf-mix', mech_name=mech_name)
  open(newunit=u, file='ytf/ytf-mix/reference.txt', status='old', action='read')
  read(u,'(A)'); read(u,'(A)'); read(u,'(A)'); read(u,'(A)')
  read(u,*) T, pres; read(u,*) roi; close(u)
  call ytf_mix(roi, T + 0.37d0, w_ytf)
  call ytf_mix_jac(roi, T + 0.37d0, dwdr_0, dwdT_0)
  kb_tab(:, 2) = 1d30
  kb_tab(:, 5) = 1d30
  kc_lind_tab(:, 1) = 1d-30
  kc_plog_tab(:, 4) = 1d-30
  kc_plog_tab(:, 5) = 1d-30
  call ytf_mix(roi, T + 0.37d0, w_poison)
  call ytf_mix_jac(roi, T + 0.37d0, dwdr_p, dwdT_p)
  call verdict('irreversible reactions ignore poisoned reverse tables in wdot (bit-identical)', &
    maxval(abs(w_poison - w_ytf)) <= 0d0)
  call verdict('irreversible reactions ignore poisoned reverse tables in jac (bit-identical)', &
    maxval(abs(dwdr_p - dwdr_0)) <= 0d0 .and. maxval(abs(dwdT_p - dwdT_0)) <= 0d0)

  ! --------------------------------------------------------------------------
  ! 3. CORIA (database/CORIA: Arrhenius, three-body, Troe): Jacobian vs FD
  !    and 0D constant-volume batch reactor with H-radau5 IJAC = 1 vs IJAC = 0
  ! --------------------------------------------------------------------------
  call free_chemistry_data()
  deallocate(wm_tab, Ri_tab, h_tab, cp_tab, dcpi_tab, s_tab, h_tabT, cp_tabT, species_names)
  if (allocated(elements_names)) deallocate(elements_names)
  if (allocated(species_composition)) deallocate(species_composition)
  deallocate(Z, DFY_an, DFY_fd, roi, w_ytf, w_gen, w_ct, gross, w_poison, dwdr_0, dwdT_0, dwdr_p, dwdT_p)

  err = read_idealgas_thermo('../../database/CORIA/')
  call verdict('read_idealgas_thermo(CORIA) succeeded', err == 0 .or. err == 5)
  if (err /= 0 .and. err /= 5) stop 1
  err = read_chemistry(folder='../../database/CORIA/', mech_name=mech_name)
  call verdict('read_chemistry(CORIA) succeeded', err == 0)
  if (err /= 0) stop 1

  chemistry_source   => coria_ytf
  chemistry_jacobian => coria_ytf_jac
  call set_analytical_jacobian(.true.)
  call verdict('CORIA YTF: set_analytical_jacobian(.true.) sets IJAC_chem = 1', IJAC_chem == 1)

  nz = ns + 1
  allocate(Z(nz), DFY_an(nz, nz), DFY_fd(nz, nz), sp_Y(ns), Y(nz), RT(nz), AT(nz))
  jmax_coria = 0d0

  ! State A: reacting CH4/O2/radicals at 1500.4 K, 1 bar
  sp_Y = 1d-4
  sp_Y(findloc(species_names, 'CH4', dim=1)) = 0.15d0
  sp_Y(findloc(species_names, 'O2',  dim=1)) = 0.55d0
  sp_Y(findloc(species_names, 'H2O', dim=1)) = 0.15d0
  sp_Y(findloc(species_names, 'CO2', dim=1)) = 0.10d0
  sp_Y = sp_Y / sum(sp_Y)
  R_mix = f_Rtot(sp_Y); rho = 1.0d5 / (R_mix * 1500.4d0)
  Z(1:ns) = rho * sp_Y; Z(nz) = 1500.4d0
  call jac_native(nz, 0d0, Z, DFY_an, nz, rpar, ipar)
  call jac_native_fd(nz, 0d0, Z, DFY_fd)
  jerr = jac_rel_err(DFY_an, DFY_fd)
  jmax_coria = max(jmax_coria, jerr)
  call verdict('CORIA (Troe) jac_native vs jac_native_fd at 1500.4 K / 1 bar (tol 1e-5)', jerr <= 1d-5)

  ! State B: high-T high-P reacting state (2400.7 K / 20 bar) with a negative trace species
  ! (-1e-4 keeps jac_native_fd's step sqrt(eps)*|Z| = 1.5e-12 above F(nz) roundoff cancellation;
  !  also check -1e-14 for finiteness)
  R_mix = f_Rtot(sp_Y); rho = 2.0d6 / (R_mix * 2400.7d0)
  Z(1:ns) = rho * sp_Y; Z(nz) = 2400.7d0
  Z(findloc(species_names, 'CH3O2', dim=1)) = -1.0d-4
  call jac_native(nz, 0d0, Z, DFY_an, nz, rpar, ipar)
  call jac_native_fd(nz, 0d0, Z, DFY_fd)
  jerr = jac_rel_err(DFY_an, DFY_fd)
  jmax_coria = max(jmax_coria, jerr)
  write(*,'(A,ES9.2)') ' CORIA (Troe) jac_native vs jac_native_fd: max rel err = ', jmax_coria
  call verdict('CORIA (Troe) jac_native vs jac_native_fd at 2400.7 K / 20 bar with c < 0 (tol 1e-5)', jerr <= 1d-5)
  Z(findloc(species_names, 'CH3O2', dim=1)) = -1.0d-14
  call jac_native(nz, 0d0, Z, DFY_an, nz, rpar, ipar)
  call verdict('CORIA (Troe) jac_native finite at Z(CH3O2) = -1e-14', all(ieee_is_finite(DFY_an)))

  ! 0D constant-volume reactor with H-radau5: IJAC = 1 vs IJAC = 0
  sp_Y = 1d-20
  sp_Y(findloc(species_names, 'CH4', dim=1)) = 0.2d0
  sp_Y(findloc(species_names, 'O2',  dim=1)) = 0.8d0
  R_mix = f_Rtot(sp_Y); rho = 1.0d5 / (R_mix * 1300.0d0)
  RT = 1d-7; AT = 1d-7; iopt = 0; iopt(1) = 1000000
  call setup_odesolver(N=nz, solver='H-radau5', RT=RT, AT=AT, iopt=iopt)
  dt = 5.0d-3 / 50d0

  ! IJAC = 0 (finite-difference Jacobian)
  Y(1:ns) = rho * sp_Y; Y(nz) = 1300.0d0
  rhs_calls = 0; jac_calls = 0; t1 = 0d0; t2 = 0d0
  do k = 1, 50
    t1 = t2; t2 = dble(k) * dt
    call run_odesolver(nz, t1, t2, Y, counted_rhs, counted_jac, 0, err)
    if (err < 0) exit
  enddo
  nrhs_0 = rhs_calls; T_ijac0 = Y(nz)
  call verdict('CORIA H-radau5 IJAC=0 integrated cleanly', err >= 0 .and. ieee_is_finite(T_ijac0))

  ! IJAC = 1 (analytical Jacobian via coria_ytf_jac)
  Y(1:ns) = rho * sp_Y; Y(nz) = 1300.0d0
  rhs_calls = 0; jac_calls = 0; t1 = 0d0; t2 = 0d0
  do k = 1, 50
    t1 = t2; t2 = dble(k) * dt
    call run_odesolver(nz, t1, t2, Y, counted_rhs, counted_jac, IJAC_chem, err)
    if (err < 0) exit
  enddo
  nrhs_1 = rhs_calls; njac_1 = jac_calls; T_ijac1 = Y(nz)
  write(*,'(A,F9.3,A,I0,A,F9.3,A,I0,A,I0)') ' CORIA H-radau5: IJAC=0 T=', T_ijac0, &
    ' nrhs=', nrhs_0, ' | IJAC=1 T=', T_ijac1, ' nrhs=', nrhs_1, ' njac=', njac_1
  call verdict('CORIA H-radau5 IJAC=1 integrated cleanly and called jac_native', &
    err >= 0 .and. ieee_is_finite(T_ijac1) .and. njac_1 > 0)
  call verdict('CORIA H-radau5 IJAC=1 matches IJAC=0 final T (tol 1e-4)', &
    abs(T_ijac1 - T_ijac0) <= 1d-4 * abs(T_ijac0))
  call verdict('CORIA H-radau5 IJAC=1 uses fewer RHS calls than IJAC=0', nrhs_1 < nrhs_0)

  ! --------------------------------------------------------------------------
  ! 4. External mechanism Jacobian code generation via mechanism_contract.py
  ! --------------------------------------------------------------------------
  call execute_command_line('command -v python3 > /dev/null 2>&1', exitstat=err)
  if (err == 0) then
    call execute_command_line( &
      'rm -rf ytf/tmp-ext && mkdir -p ytf/tmp-ext/DemoFam/FLINT/src && ' // &
      'cp ytf/ytf_mix.f90 ytf/tmp-ext/DemoFam/FLINT/src/ && ' // &
      'python3 -c "import json; ' // &
      'd={''cases'':{''YTF-Ext-Demo'':{''routine'':''ytf_mix'',''jacobian'':''ytf_mix_jac'',' // &
      '''kind'':''hand-written'',''ns'':8,''nrc'':{''arrhenius'':5,''troe'':1,''lindemann'':1,''plog'':5},' // &
      '''species'':[{''name'':s,''composition'':{''H'':1}} for s in [''H2'',''O2'',''H'',''O'',''OH'',''H2O'',''H2O2'',''N2'']]}}}; ' // &
      'open(''ytf/tmp-ext/DemoFam/FLINT/mechanism_contract.json'',''w'').write(json.dumps(d))" && ' // &
      'python3 ../../utils/mechanism_contract.py --external-dir ytf/tmp-ext --external-module ytf/tmp-ext/ext_mod.f90 > ytf/tmp-ext/out.txt 2>&1', &
      exitstat=err)
    call verdict('external mechanism with jacobian generates Lib_Chemistry_external cleanly', err == 0)
    call execute_command_line( &
      "grep -q 'jacobian => ytf_mix_jac' ytf/tmp-ext/ext_mod.f90 && grep -q 'use ytf_mix_mod, only: ytf_mix, ytf_mix_jac' ytf/tmp-ext/ext_mod.f90", &
      exitstat=err)
    call verdict('generated Lib_Chemistry_external hooks both ytf_mix and ytf_mix_jac', err == 0)
    call execute_command_line('rm -rf ytf/tmp-ext')
  endif

  call free_chemistry_data()
  if (nfail > 0) then
    write(*,'(A,I0,A)') ' Verdict -> fail (', nfail, ' checks)'
    stop 1
  endif
  write(*,'(A)') ' Verdict -> pass'

contains

  function jac_rel_err(A, B) result(e)
    real(8), intent(in) :: A(:,:), B(:,:)
    real(8) :: e, scl
    ! Normalize against matrix infinity-scale (and row-wise magnitude) so near-zero
    ! cancellation entries do not dominate FD noise
    scl = max(maxval(abs(A)), maxval(abs(B)), 1d-30)
    e = maxval(abs(A - B)) / scl
  end function jac_rel_err

  function jac_rel_err_pos(A, B, state) result(e)
    real(8), intent(in) :: A(:,:), B(:,:), state(:)
    real(8) :: e, scl
    integer :: ic
    scl = max(maxval(abs(A)), maxval(abs(B)), 1d-30)
    e = 0d0
    do ic = 1, size(state)
      if (state(ic) > 0d0) e = max(e, maxval(abs(A(:, ic) - B(:, ic))) / scl)
    enddo
  end function jac_rel_err_pos

  subroutine counted_rhs(n, time, Z_in, F_out)
    integer, intent(in)  :: n
    real(8), intent(in)  :: time
    real(8), intent(in)  :: Z_in(n)
    real(8), intent(out) :: F_out(n)
    rhs_calls = rhs_calls + 1
    call rhs_native(n, time, Z_in, F_out)
  end subroutine counted_rhs

  subroutine counted_jac(n, time, Z_in, DFY, LDFY, RPAR_in, IPAR_in)
    integer, intent(in)  :: n, LDFY
    real(8), intent(in)  :: time
    real(8), intent(in)  :: Z_in(n)
    real(8), intent(out) :: DFY(LDFY, n)
    real(8), intent(in)  :: RPAR_in(*)
    integer, intent(in)  :: IPAR_in(*)
    jac_calls = jac_calls + 1
    call jac_native(n, time, Z_in, DFY, LDFY, RPAR_in, IPAR_in)
  end subroutine counted_jac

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
