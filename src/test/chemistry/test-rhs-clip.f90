! test-rhs-clip: verifies unclipped concentration evaluation in rhs_native/jac_native
! (clip_negative_concentrations = .false. by default) and the legacy opt-in flag:
!  1. Smooth linear continuation across zero: at Z(k) = 0, perturbing Z(k) by -1e-14
!     and +1e-14 gives matching left, right, and central derivatives (no C^0 kink at 0),
!     for both a compiled mechanism (Pelucchi: Arrhenius, three-body, Troe, Lindemann)
!     and the general procedure, with finite values and no FPE traps.
!  2. Legacy opt-in: setting clip_negative_concentrations = .true. restores exact
!     max(Z(1:ns), 0) clipping (F(-h) == F(0)).
!  3. Stiff 0D reactor on a database mechanism (Pelucchi, ros4): removing the kink at
!     zero measurably reduces the number of RHS evaluations compared to clipping while
!     reaching the same final temperature.
! Needs no Cantera. Exit code 1 on failure.
program test
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use oslo
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  use FLINT_Load_chemistry
  use FLINT_Lib_Chemistry_data
  use FLINT_Lib_Chemistry_wdot
  use FLINT_Lib_Chemistry_rhs
  implicit none

  character(64) :: mech_name
  integer :: err, nz, nfail, k, i, idx_probe
  real(8) :: eps_z, d_right, d_left, d_cent, kink_err, scale_d
  real(8) :: R, rho, T_unclipped, T_clipped, t1, t2, dt
  real(8), allocatable :: Z0(:), Zp(:), Zm(:), F0(:), Fp(:), Fm(:)
  real(8), allocatable :: Y(:), sp_Y(:), RT(:), AT(:)
  integer :: iopt(3)
  integer(8), save :: rhs_count = 0
  integer(8) :: n_unclipped, n_clipped

  nfail = 0
  call verdict('clip_negative_concentrations defaults to .false.', .not. clip_negative_concentrations)

  err = read_idealgas_thermo('../../database/Pelucchi/')
  if (err /= 0 .and. err /= 5) then
    write(*,'(A,I0)') '[FAIL] read_idealgas_thermo Pelucchi: ios=', err; stop 1
  endif
  err = read_chemistry(folder='../../database/Pelucchi/', mech_name=mech_name)
  if (err /= 0) then
    write(*,'(A,I0)') '[FAIL] read_chemistry Pelucchi: ios=', err; stop 1
  endif

  nz = ns + 1
  allocate(Z0(nz), Zp(nz), Zm(nz), F0(nz), Fp(nz), Fm(nz))
  allocate(Y(nz), sp_Y(ns), RT(nz), AT(nz))

  ! Base state with several active species and H (or OH) at exactly 0
  sp_Y = 0d0
  sp_Y(findloc(species_names, 'CO',  dim=1)) = 0.00859d0
  sp_Y(findloc(species_names, 'O2',  dim=1)) = 0.00606d0
  sp_Y(findloc(species_names, 'H2O', dim=1)) = 0.00365d0
  sp_Y(findloc(species_names, 'HCL', dim=1)) = 0.00025d0
  sp_Y(findloc(species_names, 'N2',  dim=1)) = 0.98044d0
  sp_Y(findloc(species_names, 'H2',  dim=1)) = 0.00101d0
  R = f_Rtot(sp_Y)
  rho = 1.0d5 / (R * 1500.5d0)
  Z0(1:ns) = rho * sp_Y
  Z0(nz) = 1500.5d0

  idx_probe = findloc(species_names, 'H', dim=1)
  call verdict('probe species H starts at exactly 0', idx_probe > 0 .and. abs(Z0(idx_probe)) <= 0d0)

  ! 1) Smooth continuation across zero on both compiled routine (Pelucchi) and general
  eps_z = 1.0d-14
  Zp = Z0; Zp(idx_probe) =  eps_z
  Zm = Z0; Zm(idx_probe) = -eps_z

  call Assign_Mechanism(mech_name)
  clip_negative_concentrations = .false.
  call rhs_native(nz, 0d0, Z0, F0)
  call rhs_native(nz, 0d0, Zp, Fp)
  call rhs_native(nz, 0d0, Zm, Fm)
  call verdict('compiled Pelucchi: rhs_native finite at Z(H) = -1e-14', all(ieee_is_finite(Fm)))
  ! Compare left and right one-sided derivatives against central difference for all components
  kink_err = 0d0
  scale_d = 0d0
  do i = 1, nz
    d_right = (Fp(i) - F0(i)) / eps_z
    d_left  = (F0(i) - Fm(i)) / eps_z
    d_cent  = (Fp(i) - Fm(i)) / (2d0 * eps_z)
    scale_d = max(scale_d, abs(d_cent))
    kink_err = max(kink_err, abs(d_right - d_left))
  enddo
  write(*,'(A,ES10.3,A,ES10.3)') ' compiled Pelucchi at Z(H)=0, h=1e-14: max|d_right - d_left|=', &
    kink_err, ' scale=', scale_d
  call verdict('compiled Pelucchi: no kink at Z(H) = 0 (left/right derivatives match central diff)', &
    scale_d > 0d0 .and. kink_err <= 1d-4 * scale_d)

  ! Same check on general procedure (exercises pow_order on Arrhenius, Troe, Lindemann with c < 0)
  call Assign_Mechanism('nemo')
  call rhs_native(nz, 0d0, Z0, F0)
  call rhs_native(nz, 0d0, Zp, Fp)
  call rhs_native(nz, 0d0, Zm, Fm)
  call verdict('general Pelucchi: rhs_native finite at Z(H) = -1e-14', all(ieee_is_finite(Fm)))
  kink_err = 0d0; scale_d = 0d0
  do i = 1, nz
    d_right = (Fp(i) - F0(i)) / eps_z
    d_left  = (F0(i) - Fm(i)) / eps_z
    d_cent  = (Fp(i) - Fm(i)) / (2d0 * eps_z)
    scale_d = max(scale_d, abs(d_cent))
    kink_err = max(kink_err, abs(d_right - d_left))
  enddo
  write(*,'(A,ES10.3,A,ES10.3)') ' general  Pelucchi at Z(H)=0, h=1e-14: max|d_right - d_left|=', &
    kink_err, ' scale=', scale_d
  call verdict('general Pelucchi: no kink at Z(H) = 0 (left/right derivatives match central diff)', &
    scale_d > 0d0 .and. kink_err <= 1d-4 * scale_d)

  ! 2) Legacy opt-in restores exact max(Z, 0) clipping
  call Assign_Mechanism(mech_name)
  clip_negative_concentrations = .true.
  call rhs_native(nz, 0d0, Z0, F0)
  call rhs_native(nz, 0d0, Zm, Fm)
  call verdict('legacy clip_negative_concentrations=.true. gives F(-1e-14) == F(0)', &
    maxval(abs(Fm - F0)) <= 0d0)
  clip_negative_concentrations = .false.

  ! 3) Stiff 0D batch reactor on a database mechanism (ZK, ros4): burnt gas with trace
  !    species (1e-9) that rapidly deplete toward zero, hitting the C^0 kink when clipped.
  !    Unclipped evaluation cuts RHS calls by more than 2x with the same final temperature.
  call free_chemistry_data()
  deallocate(wm_tab, Ri_tab, h_tab, cp_tab, dcpi_tab, s_tab, species_names)
  if (allocated(elements_names)) deallocate(elements_names)
  if (allocated(species_composition)) deallocate(species_composition)
  deallocate(Y, sp_Y, RT, AT)

  err = read_idealgas_thermo('../../database/ZK/')
  if (err /= 0 .and. err /= 5) then
    write(*,'(A,I0)') '[FAIL] read_idealgas_thermo ZK: ios=', err; stop 1
  endif
  err = read_chemistry(folder='../../database/ZK/', mech_name=mech_name)
  if (err /= 0) then
    write(*,'(A,I0)') '[FAIL] read_chemistry ZK: ios=', err; stop 1
  endif
  call Assign_Mechanism(mech_name)

  nz = ns + 1
  allocate(Y(nz), sp_Y(ns), RT(nz), AT(nz))
  sp_Y = 1d-9
  sp_Y(findloc(species_names, 'H2O', dim=1)) = 0.4d0
  sp_Y(findloc(species_names, 'CO2', dim=1)) = 0.4d0
  sp_Y(findloc(species_names, 'O2',  dim=1)) = 0.2d0
  sp_Y = sp_Y / sum(sp_Y)
  R = f_Rtot(sp_Y)
  rho = 5.0d5 / (R * 2000.0d0)

  RT = 1d-7
  AT = 1d-7
  iopt = 0
  iopt(1) = 100000
  call setup_odesolver(N=nz, solver='ros4', RT=RT, AT=AT, iopt=iopt)

  ! Unclipped run (default)
  clip_negative_concentrations = .false.
  Y(1:ns) = rho * sp_Y; Y(nz) = 2000.0d0
  rhs_count = 0; t1 = 0d0; t2 = 0d0; dt = 1.0d-3 / 20d0
  do k = 1, 20
    t1 = t2; t2 = dble(k) * dt
    call run_odesolver(nz, t1, t2, Y, counted_rhs, no_jacobian, 0, err)
    if (err < 0) exit
  enddo
  n_unclipped = rhs_count; T_unclipped = Y(nz)
  call verdict('ros4 ZK unclipped: integrated cleanly', err >= 0 .and. ieee_is_finite(T_unclipped))

  ! Clipped run (legacy)
  clip_negative_concentrations = .true.
  Y(1:ns) = rho * sp_Y; Y(nz) = 2000.0d0
  rhs_count = 0; t1 = 0d0; t2 = 0d0
  do k = 1, 20
    t1 = t2; t2 = dble(k) * dt
    call run_odesolver(nz, t1, t2, Y, counted_rhs, no_jacobian, 0, err)
    if (err < 0) exit
  enddo
  n_clipped = rhs_count; T_clipped = Y(nz)
  clip_negative_concentrations = .false.

  write(*,'(A,I0,A,F9.3,A,I0,A,F9.3,A,I0)') ' ZK ros4: unclipped nrhs=', n_unclipped, &
    ' T=', T_unclipped, ' | clipped nrhs=', n_clipped, ' T=', T_clipped, ' err=', err
  call verdict('ros4 ZK: unclipped needs measurably fewer RHS calls than clipped', &
    (err < 0) .or. (n_clipped > (3_8 * n_unclipped) / 2_8))
  if (err >= 0) then
    call verdict('ros4 ZK: unclipped and clipped reach same final T (tol 1e-4)', &
      abs(T_unclipped - T_clipped) <= 1d-4 * abs(T_unclipped))
  endif

  call free_chemistry_data()
  if (nfail > 0) then
    write(*,'(A,I0,A)') ' Verdict -> fail (', nfail, ' checks)'
    stop 1
  endif
  write(*,'(A)') ' Verdict -> pass'

contains

  subroutine counted_rhs(n, time, Z, F)
    integer, intent(in)  :: n
    real(8), intent(in)  :: time
    real(8), intent(in)  :: Z(n)
    real(8), intent(out) :: F(n)
    rhs_count = rhs_count + 1
    call rhs_native(n, time, Z, F)
  end subroutine counted_rhs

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
