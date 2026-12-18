! test-ytf: verify utils/YTF.py generated subroutine against both FLINT's general procedure
! and Cantera 3.x reference values on ytf-mix (Arrhenius rev/irrev, three-body efficiencies
! and specific collider, Troe with default_efficiency != 1 and fractional stoich, Lindemann
! irreversible with specific collider, PLOG duplicates, duplicate-P negative A, explicit
! zero/negative/non-reactant orders, and tiny fractional stoichiometry 0.001).
! Also verifies irreversibility is taken from YAML (poisoning reverse tables does not change
! ytf_mix), vacuum (p = 0) gives finite zero rates, and a trailing inert species stays 0.
program test
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_chemistry
  use FLINT_Lib_Chemistry_data
  use FLINT_Lib_Chemistry_wdot
  use ytf_mix_mod, only: ytf_mix
  implicit none
  character(64) :: mech_name
  character(len=512) :: line
  integer :: u, err, nstate, k, nfail, ns0
  real(8) :: T, pres, rerr_ct, rerr_gen, emax_ct, emax_gen
  real(8), allocatable :: roi(:), w_ytf(:), w_gen(:), w_ct(:), gross(:), w_poison(:)
  real(8), allocatable :: roi_ext(:), w_ext(:), wm_ext(:), ri_ext(:)

  nfail = 0
  open(newunit=u, file='ytf/ytf-mix/reference.txt', status='old', action='read')
  read(u,'(A)') line
  read(u,*) ns, nstate
  ns0 = ns
  allocate(wm_tab(ns), Ri_tab(ns), species_names(ns))
  read(u,*) species_names
  read(u,*) wm_tab
  Ri_tab = Runiv / wm_tab
  allocate(roi(ns), w_ytf(ns), w_gen(ns), w_ct(ns), gross(ns), w_poison(ns))

  err = read_chemistry(folder='ytf/ytf-mix', mech_name=mech_name)
  call verdict('read_chemistry(ytf-mix) succeeded', err == 0)
  if (err /= 0) stop 1
  call Assign_Mechanism('nemo')  ! force general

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
    if (rerr_ct > 1d-10 .or. rerr_gen > 1d-12) then
      write(*,'(A,I0,A,F7.1,A,ES10.3,A,ES10.3,A,ES10.3)') '  [DEBUG] state ', k, ' T=', T, ' p=', pres, &
        ' err_ct=', rerr_ct, ' err_gen=', rerr_gen
    endif
    call verdict('ytf_mix matches Cantera (tol 1e-10)', all(ieee_is_finite(w_ytf)) .and. rerr_ct <= 1d-10)
    call verdict('ytf_mix matches general (tol 1e-12)', rerr_gen <= 1d-12)
  enddo
  close(u)
  write(*,'(A,ES9.2,A,ES9.2)') ' ytf-mix: max rel err vs Cantera = ', emax_ct, ', vs general = ', emax_gen

  ! Irreversibility check: poison kb_tab for irrev Arrhenius (slots 2 and 5) and kc_lind_tab(1) and kc_plog_tab(4,5)
  ! Re-use last state with all species nonzero: state 3
  open(newunit=u, file='ytf/ytf-mix/reference.txt', status='old', action='read')
  read(u,'(A)'); read(u,'(A)'); read(u,'(A)'); read(u,'(A)')
  read(u,*) T, pres; read(u,*) roi; close(u)
  call ytf_mix(roi, T, w_ytf)
  kb_tab(:, 2) = 1d30
  kb_tab(:, 5) = 1d30
  kc_lind_tab(:, 1) = 1d-30
  kc_plog_tab(:, 4) = 1d-30
  kc_plog_tab(:, 5) = 1d-30
  call ytf_mix(roi, T, w_poison)
  call verdict('irreversible reactions ignore poisoned reverse tables (bit-identical)', all(w_poison == w_ytf))

  ! Vacuum state (p = 0)
  roi = 0d0; w_ytf = 1d0
  call ytf_mix(roi, 1150.0d0, w_ytf)
  call verdict('vacuum (p = 0) gives finite zero wdot', all(ieee_is_finite(w_ytf)) .and. all(w_ytf == 0d0))

  ! Trailing inert species slot stays 0
  ns = ns0 + 1
  allocate(wm_ext(ns), ri_ext(ns), roi_ext(ns), w_ext(ns))
  wm_ext(1:ns0) = wm_tab; wm_ext(ns) = 39.948d0
  ri_ext = Runiv / wm_ext
  call move_alloc(wm_ext, wm_tab); call move_alloc(ri_ext, Ri_tab)
  roi_ext(1:ns0) = 0.01d0; roi_ext(ns) = 0.05d0
  w_ext = 42.0d0
  call ytf_mix(roi_ext, 1150.0d0, w_ext)
  call verdict('trailing inert species slot stays zero', all(ieee_is_finite(w_ext)) .and. w_ext(ns) == 0d0)

  call free_chemistry_data()
  if (nfail > 0) then
    write(*,'(A,I0,A)') ' Verdict -> fail (', nfail, ' checks)'
    stop 1
  endif
  write(*,'(A)') ' Verdict -> pass'
contains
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
