! Verify the sparse `general` chemistry source routine against an independent dense
! reference evaluation (pre-sparsification algorithm) across all reaction types
! (Arrhenius, three-body, Troe, Lindemann, PLOG, explicit/negative/fractional orders,
! fractional stoichiometry, irreversible reactions, and trailing inert species), and
! verify that free_chemistry_data releases all sparse structures cleanly.
program test_general_sparse
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  use FLINT_Lib_Chemistry_data
  use FLINT_Lib_Chemistry_falloff
  use FLINT_Lib_Chemistry_wdot
  use FLINT_Load_chemistry
  implicit none

  real(8) :: max_rel_all
  logical :: ok

  ok = .true.
  max_rel_all = 0d0

  call check_mech('ytf/ytf-mix', 'ytf-mix', ok, max_rel_all)
  call check_mech('../../database/CORIA', 'CORIA-CNRS', ok, max_rel_all)
  call check_mech('../../database/Pelucchi', 'Pelucchi', ok, max_rel_all)

  write(*,'(A,ES12.4)') 'test-general-sparse: overall max rel diff (sparse vs dense) = ', max_rel_all
  if (.not. ok) error stop 1
  write(*,'(A)') 'PASS: test-general-sparse'

contains

  subroutine check_mech(folder, label, ok, max_rel_all)
    character(*), intent(in)    :: folder, label
    logical, intent(inout)      :: ok
    real(8), intent(inout)      :: max_rel_all
    character(64) :: mech_name
    real(8), allocatable :: roi(:), w_sp(:), w_dn(:)
    real(8) :: T_list(3), rel_case, scale, diff, rel
    integer :: err, it, is, n_states
    real(8) :: T_val

    err = read_idealgas_thermo(trim(folder)//'/')
    if (err /= 0 .and. err /= 5) then
      write(*,'(A,I0)') 'FAIL read_idealgas_thermo '//trim(label)//' ios=', err
      ok = .false.; return
    endif
    err = read_chemistry(folder=trim(folder), mech_name=mech_name)
    if (err /= 0) then
      write(*,'(A,I0)') 'FAIL read_chemistry '//trim(label)//' ios=', err
      ok = .false.; return
    endif

    ! Verify sparse structures are populated for every non-empty reaction class
    if (nrc_arrh > 0 .and. (sp_arrh%nr /= nrc_arrh .or. .not. allocated(sp_arrh%fwd_ptr))) then
      write(*,'(A)') 'FAIL sp_arrh not built for '//trim(label); ok = .false.
    endif
    if (nrc_troe > 0 .and. (sp_troe%nr /= nrc_troe .or. .not. allocated(sp_troe%fwd_ptr))) then
      write(*,'(A)') 'FAIL sp_troe not built for '//trim(label); ok = .false.
    endif
    if (nrc_lindemann > 0 .and. (sp_lind%nr /= nrc_lindemann .or. .not. allocated(sp_lind%fwd_ptr))) then
      write(*,'(A)') 'FAIL sp_lind not built for '//trim(label); ok = .false.
    endif
    if (nrc_plog > 0 .and. (sp_plog%nr /= nrc_plog .or. .not. allocated(sp_plog%fwd_ptr))) then
      write(*,'(A)') 'FAIL sp_plog not built for '//trim(label); ok = .false.
    endif

    allocate(roi(ns), w_sp(ns), w_dn(ns))

    T_list(1) = dble(max(T_tab_min + 50, min(1500, T_tab_max - 2)))
    T_list(2) = dble(max(T_tab_min + 100, min(2200, T_tab_max - 2))) + 0.37d0
    T_list(3) = dble(max(T_tab_min + 20, min(900, T_tab_max - 2))) + 0.83d0
    n_states = 3

    rel_case = 0d0
    do it = 1, n_states
      T_val = T_list(it)
      do is = 1, ns
        roi(is) = 0.05d0 / dble(ns) * (1.0d0 + 0.3d0 * sin(dble(is * 7 + it * 13)))
      enddo
      ! State 3 exercises zero and slightly negative trace concentrations
      if (it == 3 .and. ns >= 3) then
        roi(1) = 0.0d0
        roi(2) = -1.0d-12
      endif

      call general(roi, T_val, w_sp)
      call general_dense_ref(roi, T_val, w_dn)

      scale = max(maxval(abs(w_dn)), 1d-30)
      diff = maxval(abs(w_sp - w_dn))
      rel = diff / scale
      if (rel > rel_case) rel_case = rel
    enddo

    write(*,'(A,A,A,ES12.4)') '  ', trim(label), ': max rel diff (sparse vs dense) = ', rel_case
    if (rel_case > max_rel_all) max_rel_all = rel_case
    if (rel_case > 1d-14) then
      write(*,'(A,ES12.4)') 'FAIL '//trim(label)//' exceeded 1e-14: ', rel_case
      ok = .false.
    endif

    deallocate(roi, w_sp, w_dn)
    call free_chemistry_data()
    call free_thermo_local()

    ! Verify all sparse lists were freed by free_chemistry_data
    if (sp_arrh%nr /= 0 .or. allocated(sp_arrh%fwd_ptr) .or. allocated(sp_arrh%tb_sp) .or. &
        sp_troe%nr /= 0 .or. allocated(sp_troe%fwd_ptr) .or. allocated(sp_troe%tb_sp) .or. &
        sp_lind%nr /= 0 .or. allocated(sp_lind%fwd_ptr) .or. allocated(sp_lind%tb_sp) .or. &
        sp_plog%nr /= 0 .or. allocated(sp_plog%fwd_ptr)) then
      write(*,'(A)') 'FAIL free_chemistry_data did not deallocate sparse lists after '//trim(label)
      ok = .false.
    endif
  end subroutine check_mech

  ! Independent dense reference matching the original pre-sparsification general loop
  subroutine general_dense_ref(roi, temp, omegadot)
    real(8), intent(in)  :: roi(ns), temp
    real(8), intent(out) :: omegadot(ns)
    integer :: is, ir, T_i, Tint(2)
    real(8) :: coi(ns), Tdiff, prod_fwd, prod_rev, deltani, k(2)
    real(8) :: rate_fwd, rate_rev, net_rate, coM, pres, lnp

    do is = 1, ns
      coi(is) = roi(is) / Wm_tab(is)
    enddo
    T_i = int(temp)
    Tdiff = temp - T_i
    Tint(1) = T_i
    Tint(2) = T_i + 1
    omegadot = 0d0

    do ir = 1, nrc_arrh
      if (ni1_arrh_tab(ns + 1, ir) > 0d0) then
        coM = 0d0
        do is = 1, ns
          coM = coM + coi(is) * epsch_arrh_tab(is, ir)
        enddo
      else
        coM = 1d0
      endif
      prod_fwd = 1d0; prod_rev = 1d0
      do is = 1, ns
        if (have_orders) then
          if (abs(ord_arrh_tab(is, ir)) > 0d0) prod_fwd = prod_fwd * pow_order(coi(is), ord_arrh_tab(is, ir))
        else
          if (abs(ni1_arrh_tab(is, ir)) > 0d0) prod_fwd = prod_fwd * pow_order(coi(is), ni1_arrh_tab(is, ir))
        endif
        if (abs(ni2_arrh_tab(is, ir)) > 0d0) prod_rev = prod_rev * pow_order(coi(is), ni2_arrh_tab(is, ir))
      enddo
      rate_fwd = f_kf(ir, Tint, Tdiff) * prod_fwd * coM
      rate_rev = f_kb(ir, Tint, Tdiff) * prod_rev * coM
      net_rate = rate_fwd - rate_rev
      do is = 1, ns
        deltani = ni2_arrh_tab(is, ir) - ni1_arrh_tab(is, ir)
        omegadot(is) = omegadot(is) + Wm_tab(is) * deltani * net_rate
      enddo
    enddo

    do ir = 1, nrc_troe
      if (ni1_troe_tab(ns + 1, ir) > 0d0) then
        coM = 0d0
        do is = 1, ns
          coM = coM + coi(is) * epsch_troe_tab(is, ir)
        enddo
      else
        coM = 1d0
      endif
      prod_fwd = 1d0; prod_rev = 1d0
      do is = 1, ns
        if (abs(ni1_troe_tab(is, ir)) > 0d0) prod_fwd = prod_fwd * pow_order(coi(is), ni1_troe_tab(is, ir))
        if (abs(ni2_troe_tab(is, ir)) > 0d0) prod_rev = prod_rev * pow_order(coi(is), ni2_troe_tab(is, ir))
      enddo
      k = f_k_troe(ir, Tint, Tdiff, coM)
      net_rate = k(1) * prod_fwd - k(2) * prod_rev
      do is = 1, ns
        deltani = ni2_troe_tab(is, ir) - ni1_troe_tab(is, ir)
        omegadot(is) = omegadot(is) + Wm_tab(is) * deltani * net_rate
      enddo
    enddo

    do ir = 1, nrc_lindemann
      if (ni1_lind_tab(ns + 1, ir) > 0d0) then
        coM = 0d0
        do is = 1, ns
          coM = coM + coi(is) * epsch_lind_tab(is, ir)
        enddo
      else
        coM = 1d0
      endif
      prod_fwd = 1d0; prod_rev = 1d0
      do is = 1, ns
        if (abs(ni1_lind_tab(is, ir)) > 0d0) prod_fwd = prod_fwd * pow_order(coi(is), ni1_lind_tab(is, ir))
        if (abs(ni2_lind_tab(is, ir)) > 0d0) prod_rev = prod_rev * pow_order(coi(is), ni2_lind_tab(is, ir))
      enddo
      k = f_k_lindemann(ir, Tint, Tdiff, coM)
      net_rate = k(1) * prod_fwd - k(2) * prod_rev
      do is = 1, ns
        deltani = ni2_lind_tab(is, ir) - ni1_lind_tab(is, ir)
        omegadot(is) = omegadot(is) + Wm_tab(is) * deltani * net_rate
      enddo
    enddo

    if (nrc_plog > 0) then
      pres = sum(coi(1:ns)) * Runiv * temp
      if (pres > 0d0) then
        lnp = log(pres)
      else
        lnp = -huge(1d0)
      endif
      do ir = 1, nrc_plog
        prod_fwd = 1d0; prod_rev = 1d0
        do is = 1, ns
          if (have_orders) then
            if (abs(ord_plog_tab(is, ir)) > 0d0) prod_fwd = prod_fwd * pow_order(coi(is), ord_plog_tab(is, ir))
          else
            if (abs(ni1_plog_tab(is, ir)) > 0d0) prod_fwd = prod_fwd * pow_order(coi(is), ni1_plog_tab(is, ir))
          endif
          if (abs(ni2_plog_tab(is, ir)) > 0d0) prod_rev = prod_rev * pow_order(coi(is), ni2_plog_tab(is, ir))
        enddo
        k = f_k_plog(ir, Tint, Tdiff, lnp)
        net_rate = k(1) * prod_fwd - k(2) * prod_rev
        do is = 1, ns
          deltani = ni2_plog_tab(is, ir) - ni1_plog_tab(is, ir)
          omegadot(is) = omegadot(is) + Wm_tab(is) * deltani * net_rate
        enddo
      enddo
    endif
  end subroutine general_dense_ref

  subroutine free_thermo_local()
    if (allocated(Wm_tab))        deallocate(Wm_tab)
    if (allocated(Ri_tab))        deallocate(Ri_tab)
    if (allocated(h_tab))         deallocate(h_tab)
    if (allocated(cp_tab))        deallocate(cp_tab)
    if (allocated(dcpi_tab))      deallocate(dcpi_tab)
    if (allocated(s_tab))         deallocate(s_tab)
    if (allocated(species_names)) deallocate(species_names)
  end subroutine free_thermo_local

end program test_general_sparse
