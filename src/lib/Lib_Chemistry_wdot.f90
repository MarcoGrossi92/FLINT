
module FLINT_Lib_Chemistry_wdot
  use iso_fortran_env, only: error_unit
  use FLINT_Lib_Chemistry_data, only: pow_order
  implicit none

  !> Fallback policy of Assign_Mechanism for a name that is not hooked: .false.
  !> (default) selects the general procedure and prints a WARNING on stdout and
  !> on the error unit; .true. refuses the name (error stop). The environment
  !> variable FLINT_STRICT_MECHANISM=1|true|yes|on turns it on as well.
  logical, public :: FLINT_strict_mechanism = .false.

  !> Concrete procedure pointing to one of the subroutine realizations
  procedure(chemsource_if), pointer, public :: chemistry_source

  !> Concrete procedure pointing to the analytical Jacobian of `chemistry_source`
  !> (null when the active mechanism has no analytical Jacobian yet; callers
  !> must fall back to finite-difference Jacobian in that case).
  procedure(chemjac_if), pointer, public :: chemistry_jacobian => null()

  !> Assign_Mechanism called with a hooked name before the species and rate tables were loaded:
  !> the routine (and Jacobian) it selected, kept here while chemistry_source (chemistry_jacobian)
  !> point to a first-call procedure that checks the mechanism contract, points them to the
  !> routine itself and goes on with the call.
  character(len=:), allocatable :: deferred_name
  procedure(chemsource_if), pointer :: deferred_source => null()
  procedure(chemjac_if), pointer :: deferred_jacobian => null()
  private :: deferred_name, deferred_source, deferred_jacobian
  private :: run_deferred_contract, source_first_call, jacobian_first_call

  !> Abstract interface relative to the finite-rate reactions source procedure
  abstract interface
  subroutine chemsource_if(roi,temp,omegadot)
    use FLINT_Lib_Thermodynamic
    use FLINT_Lib_Chemistry_data
    implicit none
    integer :: is, T_i, Tint(2)
    real(8), intent(inout) :: roi(ns)
    real(8), intent(in) :: temp
    real(8), intent(out) :: omegadot(ns)
    real(8) :: coi(ns+1), Tdiff
  end subroutine chemsource_if
  end interface

  !> Abstract interface for the analytical chemistry Jacobian.
  !>   dwdr(i,j) = d omegadot(i) / d roi(j)
  !>   dwdT(i)   = d omegadot(i) / d T
  abstract interface
  subroutine chemjac_if(roi,temp,dwdr,dwdT)
    use FLINT_Lib_Thermodynamic
    implicit none
    real(8), intent(in)  :: roi(ns), temp
    real(8), intent(out) :: dwdr(ns,ns)
    real(8), intent(out) :: dwdT(ns)
  end subroutine chemjac_if
  end interface

contains

  subroutine Assign_Mechanism(mad_world)
    use FLINT_Lib_Chemistry_data, only: general_selected, have_orders, ni1_arrh_tab, warn_no_orders_block
    use WD_mod
    use globH2_mod
    use JLRs_mod
    use smooke_mod
    use coria_mod
    use ZK_mod
    use coronetti_mod
    use singh_mod
    use troyes_mod
    use ecker_mod
    use cross_mod
    use pelucchi_mod
    use ONERA7_mod
    use sandiego_mod
    use FFCMy_12_mod
    use Gerlinger9_mod
    use FLINT_Lib_Chemistry_contract, only: check_mechanism_contract
    use FLINT_Lib_Chemistry_external, only: external_mechanism
    implicit none
    character(*), intent(in) :: mad_world
    logical :: hooked, ok, loaded

    ! Default: no analytical Jacobian available. Each mechanism that has one
    ! overrides this below.
    chemistry_jacobian => null()
    deferred_source => null(); deferred_jacobian => null()
    hooked = .true.
    general_selected = .false.

    select case(mad_world)
    case('WD')
      chemistry_source => WD
    case('JLR-Nasuti')
      chemistry_source => JLR
    case('Frassoldati')
      chemistry_source => Frassoldati
    case('Smooke')
      chemistry_source => smooke
    case('CORIA-CNRS')
      chemistry_source => coria
    case('ZK')
      chemistry_source => ZK
    case('CoronettiC4H6')
      chemistry_source => Coronetti
    case('CKJLR-10sp')
      chemistry_source => CKJLR10sp
    case('Singh')
      chemistry_source => Singh
    case('Singh-WC32')
      chemistry_source => Singh_WC32
    case('Frolov')
      chemistry_source => Frolov
    case('Nassini')
      chemistry_source => Nassini_4
    case('Troyes')
      chemistry_source => troyes
    case('Ecker')
      chemistry_source => ecker
    case('Cross')
      chemistry_source => cross
    case('Pelucchi')
      chemistry_source => pelucchi
    case('WD-Andersen')
      chemistry_source => Andersen
    case('OSK')
      chemistry_source => OSK
    case('ONERA-7')
      chemistry_source   => ONERA_7
      chemistry_jacobian => ONERA_7_jac
    case('Frolov_nopressure')
      chemistry_source   => Frolov_nopressure
      chemistry_jacobian => Frolov_nopressure_jac
    case('SanDiego')
      chemistry_source => sandiego20161214
    case('FFCMy-12')
      chemistry_source => FFCMy_12
    case('Gerlinger-9')
      chemistry_source => Gerlinger9

    case default
      ! an external mechanism (database/external, module FLINT_Lib_Chemistry_external), else the general procedure
      call external_mechanism(mad_world, hooked, chemistry_source, chemistry_jacobian)
      if (.not. hooked) then
        write(*,*) "[WARNING] Explicit procedure for "//trim(mad_world)//" not found, defaulting to the general procedure"
        write(error_unit,'(A)') "[WARNING] FLINT Assign_Mechanism: explicit procedure for "//trim(mad_world)// &
          " not found, defaulting to the general procedure"
        if (strict_mechanism()) then
          write(*,'(A)') "[ERROR] FLINT Assign_Mechanism: mechanism "//trim(mad_world)// &
            " is not hooked and strict mode is on (FLINT_STRICT_MECHANISM / FLINT_strict_mechanism)"
          write(error_unit,'(A)') "[ERROR] FLINT Assign_Mechanism: mechanism "//trim(mad_world)// &
            " is not hooked and strict mode is on (FLINT_STRICT_MECHANISM / FLINT_strict_mechanism)"
          error stop 1
        endif
        chemistry_source => general
        general_selected = .true.
        if (allocated(ni1_arrh_tab) .and. .not. have_orders) call warn_no_orders_block()   ! tables already loaded
      endif
    end select

    ! Mechanism contract: a hooked name selects a compiled routine whose species
    ! slots and reaction tables are fixed; the loaded data must match them
    ! (see FLINT_Lib_Chemistry_contract for the rules). The check needs the tables
    ! (read_idealgas_thermo, read_chemistry): when they are not loaded yet, the
    ! routine is selected as before (the tables loaded later are the ones it uses),
    ! a WARNING is printed and the check runs at the first call of chemistry_source
    ! or chemistry_jacobian, with the same refusal on a mismatch.
    if (hooked) then
      call check_mechanism_contract(mad_world, ok, loaded)
      if (.not. loaded) then
        write(*,'(A)') "[WARNING] FLINT Assign_Mechanism: mechanism "//trim(mad_world)// &
          " selected before its species and rate tables were loaded (read_idealgas_thermo, read_chemistry):"// &
          " its contract is checked at the first chemistry call"
        write(error_unit,'(A)') "[WARNING] FLINT Assign_Mechanism: mechanism "//trim(mad_world)// &
          " selected before its species and rate tables were loaded (read_idealgas_thermo, read_chemistry):"// &
          " its contract is checked at the first chemistry call"
        deferred_name = mad_world
        deferred_source => chemistry_source
        chemistry_source => source_first_call
        if (associated(chemistry_jacobian)) then
          deferred_jacobian => chemistry_jacobian
          chemistry_jacobian => jacobian_first_call
        endif
      else if (.not. ok) then
        error stop '[ERROR] FLINT Assign_Mechanism: mechanism contract violated (see the two lists above)'
      endif
    endif

  end subroutine Assign_Mechanism


  !> Contract check deferred by Assign_Mechanism (tables not loaded when it was called): runs at the
  !> first call of chemistry_source or chemistry_jacobian, and stops on a mismatch or when the
  !> tables are still not loaded; then the two pointers are set to the routine selected by
  !> Assign_Mechanism. Inside an OpenMP region: with FLINT compiled with OpenMP the critical section
  !> lets one thread check while the others wait; compiled without OpenMP, threads that arrive
  !> together may each run the check, and all end on the selected routine (assigned from the copies).
  subroutine run_deferred_contract()
    use FLINT_Lib_Chemistry_contract, only: check_mechanism_contract
    implicit none
    logical :: ok
    procedure(chemsource_if), pointer :: src   ! no initialisation: it would make the copies SAVEd, shared by the threads
    procedure(chemjac_if),    pointer :: jac
    ! local copies: in a library compiled without OpenMP the critical section below is only a comment, and a
    ! second thread may find deferred_source nulled by the first between the test and the assignment
    !$omp critical (flint_deferred_contract)
    src => deferred_source
    jac => deferred_jacobian
    if (associated(src)) then
      call check_mechanism_contract(deferred_name, ok)
      if (.not. ok) error stop '[ERROR] FLINT: mechanism contract check failed at the first chemistry call (see the [ERROR] lines)'
      chemistry_source => src
      if (associated(jac)) chemistry_jacobian => jac
      deferred_source => null(); deferred_jacobian => null()
    endif
    !$omp end critical (flint_deferred_contract)
  end subroutine run_deferred_contract

  !> chemistry_source after an Assign_Mechanism that preceded the loading of the tables
  subroutine source_first_call(roi,temp,omegadot)
    use FLINT_Lib_Thermodynamic
    implicit none
    real(8), intent(inout) :: roi(ns)
    real(8), intent(in) :: temp
    real(8), intent(out) :: omegadot(ns)
    call run_deferred_contract()
    call chemistry_source(roi, temp, omegadot)
  end subroutine source_first_call

  !> chemistry_jacobian after an Assign_Mechanism that preceded the loading of the tables
  subroutine jacobian_first_call(roi,temp,dwdr,dwdT)
    use FLINT_Lib_Thermodynamic
    implicit none
    real(8), intent(in)  :: roi(ns), temp
    real(8), intent(out) :: dwdr(ns,ns)
    real(8), intent(out) :: dwdT(ns)
    call run_deferred_contract()
    call chemistry_jacobian(roi, temp, dwdr, dwdT)
  end subroutine jacobian_first_call

  !> Strict fallback policy: the module flag or the environment variable FLINT_STRICT_MECHANISM,
  !> read case-insensitively: 1/true/yes/on turn strict mode on, 0/false/no/off (or an empty value)
  !> leave the module flag as it is; any other value is reported with a WARNING on both units and
  !> ignored (a value such as 'Yes' or 'On' was silently ignored by an exact-case comparison).
  function strict_mechanism() result(strict)
    implicit none
    logical :: strict
    character(len=64) :: val
    integer :: istat, k, c
    strict = FLINT_strict_mechanism
    val = ''
    call get_environment_variable('FLINT_STRICT_MECHANISM', value=val, status=istat)
    if (istat == 1 .or. istat == 2) return      ! not set / no environment on this processor
    val = adjustl(val)
    do k = 1, len_trim(val)
      c = iachar(val(k:k))
      if (c >= iachar('A') .and. c <= iachar('Z')) val(k:k) = achar(c + 32)
    enddo
    if (istat == 0) then
      select case (trim(val))
      case ('1', 'true', 'yes', 'on')
        strict = .true.
        return
      case ('', '0', 'false', 'no', 'off')
        return
      end select
    endif
    write(*,'(A)') "[WARNING] FLINT Assign_Mechanism: FLINT_STRICT_MECHANISM='"//trim(val)// &
      "' is not one of 1/true/yes/on or 0/false/no/off: ignored"
    write(error_unit,'(A)') "[WARNING] FLINT Assign_Mechanism: FLINT_STRICT_MECHANISM='"//trim(val)// &
      "' is not one of 1/true/yes/on or 0/false/no/off: ignored"
  end function strict_mechanism

  ! General mechanism (sparse reaction-species lists built by read_chemistry)
  subroutine general(roi,temp,omegadot)
    use FLINT_Lib_Thermodynamic
    use FLINT_Lib_Chemistry_data
    use FLINT_Lib_Chemistry_falloff
    implicit none
    real(8), intent(inout) :: roi(ns)
    real(8), intent(in) :: temp
    real(8), intent(out) :: omegadot(ns)
    ! Local
    integer :: is, ir, idx, T_i, Tint(2)
    real(8) :: coi(ns), Tdiff, ctot, c
    real(8) :: prod_fwd, prod_rev, k(2), kf, kb
    real(8) :: rate_fwd, rate_rev, net_rate, coM
    real(8) :: pres, lnp

    ctot = 0.d0
    do is = 1, ns
      c = roi(is) / Wm_tab(is)  ! kmol/m^3
      coi(is) = c
      ctot = ctot + c
    enddo

    T_i = int(temp)
    Tdiff  = temp - T_i
    Tint(1) = T_i
    Tint(2) = T_i + 1

    ! Accumulate molar production rates [kmol/(m^3 s)]; scale by Wm_tab once at the end
    omegadot(:) = 0.d0

    ! Loop over Arrhenius reactions
    do ir = 1, nrc_arrh
      if (sp_arrh%has_tb(ir)) then
        coM = sp_arrh%tb_base(ir) * ctot
        do idx = sp_arrh%tb_ptr(ir), sp_arrh%tb_ptr(ir + 1) - 1
          coM = coM + sp_arrh%tb_delta(idx) * coi(sp_arrh%tb_sp(idx))
        enddo
      else
        coM = 1.d0
      endif

      prod_fwd = 1.0d0
      do idx = sp_arrh%fwd_ptr(ir), sp_arrh%fwd_ptr(ir + 1) - 1
        c = coi(sp_arrh%fwd_sp(idx))
        select case (sp_arrh%fwd_kind(idx))
        case (1)
          prod_fwd = prod_fwd * c
        case (2)
          prod_fwd = prod_fwd * (c * c)
        case (3)
          prod_fwd = prod_fwd * (c * c * c)
        case default
          prod_fwd = prod_fwd * pow_order(c, sp_arrh%fwd_ord(idx))
        end select
      enddo

      kf = f_kf(ir, Tint, Tdiff)
      kb = f_kb(ir, Tint, Tdiff)
      rate_fwd = kf * prod_fwd * coM
      if (abs(kb) > 0d0) then
        prod_rev = 1.0d0
        do idx = sp_arrh%rev_ptr(ir), sp_arrh%rev_ptr(ir + 1) - 1
          c = coi(sp_arrh%rev_sp(idx))
          select case (sp_arrh%rev_kind(idx))
          case (1)
            prod_rev = prod_rev * c
          case (2)
            prod_rev = prod_rev * (c * c)
          case (3)
            prod_rev = prod_rev * (c * c * c)
          case default
            prod_rev = prod_rev * pow_order(c, sp_arrh%rev_ord(idx))
          end select
        enddo
        rate_rev = kb * prod_rev * coM
      else
        rate_rev = 0.0d0
      endif
      net_rate = rate_fwd - rate_rev

      do idx = sp_arrh%net_ptr(ir), sp_arrh%net_ptr(ir + 1) - 1
        is = sp_arrh%net_sp(idx)
        omegadot(is) = omegadot(is) + sp_arrh%net_dnu(idx) * net_rate
      enddo
    enddo

    ! Loop over falloff-Troe reactions
    do ir = 1, nrc_troe
      if (sp_troe%has_tb(ir)) then
        coM = sp_troe%tb_base(ir) * ctot
        do idx = sp_troe%tb_ptr(ir), sp_troe%tb_ptr(ir + 1) - 1
          coM = coM + sp_troe%tb_delta(idx) * coi(sp_troe%tb_sp(idx))
        enddo
      else
        coM = 1.d0
      endif

      k = f_k_troe(ir, Tint, Tdiff, coM)
      prod_fwd = 1.0d0
      do idx = sp_troe%fwd_ptr(ir), sp_troe%fwd_ptr(ir + 1) - 1
        c = coi(sp_troe%fwd_sp(idx))
        select case (sp_troe%fwd_kind(idx))
        case (1)
          prod_fwd = prod_fwd * c
        case (2)
          prod_fwd = prod_fwd * (c * c)
        case (3)
          prod_fwd = prod_fwd * (c * c * c)
        case default
          prod_fwd = prod_fwd * pow_order(c, sp_troe%fwd_ord(idx))
        end select
      enddo
      rate_fwd = k(1) * prod_fwd

      if (abs(k(2)) > 0d0) then
        prod_rev = 1.0d0
        do idx = sp_troe%rev_ptr(ir), sp_troe%rev_ptr(ir + 1) - 1
          c = coi(sp_troe%rev_sp(idx))
          select case (sp_troe%rev_kind(idx))
          case (1)
            prod_rev = prod_rev * c
          case (2)
            prod_rev = prod_rev * (c * c)
          case (3)
            prod_rev = prod_rev * (c * c * c)
          case default
            prod_rev = prod_rev * pow_order(c, sp_troe%rev_ord(idx))
          end select
        enddo
        rate_rev = k(2) * prod_rev
      else
        rate_rev = 0.0d0
      endif
      net_rate = rate_fwd - rate_rev

      do idx = sp_troe%net_ptr(ir), sp_troe%net_ptr(ir + 1) - 1
        is = sp_troe%net_sp(idx)
        omegadot(is) = omegadot(is) + sp_troe%net_dnu(idx) * net_rate
      enddo
    enddo

    ! Loop over falloff-Lindemann reactions
    do ir = 1, nrc_lindemann
      if (sp_lind%has_tb(ir)) then
        coM = sp_lind%tb_base(ir) * ctot
        do idx = sp_lind%tb_ptr(ir), sp_lind%tb_ptr(ir + 1) - 1
          coM = coM + sp_lind%tb_delta(idx) * coi(sp_lind%tb_sp(idx))
        enddo
      else
        coM = 1.d0
      endif

      k = f_k_lindemann(ir, Tint, Tdiff, coM)
      prod_fwd = 1.0d0
      do idx = sp_lind%fwd_ptr(ir), sp_lind%fwd_ptr(ir + 1) - 1
        c = coi(sp_lind%fwd_sp(idx))
        select case (sp_lind%fwd_kind(idx))
        case (1)
          prod_fwd = prod_fwd * c
        case (2)
          prod_fwd = prod_fwd * (c * c)
        case (3)
          prod_fwd = prod_fwd * (c * c * c)
        case default
          prod_fwd = prod_fwd * pow_order(c, sp_lind%fwd_ord(idx))
        end select
      enddo
      rate_fwd = k(1) * prod_fwd

      if (abs(k(2)) > 0d0) then
        prod_rev = 1.0d0
        do idx = sp_lind%rev_ptr(ir), sp_lind%rev_ptr(ir + 1) - 1
          c = coi(sp_lind%rev_sp(idx))
          select case (sp_lind%rev_kind(idx))
          case (1)
            prod_rev = prod_rev * c
          case (2)
            prod_rev = prod_rev * (c * c)
          case (3)
            prod_rev = prod_rev * (c * c * c)
          case default
            prod_rev = prod_rev * pow_order(c, sp_lind%rev_ord(idx))
          end select
        enddo
        rate_rev = k(2) * prod_rev
      else
        rate_rev = 0.0d0
      endif
      net_rate = rate_fwd - rate_rev

      do idx = sp_lind%net_ptr(ir), sp_lind%net_ptr(ir + 1) - 1
        is = sp_lind%net_sp(idx)
        omegadot(is) = omegadot(is) + sp_lind%net_dnu(idx) * net_rate
      enddo
    enddo

    ! Loop over pressure-dependent Arrhenius (PLOG) reactions
    if (nrc_plog > 0) then
      ! Ideal-gas pressure from molar concentrations [kmol/m^3] and temperature [K] -> [Pa]
      pres = ctot * Runiv * temp
      if (pres > 0d0) then
        lnp = log(pres)
      else
        lnp = -huge(1d0)
      endif
      do ir = 1, nrc_plog
        k = f_k_plog(ir, Tint, Tdiff, lnp)
        prod_fwd = 1.0d0
        do idx = sp_plog%fwd_ptr(ir), sp_plog%fwd_ptr(ir + 1) - 1
          c = coi(sp_plog%fwd_sp(idx))
          select case (sp_plog%fwd_kind(idx))
          case (1)
            prod_fwd = prod_fwd * c
          case (2)
            prod_fwd = prod_fwd * (c * c)
          case (3)
            prod_fwd = prod_fwd * (c * c * c)
          case default
            prod_fwd = prod_fwd * pow_order(c, sp_plog%fwd_ord(idx))
          end select
        enddo
        rate_fwd = k(1) * prod_fwd

        if (abs(k(2)) > 0d0) then
          prod_rev = 1.0d0
          do idx = sp_plog%rev_ptr(ir), sp_plog%rev_ptr(ir + 1) - 1
            c = coi(sp_plog%rev_sp(idx))
            select case (sp_plog%rev_kind(idx))
            case (1)
              prod_rev = prod_rev * c
            case (2)
              prod_rev = prod_rev * (c * c)
            case (3)
              prod_rev = prod_rev * (c * c * c)
            case default
              prod_rev = prod_rev * pow_order(c, sp_plog%rev_ord(idx))
            end select
          enddo
          rate_rev = k(2) * prod_rev
        else
          rate_rev = 0.0d0
        endif
        net_rate = rate_fwd - rate_rev

        do idx = sp_plog%net_ptr(ir), sp_plog%net_ptr(ir + 1) - 1
          is = sp_plog%net_sp(idx)
          omegadot(is) = omegadot(is) + sp_plog%net_dnu(idx) * net_rate
        enddo
      enddo
    endif

    do is = 1, ns
      omegadot(is) = omegadot(is) * Wm_tab(is)
    enddo

  end subroutine general

end module FLINT_Lib_Chemistry_wdot
