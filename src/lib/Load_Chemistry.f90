! ios map
! 0 -> no error
! 1 -> info file not found
! 2 -> error reading info file
! 3 -> table file not found
! 4 -> error reading table file (also: fewer zones than reactions of that type, or malformed chemistry-Plog.dat/chemistry-Chebyshev.dat)
! 5 -> table value not admissible (negative falloff/PLOG rate coefficient, non-finite F_cent/k_c/k_p, or invalid pressures)
! 6 -> rate tables do not cover the thermo temperature range, do not share one temperature grid,
!      or a rate table is not on a 1 K step

module FLINT_Load_Chemistry
  use iso_fortran_env, only: I4 => int32, R8 => real64
  implicit none

contains

  function read_chemistry( folder, mech_name ) result(ios)
    use Lib_ORION_Data
    use Lib_Tecplot
    use FLINT_Lib_Chemistry_data
    use FLINT_Lib_Thermodynamic, only: ns, FLINT_phase_prefix, species_names, Tmin, Tmax, cp_tab
    use FLINT_Load_ThermoTransport, only: grid_1K_zone
    use iso_fortran_env, only: error_unit
    implicit none
    character(len=*), intent(in), optional :: folder
    character(len=*), intent(out), optional :: mech_name
    integer :: idum, unitfile
    type(ORION_data)  :: orion
    integer :: i, j, k, ios, j0, j1, j2, j3, j4, j5
    integer :: Ti1, Ti2, dummy23, Tt1, Tt2, Tf, iz, Tt
    character(len=64)  :: chardum, kw
    character(len=256) :: line
    character(len=512) :: errmsg
    character(len=:), allocatable :: plog_file, plog_buf
    integer :: nord, isp, nr_file, np_file, nlen, got, ntok
    real(8) :: order, Trow, kcrow
    real(8), allocatable :: p_tmp(:), k_tmp(:)
    logical :: have_T_grid, bad_delim

    nrc_arrh = 0
    nrc_troe = 0
    nrc_lindemann = 0
    nrc_plog = 0
    nrc_sri = 0
    nrc_cheb = 0
    have_T_grid = .false.
    Ti1 = 1; Ti2 = 0

    !! Info
    if (present(folder)) then
      open(newunit=unitfile,file=trim(folder)//'/'//trim(FLINT_phase_prefix)//'chemistry-info.txt',form='formatted',status='old',action='read',iostat=ios)
    else
      open(newunit=unitfile,file='INPUT/'//trim(FLINT_phase_prefix)//'chemistry-info.txt',form='formatted',status='old',action='read',iostat=ios)
    endif
    if (ios/=0) then
      ios = 1
      return
    endif
    ! Read mechanism name: the whole first line, leading/trailing blanks removed.
    ! (A list-directed read cut the name at the first blank, comma or slash:
    ! 'Aramco 2.0' became 'Aramco').
    if (present(mech_name)) then
      read(unitfile,'(A)',iostat=ios) mech_name
      if (ios/=0) then; ios = 2; close(unitfile); return; endif
      do i = 1, len_trim(mech_name)
        if (mech_name(i:i) == achar(9) .or. mech_name(i:i) == achar(13)) mech_name(i:i) = ' '
      enddo
      mech_name = trim(adjustl(mech_name))
    else
      read(unitfile,*,iostat=ios)
      if (ios/=0) then; ios = 2; close(unitfile); return; endif
    endif
    read(unitfile,*,iostat=ios)
    read(unitfile,'(A)',iostat=ios) line
    if (ios/=0) then; ios = 2; close(unitfile); return; endif
    j = index(line, '=')
    if (j <= 0) then; ios = 2; close(unitfile); return; endif
    read(line(j+1:), *, iostat=ios) nrc
    if (ios/=0 .or. nrc < 0) then; ios = 2; close(unitfile); return; endif
    do j = 1, 4; read(unitfile,*,iostat=ios); enddo
    ! Read reaction type
    allocate(rxn_type(1:nrc))
    do j = 1, nrc
      read(unitfile,*,iostat=ios) idum, chardum
      if (ios/=0) then; ios = 2; close(unitfile); return; endif
      if (index(trim(chardum),'Troe')>0) then
        nrc_troe = nrc_troe + 1
        rxn_type(j) = 1
      elseif (index(trim(chardum),'Lindemann')>0) then
        nrc_lindemann = nrc_lindemann + 1
        rxn_type(j) = 2
      elseif (index(trim(chardum),'pressure-dependent-Arrhenius')>0) then
        nrc_plog = nrc_plog + 1
        rxn_type(j) = 3
      elseif (index(trim(chardum),'SRI')>0) then
        nrc_sri = nrc_sri + 1
        rxn_type(j) = 4
      elseif (index(trim(chardum),'pressure-dependent-Chebyshev')>0) then
        ! a plain 'Chebyshev' is of the Arrhenius type: a rate that does not depend on pressure, tabulated as kf(T), kb(T)
        nrc_cheb = nrc_cheb + 1
        rxn_type(j) = 5
      else
        nrc_arrh = nrc_arrh + 1
        rxn_type(j) = 0
      endif
    enddo
    ! Read info for general loop
    allocate(ni1_arrh_tab(1:ns+1,1:nrc_arrh))
    allocate(ni2_arrh_tab(1:ns+1,1:nrc_arrh))
    allocate(epsch_arrh_tab(1:ns+1,1:nrc_arrh))
    if (nrc_troe>0) then
      allocate(ni1_troe_tab(1:ns+1,1:nrc_troe))
      allocate(ni2_troe_tab(1:ns+1,1:nrc_troe))
      allocate(epsch_troe_tab(1:ns+1,1:nrc_troe))
    endif
    if (nrc_lindemann>0) then
      allocate(ni1_lind_tab(1:ns+1,1:nrc_lindemann))
      allocate(ni2_lind_tab(1:ns+1,1:nrc_lindemann))
      allocate(epsch_lind_tab(1:ns+1,1:nrc_lindemann))
    endif
    if (nrc_plog>0) then
      allocate(ni1_plog_tab(1:ns+1,1:nrc_plog))
      allocate(ni2_plog_tab(1:ns+1,1:nrc_plog))
      allocate(epsch_plog_tab(1:ns+1,1:nrc_plog))
    endif
    if (nrc_sri>0) then
      allocate(ni1_sri_tab(1:ns+1,1:nrc_sri))
      allocate(ni2_sri_tab(1:ns+1,1:nrc_sri))
      allocate(epsch_sri_tab(1:ns+1,1:nrc_sri))
    endif
    if (nrc_cheb>0) then
      allocate(ni1_cheb_tab(1:ns+1,1:nrc_cheb))
      allocate(ni2_cheb_tab(1:ns+1,1:nrc_cheb))
      allocate(epsch_cheb_tab(1:ns+1,1:nrc_cheb))
    endif
    ! Read reaction info
    read(unitfile,*,iostat=ios)
    read(unitfile,*,iostat=ios)
    j0 = 0; j1 = 0; j2 = 0; j3 = 0; j4 = 0; j5 = 0
    do j = 1, nrc
      if (rxn_type(j)==0) then
        j0 = j0+1
        do i = 1, ns+1
          read(unitfile,*,iostat=ios)idum,chardum,ni1_arrh_tab(i,j0),ni2_arrh_tab(i,j0),epsch_arrh_tab(i,j0)
        enddo
      elseif (rxn_type(j)==1) then
        j1 = j1+1
        do i = 1, ns+1
          read(unitfile,*,iostat=ios)idum,chardum,ni1_troe_tab(i,j1),ni2_troe_tab(i,j1),epsch_troe_tab(i,j1)
        enddo
      elseif (rxn_type(j)==2) then
        j2 = j2+1
        do i = 1, ns+1
          read(unitfile,*,iostat=ios)idum,chardum,ni1_lind_tab(i,j2),ni2_lind_tab(i,j2),epsch_lind_tab(i,j2)
        enddo
      elseif (rxn_type(j)==3) then
        j3 = j3+1
        do i = 1, ns+1
          read(unitfile,*,iostat=ios)idum,chardum,ni1_plog_tab(i,j3),ni2_plog_tab(i,j3),epsch_plog_tab(i,j3)
        enddo
      elseif (rxn_type(j)==4) then
        j4 = j4+1
        do i = 1, ns+1
          read(unitfile,*,iostat=ios)idum,chardum,ni1_sri_tab(i,j4),ni2_sri_tab(i,j4),epsch_sri_tab(i,j4)
        enddo
      elseif (rxn_type(j)==5) then
        j5 = j5+1
        do i = 1, ns+1
          read(unitfile,*,iostat=ios)idum,chardum,ni1_cheb_tab(i,j5),ni2_cheb_tab(i,j5),epsch_cheb_tab(i,j5)
        enddo
      endif
    enddo 
    ! Trailing block: explicit forward reaction orders; a table writer always ends the file with
    ! it (n = 0 when the mechanism has none).
    !   (blank lines)
    !   Reaction orders
    !   <n>
    !   <ir> <species name> <order>     n rows; ir = index in the 'Reaction type' list above
    ! Species not listed keep their stoichiometric reactant coefficient as order (real, as in
    ! Cantera's mass-action law).
    have_orders = .false.
    allocate(ord_arrh_tab(1:ns, 1:nrc_arrh))
    ord_arrh_tab = ni1_arrh_tab(1:ns, 1:nrc_arrh)
    if (nrc_plog > 0) then
      allocate(ord_plog_tab(1:ns, 1:nrc_plog))
      ord_plog_tab = ni1_plog_tab(1:ns, 1:nrc_plog)
    endif
    if (nrc_troe > 0)      ord_troe_tab = ni1_troe_tab(1:ns, 1:nrc_troe)
    if (nrc_lindemann > 0) ord_lind_tab = ni1_lind_tab(1:ns, 1:nrc_lindemann)
    if (nrc_sri > 0)       ord_sri_tab  = ni1_sri_tab(1:ns, 1:nrc_sri)
    if (nrc_cheb > 0)      ord_cheb_tab = ni1_cheb_tab(1:ns, 1:nrc_cheb)
    do
      read(unitfile,'(A)',iostat=ios) line
      if (ios /= 0) exit                                   ! end of file: no block
      if (len_trim(line) == 0) cycle
      if (trim(adjustl(line)) /= 'Reaction orders') exit  ! anything else: not a block
      read(unitfile,*,iostat=ios) nord
      if (ios/=0) then; ios = 2; close(unitfile); return; endif
      ! a negative count ran the row loop zero times and was taken as an empty, valid block
      if (nord < 0) then
        write(*,'(A,I0,A)') '[ERROR] FLINT read_chemistry: Reaction orders: row count ', nord, ' is negative'
        write(error_unit,'(A,I0,A)') '[ERROR] FLINT read_chemistry: Reaction orders: row count ', nord, ' is negative'
        ios = 2; close(unitfile); return
      endif
      do i = 1, nord
        read(unitfile,*,iostat=ios) idum, chardum, order
        if (ios/=0) then; ios = 2; close(unitfile); return; endif
        if (idum < 1 .or. idum > nrc) then
          write(*,'(A,I0,A)') '[ERROR] FLINT read_chemistry: Reaction orders: reaction ', idum, ' does not exist'
          write(error_unit,'(A,I0,A)') '[ERROR] FLINT read_chemistry: Reaction orders: reaction ', idum, ' does not exist'
          ios = 2; close(unitfile); return
        endif
        isp = 0
        do j = 1, ns
          if (trim(species_names(j)) == trim(chardum)) then; isp = j; exit; endif
        enddo
        if (isp == 0) then
          write(*,'(A)') '[ERROR] FLINT read_chemistry: Reaction orders: species '//trim(chardum)//' is not in phase.txt'
          write(error_unit,'(A)') '[ERROR] FLINT read_chemistry: Reaction orders: species '//trim(chardum)//' is not in phase.txt'
          ios = 2; close(unitfile); return
        endif
        k = count(rxn_type(1:idum) == rxn_type(idum))   ! index of the reaction in its class
        select case (rxn_type(idum))
        case (0); ord_arrh_tab(isp, k) = order
        case (1); ord_troe_tab(isp, k) = order
        case (2); ord_lind_tab(isp, k) = order
        case (3); ord_plog_tab(isp, k) = order
        case (4); ord_sri_tab(isp, k) = order
        case (5); ord_cheb_tab(isp, k) = order
        end select
      enddo
      have_orders = .true.
      exit
    enddo
    ios = 0
    close(unitfile)
    if (.not. have_orders .and. general_selected) call warn_no_orders_block()

    ! Build compressed-row sparse species lists for the general procedure
    if (nrc_arrh > 0) then
      call build_rxn_sparse(sp_arrh, ns, nrc_arrh, ni1_arrh_tab, ni2_arrh_tab, &
        ord_tab=ord_arrh_tab, epsch_tab=epsch_arrh_tab)
    else
      call free_rxn_sparse(sp_arrh)
    endif
    if (nrc_troe > 0) then
      call build_rxn_sparse(sp_troe, ns, nrc_troe, ni1_troe_tab, ni2_troe_tab, &
        ord_tab=ord_troe_tab, epsch_tab=epsch_troe_tab)
    else
      call free_rxn_sparse(sp_troe)
    endif
    if (nrc_lindemann > 0) then
      call build_rxn_sparse(sp_lind, ns, nrc_lindemann, ni1_lind_tab, ni2_lind_tab, &
        ord_tab=ord_lind_tab, epsch_tab=epsch_lind_tab)
    else
      call free_rxn_sparse(sp_lind)
    endif
    if (nrc_plog > 0) then
      call build_rxn_sparse(sp_plog, ns, nrc_plog, ni1_plog_tab, ni2_plog_tab, &
        ord_tab=ord_plog_tab, epsch_tab=epsch_plog_tab)
    else
      call free_rxn_sparse(sp_plog)
    endif
    if (nrc_sri > 0) then
      call build_rxn_sparse(sp_sri, ns, nrc_sri, ni1_sri_tab, ni2_sri_tab, &
        ord_tab=ord_sri_tab, epsch_tab=epsch_sri_tab)
    else
      call free_rxn_sparse(sp_sri)
    endif
    if (nrc_cheb > 0) then
      call build_rxn_sparse(sp_cheb, ns, nrc_cheb, ni1_cheb_tab, ni2_cheb_tab, &
        ord_tab=ord_cheb_tab, epsch_tab=epsch_cheb_tab)
    else
      call free_rxn_sparse(sp_cheb)
    endif

    !! Rate Arrhenius
    if (nrc_arrh > 0) then
      if (present(folder)) then
        ios = tec_read_structured_multiblock(orion=orion, filename=trim(folder)//'/'//trim(FLINT_phase_prefix)//'chemistry-Arrhenius.dat')
        if (ios/=0) ios = tec_read_structured_multiblock(orion=orion, filename=trim(folder)//'/'//trim(FLINT_phase_prefix)//'chemistry-Arrhenius.szplt')
      else
        ios = tec_read_structured_multiblock(orion=orion, filename=trim('INPUT/')//trim(FLINT_phase_prefix)//'chemistry-Arrhenius.dat')
        if (ios/=0) ios = tec_read_structured_multiblock(orion=orion, filename=trim('INPUT/')//trim(FLINT_phase_prefix)//'chemistry-Arrhenius.szplt')
      endif
      if (ios/=0) then
        ios = 3
        return
      endif
      ! A reaction type without tables of its own is counted as Arrhenius above:
      ! the file then has fewer zones than Arrhenius-type reactions and the copy below indexed past
      ! its last zone (segmentation fault in RELEASE, bounds error under -check all).
      if (size(orion%block) < nrc_arrh) then
        write(line,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Arrhenius.dat has ', size(orion%block), &
          ' zones for ', nrc_arrh, ' Arrhenius-type reactions (a reaction type without tables?)'
        write(*,'(A)') trim(line)
        write(error_unit,'(A)') trim(line)
        ios = 4
        return
      endif
      ! 1 K step in every zone: row T is the rate at T kelvin (all zones are copied on the grid of zone 1)
      iz = grid_1K_zone(orion, nrc_arrh, Ti1, Ti2)
      if (iz /= 0) then
        write(line,'(A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Arrhenius.dat zone ', iz, ' is not on the 1 K grid ', &
          Ti1, '..', Ti2, ' K (first row and row count of zone 1): row T must be the rate at T kelvin'
        write(*,'(A)') trim(line)
        write(error_unit,'(A)') trim(line)
        ios = 6
        return
      endif
      T_tab_min = Ti1; T_tab_max = Ti2   ! row T of every rate table = rate at T kelvin
      have_T_grid = .true.
      ! Table range contract: row T of a rate table is the rate at T kelvin (the
      ! tables are allocated on their own first and last row), and the source terms
      ! need a rate at every temperature of the thermo tables. A rate table that
      ! covers the thermo range is accepted, also when it extends beyond it (e.g.
      ! the 1..15000 K tables of a database folder with thermo tables regenerated
      ! on a narrower range: the rows are read at T kelvin and rhs_native/jac_native
      ! guard both ranges); a rate table that starts above or ends below the thermo
      ! tables is refused: the kinetics would read rows outside it.
      if (allocated(cp_tab)) then
        Tf = merge(1, Tmin, Tmin == 0)
        if (Ti1 > Tf .or. Ti2 < Tmax) then
          write(*,'(A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Arrhenius.dat covers ', Ti1, '..', Ti2, &
            ' K, the thermo tables ', Tf, '..', Tmax, ' K: the rate tables must cover the thermo temperature range'
          write(error_unit,'(A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Arrhenius.dat covers ', Ti1, '..', Ti2, &
            ' K, the thermo tables ', Tf, '..', Tmax, ' K: the rate tables must cover the thermo temperature range'
          ios = 6
          return
        endif
      endif
      allocate(kf_tab(Ti1:Ti2, 1:nrc_arrh))
      allocate(kb_tab(Ti1:Ti2, 1:nrc_arrh))
      dummy23 = lbound(orion%block(1)%vars, dim=3)
      do i = 1, nrc_arrh
        kf_tab(Ti1:Ti2,i) = orion%block(i)%vars(1,:,dummy23,dummy23)
        kb_tab(Ti1:Ti2,i) = orion%block(i)%vars(2,:,dummy23,dummy23)
      enddo
    endif

    !! Rate Troe
    if (nrc_troe/=0) then
      call load_falloff('Troe', nrc_troe, ios)
      if (ios /= 0) return
      allocate(Fcent_tab(Ti1:Ti2, 1:nrc_troe))
      allocate(k0_troe_tab, kinf_troe_tab, kc_troe_tab, mold=Fcent_tab)
      do i = 1, nrc_troe
        kinf_troe_tab(Ti1:Ti2,i) = orion%block(i)%vars(1,:,dummy23,dummy23)
        k0_troe_tab(Ti1:Ti2,i)   = orion%block(i)%vars(2,:,dummy23,dummy23)
        kc_troe_tab(Ti1:Ti2,i)   = orion%block(i)%vars(3,:,dummy23,dummy23)
        Fcent_tab(Ti1:Ti2,i) = orion%block(i)%vars(4,:,dummy23,dummy23)
      enddo
      ! Negative limiting rate coefficients and a non-finite F_cent are not admissible;
      ! F_cent <= 0 is (published parameter sets reach it at high T: see f_F). NaN/Inf on the bit
      ! pattern (nan_bits): Fcent /= Fcent is folded to .false. by -ffast-math (RELEASE flags)
      do i = 1, nrc_troe
        do j = Ti1, Ti2
          if (nan_bits(Fcent_tab(j,i)) .or. kinf_troe_tab(j,i) < 0d0 .or. k0_troe_tab(j,i) < 0d0) then
            write(*,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Troe.dat falloff-Troe reaction ', i, &
              ' at T = ', j, ' K: k_inf/k_0 < 0 or F_cent not finite: table not admissible'
            write(error_unit,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Troe.dat falloff-Troe reaction ', i, &
              ' at T = ', j, ' K: k_inf/k_0 < 0 or F_cent not finite: table not admissible'
            ios = 5
            return
          endif
        enddo
      enddo
    endif
  
    !! Rate Lindemann
    if (nrc_lindemann/=0) then
      call load_falloff('Lindemann', nrc_lindemann, ios)
      if (ios /= 0) return
      allocate(kinf_lind_tab(Ti1:Ti2, 1:nrc_lindemann))
      allocate(k0_lind_tab, kc_lind_tab, mold=kinf_lind_tab)
      do i = 1, nrc_lindemann
        kinf_lind_tab(Ti1:Ti2,i) = orion%block(i)%vars(1,:,dummy23,dummy23)
        k0_lind_tab(Ti1:Ti2,i)   = orion%block(i)%vars(2,:,dummy23,dummy23)
        kc_lind_tab(Ti1:Ti2,i)   = orion%block(i)%vars(3,:,dummy23,dummy23)
      enddo
      do i = 1, nrc_lindemann
        do j = Ti1, Ti2
          if (kinf_lind_tab(j,i) < 0d0 .or. k0_lind_tab(j,i) < 0d0) then
            write(*,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Lindemann.dat falloff-Lindemann reaction ', i, &
              ' at T = ', j, ' K: k_inf/k_0 < 0: table not admissible'
            write(error_unit,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Lindemann.dat falloff-Lindemann reaction ', i, &
              ' at T = ', j, ' K: k_inf/k_0 < 0: table not admissible'
            ios = 5
            return
          endif
        enddo
      enddo
    endif

    !! Rate SRI
    if (nrc_sri > 0) then
      call load_falloff('SRI', nrc_sri, ios)
      if (ios /= 0) return
      allocate(kinf_sri_tab(Ti1:Ti2, 1:nrc_sri))
      allocate(k0_sri_tab, kc_sri_tab, G_sri_tab, D_sri_tab, mold=kinf_sri_tab)
      do i = 1, nrc_sri
        kinf_sri_tab(Ti1:Ti2,i) = orion%block(i)%vars(1,:,dummy23,dummy23)
        k0_sri_tab(Ti1:Ti2,i)   = orion%block(i)%vars(2,:,dummy23,dummy23)
        kc_sri_tab(Ti1:Ti2,i)   = orion%block(i)%vars(3,:,dummy23,dummy23)
        G_sri_tab(Ti1:Ti2,i)    = orion%block(i)%vars(4,:,dummy23,dummy23)
        D_sri_tab(Ti1:Ti2,i)    = orion%block(i)%vars(5,:,dummy23,dummy23)
        do j = Ti1, Ti2
          if (kinf_sri_tab(j,i) < 0d0 .or. k0_sri_tab(j,i) < 0d0 .or. G_sri_tab(j,i) < 0d0 .or. &
              nan_bits(G_sri_tab(j,i)) .or. nan_bits(D_sri_tab(j,i))) then
            write(errmsg,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-SRI.dat falloff-SRI reaction ', i, &
              ' at T = ', j, ' K: k_inf, k_0 or G < 0, or G or D not finite: table not admissible'
            call say_err(trim(errmsg))
            ios = 5
            return
          endif
        enddo
      enddo
    endif

    !! Rate Chebyshev
    if (nrc_cheb > 0) then
      call load_chebyshev(ios)
      if (ios /= 0) return
    endif

    !! Rate PLOG (plain-text format 1, variable pressure grid per reaction)
    if (nrc_plog > 0) then
      if (allocated(orion%block)) deallocate(orion%block)
      if (present(folder)) then
        plog_file = trim(folder)//'/'//trim(FLINT_phase_prefix)//'chemistry-Plog.dat'
      else
        plog_file = 'INPUT/'//trim(FLINT_phase_prefix)//'chemistry-Plog.dat'
      endif
      open(newunit=unitfile, file=plog_file, form='formatted', status='old', action='read', iostat=ios)
      if (ios /= 0) then
        call say_err('[ERROR] FLINT read_chemistry: cannot open '//plog_file)
        ios = 3
        return
      endif
      call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, ios)
      if (ios /= 0 .or. trim(adjustl(plog_buf(1:nlen))) /= 'format 1') then
        call say_err('[ERROR] FLINT read_chemistry: chemistry-Plog.dat must start with "format 1"')
        close(unitfile); ios = 4; return
      endif
      call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, ios)
      if (ios /= 0) then
        call say_err('[ERROR] FLINT read_chemistry: chemistry-Plog.dat missing "reactions" header')
        close(unitfile); ios = 4; return
      endif
      read(plog_buf(1:nlen), *, iostat=ios) kw, nr_file
      if (ios /= 0 .or. trim(kw) /= 'reactions' .or. nr_file /= nrc_plog) then
        write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction count does not match ', &
          nrc_plog, ' PLOG reactions in chemistry-info.txt'
        call say_err(trim(errmsg))
        close(unitfile); ios = 4; return
      endif
      allocate(plog_rxn(1:nrc_plog))
      do i = 1, nrc_plog
        call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, ios)
        if (ios /= 0) then
          call say_err('[ERROR] FLINT read_chemistry: chemistry-Plog.dat ended before reading all PLOG reactions')
          close(unitfile); ios = 4; return
        endif
        read(plog_buf(1:nlen), *, iostat=ios) kw, idum
        if (ios /= 0 .or. trim(kw) /= 'reaction' .or. idum /= i) then
          write(errmsg,'(A,I0)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat expected "reaction ', i
          call say_err(trim(errmsg)//'"')
          close(unitfile); ios = 4; return
        endif
        call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, ios)
        if (ios /= 0) then; close(unitfile); ios = 4; return; endif
        read(plog_buf(1:nlen), *, iostat=ios) kw, np_file
        if (ios /= 0 .or. trim(kw) /= 'pressures' .or. np_file < 1) then
          write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
            ' has invalid "pressures" header (need np >= 1)'
          call say_err(trim(errmsg))
          close(unitfile); ios = 4; return
        endif
        allocate(p_tmp(1:np_file), k_tmp(1:np_file))
        got = 0
        do while (got < np_file)
          call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, ios)
          if (ios /= 0) then
            write(errmsg,'(A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' pressure list ended after ', got, ' of ', np_file, ' values'
            call say_err(trim(errmsg))
            close(unitfile); ios = 4; return
          endif
          if (ntok > np_file - got .or. bad_delim) then
            write(errmsg,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' malformed pressure list (expected ', np_file, ' whitespace-separated values)'
            call say_err(trim(errmsg))
            close(unitfile); ios = 4; return
          endif
          read(plog_buf(1:nlen), *, iostat=ios) p_tmp(got+1:got+ntok)
          if (ios /= 0) then
            write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' malformed pressure list'
            call say_err(trim(errmsg))
            close(unitfile); ios = 4; return
          endif
          got = got + ntok
        enddo
        do k = 1, np_file
          if (nan_bits(p_tmp(k)) .or. p_tmp(k) <= 0d0) then
            write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' pressure must be finite and positive'
            call say_err(trim(errmsg))
            close(unitfile); ios = 5; return
          endif
          if (k >= 2) then
            if (p_tmp(k) <= p_tmp(k-1)) then
              write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
                ' pressures must be strictly ascending'
              call say_err(trim(errmsg))
              close(unitfile); ios = 5; return
            endif
          endif
        enddo
        call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, ios)
        if (ios /= 0) then; close(unitfile); ios = 4; return; endif
        read(plog_buf(1:nlen), *, iostat=ios) kw, Tt1, Tt2
        if (ios /= 0 .or. trim(kw) /= 'temperatures') then
          write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, ' invalid "temperatures" header'
          call say_err(trim(errmsg))
          close(unitfile); ios = 4; return
        endif
        if (Tt2 < Tt1) then
          write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, ' has T2 < T1'
          call say_err(trim(errmsg))
          close(unitfile); ios = 6; return
        endif
        if (.not. have_T_grid) then
          Ti1 = Tt1; Ti2 = Tt2; T_tab_min = Ti1; T_tab_max = Ti2; have_T_grid = .true.
          if (allocated(cp_tab)) then
            Tf = merge(1, Tmin, Tmin == 0)
            if (Ti1 > Tf .or. Ti2 < Tmax) then
              write(errmsg,'(A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat covers ', Ti1, '..', Ti2, &
                ' K, the thermo tables ', Tf, '..', Tmax, ' K: the rate tables must cover the thermo temperature range'
              call say_err(trim(errmsg))
              close(unitfile); ios = 6; return
            endif
          endif
        elseif (Tt1 /= Ti1 .or. Tt2 /= Ti2) then
          write(errmsg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
            ' covers ', Tt1, '..', Tt2, ' K, expected ', Ti1, '..', Ti2, ' K: every rate table must share one temperature grid'
          call say_err(trim(errmsg))
          close(unitfile); ios = 6; return
        endif
        if (.not. allocated(kc_plog_tab)) allocate(kc_plog_tab(Ti1:Ti2, 1:nrc_plog))
        plog_rxn(i)%np = np_file
        allocate(plog_rxn(i)%lnp(1:np_file))
        allocate(plog_rxn(i)%inv_dlnp(1:max(np_file - 1, 1)))
        allocate(plog_rxn(i)%lnk(Ti1:Ti2, 1:np_file))
        plog_rxn(i)%inv_dlnp = 0d0
        do k = 1, np_file
          plog_rxn(i)%lnp(k) = log(p_tmp(k))
        enddo
        do k = 1, np_file - 1
          plog_rxn(i)%inv_dlnp(k) = 1d0 / (plog_rxn(i)%lnp(k+1) - plog_rxn(i)%lnp(k))
        enddo
        call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, ios)
        if (ios /= 0 .or. trim(adjustl(plog_buf(1:nlen))) /= 'data') then
          write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, ' missing "data" keyword'
          call say_err(trim(errmsg))
          close(unitfile); ios = 4; return
        endif
        do Tt = Ti1, Ti2
          call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, ios)
          if (ios /= 0) then
            write(errmsg,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' missing data row at T = ', Tt, ' K'
            call say_err(trim(errmsg))
            close(unitfile); ios = 4; return
          endif
          if (ntok /= np_file + 2 .or. bad_delim) then
            write(errmsg,'(A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' data row at T = ', Tt, ' K has ', ntok, ' values, expected ', np_file + 2, ' (T, k_c, k_1..k_np)'
            call say_err(trim(errmsg))
            close(unitfile); ios = 4; return
          endif
          read(plog_buf(1:nlen), *, iostat=ios) Trow, kcrow, k_tmp(1:np_file)
          if (ios /= 0) then
            write(errmsg,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' malformed data row at T = ', Tt, ' K'
            call say_err(trim(errmsg))
            close(unitfile); ios = 4; return
          endif
          if (nan_bits(Trow)) then
            write(errmsg,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' non-finite temperature at row ', Tt, ' K'
            call say_err(trim(errmsg))
            close(unitfile); ios = 6; return
          endif
          if (abs(Trow - dble(Tt)) > 1d-8) then
            write(errmsg,'(A,I0,A,G0,A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' row has T = ', Trow, ' K, expected ', Tt, ' K (1 K grid ', Ti1, '..', Ti2, ' K)'
            call say_err(trim(errmsg))
            close(unitfile); ios = 6; return
          endif
          if (nan_bits(kcrow)) then
            write(errmsg,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
              ' at T = ', Tt, ' K: k_c not finite: table not admissible'
            call say_err(trim(errmsg))
            close(unitfile); ios = 5; return
          endif
          kc_plog_tab(Tt, i) = kcrow
          do k = 1, np_file
            if (nan_bits(k_tmp(k)) .or. k_tmp(k) < 0d0) then
              write(errmsg,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, &
                ' at T = ', Tt, ' K: k_f < 0 or not finite: table not admissible'
              call say_err(trim(errmsg))
              close(unitfile); ios = 5; return
            endif
            ! Cantera 3.x underflow floor inside log(k): 1e-300
            plog_rxn(i)%lnk(Tt, k) = log(max(k_tmp(k), 1d-300))
          enddo
        enddo
        call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, ios)
        if (ios /= 0 .or. trim(adjustl(plog_buf(1:nlen))) /= 'end reaction') then
          write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Plog.dat reaction ', i, ' missing "end reaction"'
          call say_err(trim(errmsg))
          close(unitfile); ios = 4; return
        endif
        deallocate(p_tmp, k_tmp)
      enddo
      close(unitfile)
    endif

  contains

    !> Read chemistry-<form>.dat (or .szplt), the falloff tables with one zone per reaction, into orion and
    !> check its zones and its temperature grid Ti1..Ti2, which it sets when it is the first rate table
    subroutine load_falloff(form, nr, stat)
      character(len=*), intent(in) :: form
      integer, intent(in)  :: nr
      integer, intent(out) :: stat
      character(len=:), allocatable :: stem, file
      if (allocated(orion%block)) deallocate(orion%block)
      file = 'chemistry-'//form//'.dat'
      stem = 'INPUT/'
      if (present(folder)) stem = trim(folder)//'/'
      stem = stem//trim(FLINT_phase_prefix)//'chemistry-'//form
      stat = tec_read_structured_multiblock(orion=orion, filename=stem//'.dat')
      if (stat /= 0) stat = tec_read_structured_multiblock(orion=orion, filename=stem//'.szplt')
      if (stat /= 0) then
        stat = 3
        return
      endif
      if (size(orion%block) < nr) then
        write(errmsg,'(A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: '//file//' has ', size(orion%block), &
          ' zones for ', nr, ' falloff-'//form//' reactions'
        call say_err(trim(errmsg))
        stat = 4
        return
      endif
      iz = grid_1K_zone(orion, nr, Tt1, Tt2)
      if (iz /= 0) then
        write(errmsg,'(A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: '//file//' zone ', iz, ' is not on the 1 K grid ', &
          Tt1, '..', Tt2, ' K (first row and row count of zone 1): row T must be the rate at T kelvin'
        call say_err(trim(errmsg))
        stat = 6
        return
      endif
      call check_grid(file, stat)
      dummy23 = lbound(orion%block(1)%vars, dim=3)
    end subroutine load_falloff

    !> Table range contract: every rate table has one temperature grid Ti1..Ti2, which covers the thermo
    !> tables; Tt1..Tt2 is the grid of `file` (the first rate table read sets Ti1, Ti2)
    subroutine check_grid(file, stat)
      character(len=*), intent(in) :: file
      integer, intent(out) :: stat
      stat = 0
      if (.not. have_T_grid) then
        Ti1 = Tt1; Ti2 = Tt2; T_tab_min = Ti1; T_tab_max = Ti2; have_T_grid = .true.
        if (allocated(cp_tab)) then
          Tf = merge(1, Tmin, Tmin == 0)
          if (Ti1 > Tf .or. Ti2 < Tmax) then
            write(errmsg,'(A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: '//file//' covers ', Ti1, '..', Ti2, &
              ' K, the thermo tables ', Tf, '..', Tmax, ' K: the rate tables must cover the thermo temperature range'
            call say_err(trim(errmsg))
            stat = 6
          endif
        endif
      elseif (Tt1 /= Ti1 .or. Tt2 /= Ti2) then
        write(errmsg,'(A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] FLINT read_chemistry: '//file//' covers ', Tt1, '..', Tt2, &
          ' K, the other rate tables ', Ti1, '..', Ti2, ' K: every rate table must share one temperature grid'
        call say_err(trim(errmsg))
        stat = 6
      endif
    end subroutine check_grid

    !> Read chemistry-Chebyshev.dat (plain-text format 1, docs/user/input/native.md) into cheb_rxn, kc_cheb_tab
    subroutine load_chebyshev(stat)
      integer, intent(out) :: stat
      character(len=*), parameter :: file = 'chemistry-Chebyshev.dat'
      character(len=:), allocatable :: path
      real(8), allocatable :: row(:)
      real(8) :: p1, p2
      integer :: ir, np, T

      path = 'INPUT/'
      if (present(folder)) path = trim(folder)//'/'
      path = path//trim(FLINT_phase_prefix)//file
      open(newunit=unitfile, file=path, form='formatted', status='old', action='read', iostat=stat)
      if (stat /= 0) then
        call say_err('[ERROR] FLINT read_chemistry: cannot open '//path)
        stat = 3
        return
      endif
      call cheb_line(0, 'format 1', 2, stat); if (stat /= 0) return
      write(chardum,'(A,I0)') 'reactions ', nrc_cheb
      call cheb_line(0, trim(chardum), 2, stat); if (stat /= 0) return
      allocate(cheb_rxn(1:nrc_cheb))
      do ir = 1, nrc_cheb
        write(chardum,'(A,I0)') 'reaction ', ir
        call cheb_line(ir, trim(chardum), 2, stat); if (stat /= 0) return
        call cheb_line(ir, 'pressures', 4, stat); if (stat /= 0) return
        read(plog_buf(1:nlen), *, iostat=stat) kw, p1, p2, np
        if (stat /= 0) then; call cheb_refuse(ir, 'malformed "pressures" header', 4, stat); return; endif
        if (nan_bits(p1) .or. nan_bits(p2) .or. p1 <= 0d0 .or. p2 <= p1 .or. np < 1) then
          call cheb_refuse(ir, '"pressures <p_min> <p_max> <np>" needs 0 < p_min < p_max and np >= 1', 5, stat); return
        endif
        call cheb_line(ir, 'temperatures', 3, stat); if (stat /= 0) return
        read(plog_buf(1:nlen), *, iostat=stat) kw, Tt1, Tt2
        if (stat /= 0) then; call cheb_refuse(ir, 'malformed "temperatures" header', 4, stat); return; endif
        if (Tt2 < Tt1) then; call cheb_refuse(ir, 'has T2 < T1', 6, stat); return; endif
        call check_grid(file, stat)
        if (stat /= 0) then; close(unitfile); return; endif
        if (.not. allocated(kc_cheb_tab)) allocate(kc_cheb_tab(Ti1:Ti2, 1:nrc_cheb))
        cheb_rxn(ir)%np = np
        cheb_rxn(ir)%lnp_min = log(p1)
        cheb_rxn(ir)%lnp_max = log(p2)
        allocate(cheb_rxn(ir)%c(1:np, Ti1:Ti2))
        call cheb_line(ir, 'data', 1, stat); if (stat /= 0) return
        if (allocated(row)) deallocate(row)
        allocate(row(np + 2))
        do T = Ti1, Ti2
          call cheb_line(ir, '', np + 2, stat); if (stat /= 0) return
          read(plog_buf(1:nlen), *, iostat=stat) row
          if (stat /= 0) then; call cheb_refuse(ir, 'malformed data row', 4, stat); return; endif
          if (any(nan_bits(row))) then; call cheb_refuse(ir, 'has a value that is not finite', 5, stat); return; endif
          if (abs(row(1) - dble(T)) > 1d-8) then
            call cheb_refuse(ir, 'has a data row out of its 1 K grid', 6, stat); return
          endif
          kc_cheb_tab(T, ir) = row(2)
          cheb_rxn(ir)%c(:, T) = row(3:) * log(10d0)   ! the file has log10(k), as the mechanism files
        enddo
        call cheb_line(ir, 'end reaction', 2, stat); if (stat /= 0) return
      enddo
      close(unitfile)
    end subroutine load_chebyshev

    !> Next line of chemistry-Chebyshev.dat into plog_buf(1:nlen): it must have n values and begin with key
    subroutine cheb_line(ir, key, n, stat)
      integer, intent(in) :: ir, n
      character(len=*), intent(in) :: key
      integer, intent(out) :: stat
      call next_plog_line(unitfile, plog_buf, nlen, ntok, bad_delim, stat)
      if (stat /= 0) then
        call cheb_refuse(ir, 'the file ends too early', 4, stat)
      else if (ntok /= n .or. bad_delim .or. index(adjustl(plog_buf(1:nlen))//' ', trim(key)//' ') /= 1 .and. key /= '') then
        write(chardum,'(A,I0,A)') 'expected ', n, ' values'
        if (key /= '') chardum = trim(chardum)//' in a line "'//key//'"'
        call cheb_refuse(ir, trim(chardum)//', found: '//plog_buf(1:min(nlen, 60)), 4, stat)
      endif
    end subroutine cheb_line

    subroutine cheb_refuse(ir, why, code, stat)
      integer, intent(in) :: ir, code
      character(len=*), intent(in) :: why
      integer, intent(out) :: stat
      write(errmsg,'(A,I0,A)') '[ERROR] FLINT read_chemistry: chemistry-Chebyshev.dat reaction ', ir, ': '//why
      call say_err(trim(errmsg))
      close(unitfile)
      stat = code
    end subroutine cheb_refuse

    subroutine say_err(msg)
      character(len=*), intent(in) :: msg
      write(*,'(A)') msg
      write(error_unit,'(A)') msg
    end subroutine say_err

    subroutine next_plog_line(u, buf, nlen, ntok, bad_delim, stat)
      integer, intent(in) :: u
      character(len=:), allocatable, intent(inout) :: buf
      integer, intent(out) :: nlen, ntok, stat
      logical, intent(out) :: bad_delim
      character(len=:), allocatable :: tmp
      character(len=1) :: ch
      integer :: n, m, cap, last_nonblank
      logical :: in_tok
      if (.not. allocated(buf)) allocate(character(len=512) :: buf)
      do
        nlen = 0
        do
          n = 0
          read(u, '(A)', advance='no', size=n, iostat=stat) buf(nlen+1:)
          nlen = nlen + n
          if (is_iostat_eor(stat)) then
            stat = 0
            exit
          elseif (is_iostat_end(stat)) then
            if (nlen > 0) stat = 0
            exit
          elseif (stat /= 0) then
            ntok = 0; bad_delim = .false.
            return
          else
            cap = len(buf)
            allocate(character(len=2*cap) :: tmp)
            tmp(1:nlen) = buf(1:nlen)
            call move_alloc(tmp, buf)
          endif
        enddo
        if (stat /= 0) then
          ntok = 0; bad_delim = .false.
          return
        endif
        ntok = 0
        in_tok = .false.
        bad_delim = .false.
        last_nonblank = 0
        do m = 1, nlen
          ch = buf(m:m)
          if (ch == '#') then
            exit
          elseif (ch == ' ' .or. ch == achar(9) .or. ch == achar(13)) then
            if (ch /= ' ') buf(m:m) = ' '
            in_tok = .false.
          else
            if (ch == ',' .or. ch == '/' .or. ch == '*') bad_delim = .true.
            if (.not. in_tok) then
              ntok = ntok + 1
              in_tok = .true.
            endif
            last_nonblank = m
          endif
        enddo
        nlen = last_nonblank
        if (nlen > 0) return
      enddo
    end subroutine next_plog_line

  end function read_chemistry


end module FLINT_Load_Chemistry