! test-smooth: the interpolation of the rate tables with smooth_rate_tables = .true.
!  1. off by default; the values with it off are the linear ones, bit by bit;
!  2. on every interval of the tables of Pelucchi (Arrhenius, Troe, Lindemann; from 1 K): the value of the table at
!     the rows, always between the two rows (no negative rate), and the same slope on the two sides of a row. Some
!     reverse rates of the tables are not a number in their first rows (1 and 2 K): the intervals next to them are left out;
!  3. the derivative of f_kf_deriv and f_kb_deriv against differences of fourth order (exact for a cubic), and their value against f_kf and f_kb;
!  4. a table that is a straight line is interpolated exactly, also in the first and in the last interval.
! The derivatives of the pressure-dependent rates are in test-yaml2flint, the reactor in test-batchF check --smooth.
program test
  use FLINT_Load_ThermoTransport
  use FLINT_Load_Chemistry
  use FLINT_Lib_Chemistry_data
  implicit none
  character(64) :: mech_name
  integer :: err, nfail, i, ir, k, Tint(2)
  real(8) :: v, dv, t, eps, worst_v, worst_d, line
  integer :: nlinear
  integer(8) :: nout, njump, nrow

  nfail = 0
  call verdict('smooth_rate_tables is off by default', .not. smooth_rate_tables)
  err = read_idealgas_thermo('../../database/Pelucchi/')
  call verdict('read_idealgas_thermo', err == 0 .or. err == 5)
  err = read_chemistry(folder='../../database/Pelucchi/', mech_name=mech_name)
  call verdict('read_chemistry', err == 0)
  if (nfail > 0) stop 1

  nlinear = 0
  do ir = 1, nrc_arrh
    do i = T_tab_min, T_tab_max-1, 7
      Tint = [i, i+1]
      if (f_kf(ir,Tint,0.37d0) /= kf_tab(i,ir)+(kf_tab(i+1,ir)-kf_tab(i,ir))*0.37d0) nlinear = nlinear + 1
    enddo
  enddo
  call verdict('off: the linear interpolation, bit by bit', nlinear == 0)

  smooth_rate_tables = .true.
  nout = 0; njump = 0; nrow = 0
  call scan(kf_tab); call scan(kb_tab)
  call scan(kinf_troe_tab); call scan(k0_troe_tab); call scan(kc_troe_tab); call scan(Fcent_tab)
  call scan(kinf_lind_tab); call scan(k0_lind_tab); call scan(kc_lind_tab)
  call verdict('on: the value of the table at every row', nrow == 0)
  call verdict('on: every value is between its two rows', nout == 0)
  call verdict('on: the slope is continuous at every row', njump == 0)

  worst_v = 0d0; worst_d = 0d0
  do ir = 1, nrc_arrh
    do i = 300, 3000, 100
      Tint = [i, i+1]
      do k = 1, 3
        t = 0.25d0*k; eps = 1d-1
        call f_kf_deriv(ir,Tint,t,v,dv)
        call compare(v, dv, f_kf(ir,Tint,t), &
          (8d0*(f_kf(ir,Tint,t+eps)-f_kf(ir,Tint,t-eps))-(f_kf(ir,Tint,t+2*eps)-f_kf(ir,Tint,t-2*eps)))/(12d0*eps))
        call f_kb_deriv(ir,Tint,t,v,dv)
        call compare(v, dv, f_kb(ir,Tint,t), &
          (8d0*(f_kb(ir,Tint,t+eps)-f_kb(ir,Tint,t-eps))-(f_kb(ir,Tint,t+2*eps)-f_kb(ir,Tint,t-2*eps)))/(12d0*eps))
      enddo
    enddo
  enddo
  write(*,'(A,2ES10.2)') ' f_kf_deriv, f_kb_deriv: largest difference of the value, of the derivative = ', worst_v, worst_d
  call verdict('on: the value of f_kf_deriv, f_kb_deriv is the one of f_kf, f_kb', worst_v <= 1d-14)
  call verdict('on: the derivative is the one of the value', worst_d <= 1d-11)

  do i = T_tab_min, T_tab_max
    kf_tab(i,1) = 2d0 + 3d0*i
  enddo
  worst_v = 0d0
  do i = T_tab_min, T_tab_max-1
    line = 2d0 + 3d0*(i + 0.3d0)
    worst_v = max(worst_v, abs(f_kf(1,[i,i+1],0.3d0)/line - 1d0))
  enddo
  call verdict('on: a straight line is exact, ends of the table included', worst_v <= 1d-14)

  if (nfail > 0) then
    write(*,'(A,I0,A)') ' Verdict -> fail (', nfail, ' checks)'
    stop 1
  endif
  write(*,'(A)') ' Verdict -> pass'

contains

  !> Every interval of every column of a table
  subroutine scan(tab)
    real(8), allocatable, intent(in) :: tab(:,:)
    real(8) :: a, b, v, dv, slope, round
    integer :: i, ir, k, last
    if (.not. allocated(tab)) return
    do ir = 1, size(tab,2)
      slope = 0d0
      last = T_tab_min - 1      ! the interval of slope
      do i = T_tab_min, T_tab_max-1
        if (any(nan_bits(tab(max(i-1,T_tab_min):min(i+2,T_tab_max),ir)))) cycle
        a = tab(i,ir); b = tab(i+1,ir)
        round = 1d-14*max(abs(a), abs(b))
        do k = 0, 10
          call interp_deriv(tab(:,ir), i, 0.1d0*k, v, dv)
          if (.not. (v >= min(a,b)-round .and. v <= max(a,b)+round)) nout = nout + 1
          if (k == 0  .and. .not. abs(v-a) <= round) nrow = nrow + 1
          if (k == 10 .and. .not. abs(v-b) <= round) nrow = nrow + 1
          if (k == 0 .and. i > T_tab_min .and. last == i-1 .and. .not. abs(dv-slope) <= 1d-12*(abs(a)+abs(b)+abs(tab(i-1,ir)))) &
            njump = njump + 1
          if (k == 10) slope = dv
        enddo
        last = i
      enddo
    enddo
  end subroutine scan

  subroutine compare(v, dv, v_ref, dv_ref)
    real(8), intent(in) :: v, dv, v_ref, dv_ref
    if (v_ref <= 0d0) return
    worst_v = max(worst_v, abs(v/v_ref - 1d0))
    worst_d = max(worst_d, abs(dv - dv_ref)/v_ref)
  end subroutine compare

  subroutine verdict(what, good)
    character(*), intent(in) :: what
    logical, intent(in) :: good
    if (.not. good) nfail = nfail + 1
    write(*,'(A)') merge(' [ok]   ', ' [FAIL] ', good)//what
  end subroutine verdict

end program test
