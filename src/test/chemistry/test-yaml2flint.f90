! test-yaml2flint: the rate laws that utils/yaml2flint.py converts and the fixture of test-ytf does not have (SRI, Tsang,
! Chebyshev, specific colliders on PLOG and Chebyshev, orders on falloff reactions, Blowers-Masel), on the fixture
! test/chemistry/yaml2flint/rates-mix made by make_yaml2flint.py (input files and routine by yaml2flint.py):
!  1. the generated routine and the general procedure against Cantera, species by species;
!  2. the generated Jacobian against central differences of the routine, inside and outside the pressure ranges,
!     with the linear interpolation of the tables and with smooth_rate_tables;
!  3. vacuum: finite; pressure below the range of a Chebyshev fit: its rate is the one at the bound;
!  4. malformed chemistry-Chebyshev.dat: refused with the documented ios.
program test
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  use FLINT_Load_Chemistry
  use FLINT_Lib_Chemistry_data
  use FLINT_Lib_Chemistry_falloff
  use FLINT_Lib_Chemistry_wdot
  use ytf_rates_mix_mod, only: ytf_rates_mix, ytf_rates_mix_jac
  implicit none
  character(len=*), parameter :: dir = 'yaml2flint/rates-mix'
  character(64) :: mech_name
  integer :: u, err, n, k, j, nfail
  real(8) :: T, p, scale, d, ey, eg, ej, es, k1(2), k2(2)
  real(8), allocatable :: roi(:), r(:), w(:), gross(:), wy(:), wg(:), wp(:), wm(:), dwdr(:,:), dwdT(:)

  nfail = 0
  err = read_idealgas_thermo(dir//'/')
  call verdict('read_idealgas_thermo', err == 0)
  err = read_chemistry(folder=dir, mech_name=mech_name)
  call verdict('read_chemistry', err == 0)
  if (nfail > 0) stop 1
  call verdict('reactions per class (Arrhenius, Troe, Lindemann, PLOG, SRI, Chebyshev) = 4 2 1 2 4 2', &
    all([nrc_arrh, nrc_troe, nrc_lindemann, nrc_plog, nrc_sri, nrc_cheb] == [4, 2, 1, 2, 4, 2]))
  allocate(roi(ns), r(ns), w(ns), gross(ns), wy(ns), wg(ns), wp(ns), wm(ns), dwdr(ns,ns), dwdT(ns))

  ey = 0d0; eg = 0d0; ej = 0d0; es = 0d0
  open(newunit=u, file=dir//'/reference.txt', status='old', action='read')
  read(u,*); read(u,*) n
  do k = 1, n
    read(u,*) T, p; read(u,*) roi; read(u,*) w; read(u,*) gross
    call ytf_rates_mix(roi, T, wy)
    call general(roi, T, wg)
    ey = max(ey, rel(wy, w, gross))
    eg = max(eg, rel(wg, w, gross))
    ! the state of the reference, then the same mixture at 1/100 of the density: below the range of two fits
    do j = 1, 2
      if (j == 2) roi = roi * 1d-2
      ej = max(ej, jacobian_error(T + 0.37d0))
      smooth_rate_tables = .true.
      es = max(es, jacobian_error(T + 0.37d0))
      smooth_rate_tables = .false.
    enddo
  enddo
  write(*,'(A,4ES10.2)') ' max error: routine, general (vs Cantera), Jacobian, with smooth_rate_tables (vs differences) = ', &
    ey, eg, ej, es
  call verdict('the routine is Cantera (1e-12)', ey <= 1d-12)
  call verdict('the general procedure is Cantera (1e-12)', eg <= 1d-12)
  call verdict('the Jacobian is the derivative of the routine (1e-7)', ej <= 1d-7)
  call verdict('the same with smooth_rate_tables (1e-7)', es <= 1d-7)
  close(u)

  roi = 0d0
  call ytf_rates_mix(roi, 1150.5d0, wy); call general(roi, 1150.5d0, wg); call ytf_rates_mix_jac(roi, 1150.5d0, dwdr, dwdT)
  call verdict('vacuum: zero source, finite Jacobian', all(abs(wy) <= 0d0) .and. all(abs(wg) <= 0d0) .and. &
    all(ieee_is_finite(dwdr)) .and. all(ieee_is_finite(dwdT)))
  k1 = f_k_chebyshev(1, [1150, 1151], 0.5d0, -huge(1d0)); k2 = f_k_chebyshev(1, [1150, 1151], 0.5d0, log(1d3))
  call verdict('Chebyshev: the pressure is held at the lower bound of the fit', k1(1) > 0d0 .and. all(abs(k1/k2 - 1d0) <= 1d-12))

  call refused("sed 's/^reactions 2/reactions 3/'", 4, 'wrong number of reactions')
  call refused("sed 's/^1150.0 .*/1150.0 1.0 2.0/'", 4, 'short data row')
  call refused("sed 's/^1150.0 [^ ]*/1150.0 NaN/'", 5, 'value that is not finite')
  call refused("sed 's/^pressures [^ ]*/pressures -1.0/'", 5, 'negative pressure')
  call refused("sed 's/^1150.0 /1150.5 /'", 6, 'row out of the 1 K grid')
  call refused("sed '$d'", 4, 'file cut before its end')

  if (nfail > 0) then
    write(*,'(A,I0,A)') ' Verdict -> fail (', nfail, ' checks)'
    stop 1
  endif
  write(*,'(A)') ' Verdict -> pass'

contains

  !> largest error of a species over its own gross rate (floored, for a species that hardly reacts)
  real(8) function rel(a, b, g)
    real(8), intent(in) :: a(:), b(:), g(:)
    rel = maxval(abs(a - b) / max(g, 1d-10 * maxval(g)))
    if (.not. all(ieee_is_finite(a))) rel = huge(1d0)
  end function rel

  !> dwdr (per species, by its density) and dwdT (fourth order) against central differences, at the densities roi
  real(8) function jacobian_error(T) result(e)
    real(8), intent(in) :: T
    real(8) :: dw(ns)
    integer :: is
    call ytf_rates_mix_jac(roi, T, dwdr, dwdT)
    call ytf_rates_mix(roi, T, wy)
    scale = maxval(abs(wy)); e = 0d0
    do is = 1, ns
      d = 1d-5 * roi(is)
      r = roi; r(is) = roi(is) + d; call ytf_rates_mix(r, T, wp)
      r = roi; r(is) = roi(is) - d; call ytf_rates_mix(r, T, wm)
      e = max(e, maxval(abs((wp - wm) / (2d0*d) - dwdr(:,is))) * roi(is) / scale)
    enddo
    call ytf_rates_mix(roi, T + 1d-2, wp); call ytf_rates_mix(roi, T - 1d-2, wm)
    dw = 8d0*(wp - wm)
    call ytf_rates_mix(roi, T + 2d-2, wp); call ytf_rates_mix(roi, T - 2d-2, wm)
    dw = (dw - (wp - wm)) / 12d-2
    e = max(e, maxval(abs(dw - dwdT)) * T / scale * 1d-2)
  end function jacobian_error

  !> read_chemistry on a copy of the fixture whose chemistry-Chebyshev.dat went through filter: must return ios
  subroutine refused(filter, ios, what)
    character(*), intent(in) :: filter, what
    integer, intent(in) :: ios
    call free_chemistry_data()
    call execute_command_line('rm -rf yaml2flint/tmp && mkdir -p yaml2flint/tmp && cp '//dir//'/chemistry-* yaml2flint/tmp/ && '// &
      filter//' '//dir//'/chemistry-Chebyshev.dat > yaml2flint/tmp/chemistry-Chebyshev.dat', exitstat=err)
    if (err /= 0) then; call verdict('copy of the fixture', .false.); return; endif
    err = read_chemistry(folder='yaml2flint/tmp')
    call verdict('chemistry-Chebyshev.dat, '//what//': refused', err == ios)
    call execute_command_line('rm -rf yaml2flint/tmp')
  end subroutine refused

  subroutine verdict(what, good)
    character(*), intent(in) :: what
    logical, intent(in) :: good
    if (.not. good) nfail = nfail + 1
    write(*,'(A)') merge(' [ok]   ', ' [FAIL] ', good)//what
  end subroutine verdict

end program test
