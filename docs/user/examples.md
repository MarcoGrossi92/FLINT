# Examples

Here are three complete programs. To build one, follow the [Quick start](../getting-started/quick-start.md) and use it in
place of `main.f90`. The first two use the Westbrook-Dryer mechanism, which the Quick start copies to `INPUT/`; the third
uses ZK.

## A reactor

Methane and oxygen start at 1000 K and 1 bar in a closed, adiabatic volume. The program follows them for 8 ms and prints
the temperature every millisecond.

```fortran
program reactor
  use FLINT_Load_ThermoTransport, only: read_idealgas_thermo
  use FLINT_Load_Chemistry,       only: read_chemistry
  use FLINT_Lib_Thermodynamic,    only: ns, species_names, Ri_tab
  use FLINT_Lib_Chemistry_wdot,   only: Assign_Mechanism
  use FLINT_Lib_Chemistry_rhs,    only: rhs_native, jac_native, set_analytical_jacobian, IJAC_chem
  use oslo,                       only: setup_odesolver, run_odesolver
  implicit none
  character(len=64)    :: mech_name
  real(8), allocatable :: Y(:), Z(:), rtol(:), atol(:)
  real(8), parameter   :: p = 1d5, T = 1000d0, dt = 1d-3
  real(8)              :: t0, t1
  integer              :: i, err

  if (read_idealgas_thermo('INPUT') /= 0) error stop 'cannot load the thermodynamic data'
  if (read_chemistry('INPUT', mech_name) /= 0) error stop 'cannot load the chemistry'
  call Assign_Mechanism(mech_name)
  call set_analytical_jacobian(.true.)        ! use the analytical Jacobian, if there is one

  ! Mass fractions: 20% methane, 80% oxygen
  allocate(Y(ns), Z(ns+1), rtol(ns+1), atol(ns+1))
  Y = 0d0
  Y(findloc(species_names, 'CH4', dim=1)) = 0.2d0
  Y(findloc(species_names, 'O2',  dim=1)) = 0.8d0

  ! The unknowns: the partial densities, then the temperature
  Z(1:ns) = p/(sum(Y*Ri_tab)*T)*Y
  Z(ns+1) = T

  rtol = 1d-7
  atol = 1d-12
  call setup_odesolver(N=ns+1, solver='H-radau5', RT=rtol, AT=atol)

  do i = 1, 8
    t0 = (i-1)*dt
    t1 = i*dt
    call run_odesolver(ns+1, t0, t1, Z, rhs_native, jac_native, IJAC_chem, err)
    if (err < 0) error stop 'the integration failed'
    print '(f6.1,a,f9.2,a)', i*dt*1d3, ' ms', Z(ns+1), ' K'
  end do
end program reactor
```

The mixture ignites between 5 and 6 ms:

```text
   1.0 ms  1009.79 K
   2.0 ms  1022.47 K
   3.0 ms  1040.35 K
   4.0 ms  1070.20 K
   5.0 ms  1160.02 K
   6.0 ms  6261.87 K
   7.0 ms  6261.87 K
   8.0 ms  6261.87 K
```

The final temperature is very high because this mechanism has only five species: the burnt gas can't dissociate into
radicals, which would absorb heat.

`run_odesolver` and `setup_odesolver` belong to OSLO. A negative `err` means that the integration failed. `H-radau5` is
always available. If you built FLINT with SUNDIALS, you can use `cvode` instead.

## An equilibrium calculation

This program burns the same mixture at constant volume and prints the equilibrium state.

```fortran
program equilibrium
  use FLINT_Load_ThermoTransport, only: read_idealgas_thermo
  use FLINT_Lib_Thermodynamic,    only: ns, species_names
  use FLINT_CEA_solver,           only: CEA_solve
  implicit none
  real(8), allocatable :: rhoi(:), Y(:)
  real(8) :: T
  integer :: i, status

  if (read_idealgas_thermo('INPUT') /= 0) error stop 'cannot load the thermodynamic data'

  ! 20% methane and 80% oxygen by mass, at 1000 K and 3.25 kg/m3
  allocate(rhoi(ns), Y(ns))
  rhoi = 0d0
  rhoi(findloc(species_names, 'CH4', dim=1)) = 0.2d0*3.25d0
  rhoi(findloc(species_names, 'O2',  dim=1)) = 0.8d0*3.25d0

  call CEA_solve(1000d0, rhoi, T, Y, status)
  if (status /= 0) error stop 'no equilibrium found'

  print '(a,f9.2,a)', 'T = ', T, ' K'
  do i = 1, ns
    print '(a6,f10.6)', trim(species_names(i)), Y(i)
  end do
end program equilibrium
```

```text
T =   4978.66 K
   CH4  0.000000
    O2  0.181193
   CO2  0.056261
   H2O  0.449168
    CO  0.313379
```

With the ZK mechanism, which has 25 species, the temperature drops to 3829 K because the burnt gas can dissociate.

## A rocket nozzle

FLINT isn't only for CFD. This program computes the flow in a rocket nozzle with no mesh at all: a gas in chemical
equilibrium that expands from the chamber, as in NASA's CEA.

`CEA_solve` works at constant energy and volume, and that is enough. The gas expands in small steps. In each step it first
expands without reacting, at constant entropy; then `CEA_solve` lets it react at the energy and volume it has reached. The
smaller the steps, the closer the entropy stays to that of the chamber.

Copy the files of `database/ZK/` to `INPUT/` before you run it. Westbrook-Dryer has no radicals, so its chamber would be far
too hot.

```fortran
program nozzle
  use FLINT_Load_ThermoTransport, only: read_idealgas_thermo
  use FLINT_Lib_Thermodynamic,    only: ns, species_names, f_Rtot, f_gamma, H
  use FLINT_CEA_solver,           only: CEA_solve
  implicit none
  integer, parameter   :: n = 5000               ! steps
  real(8), parameter   :: expansion = 500d0      ! density of the chamber over density at the exit
  real(8), allocatable :: Y(:)
  real(8) :: rho, p, T, T_new, gamma, h0, u, flux, flux_max
  integer :: i, status

  if (read_idealgas_thermo('INPUT') /= 0) error stop 'cannot load the thermodynamic data'

  ! The chamber: oxygen and methane, 3.2 to 1 by mass, burn at constant volume from 1000 K
  allocate(Y(ns))
  Y = 0d0
  Y(findloc(species_names, 'O2',  dim=1)) = 3.2d0/4.2d0
  Y(findloc(species_names, 'CH4', dim=1)) = 1.0d0/4.2d0
  rho = 6.5d0
  call CEA_solve(1000d0, rho*Y, T, Y, status)
  if (status /= 0) error stop 'no equilibrium in the chamber'
  p  = rho*f_Rtot(Y)*T
  h0 = H(p, rho*Y)
  print '(a,f7.2,a,f8.2,a)', 'Chamber: ', p/1d5, ' bar', T, ' K'
  print '(a)', ' area ratio    p (bar)      T (K)    u (m/s)'

  flux_max = 0d0
  do i = 1, n
    ! Expand: same entropy, same composition
    gamma = f_gamma(rho*Y, p, rho, f_Rtot(Y))
    rho   = rho*expansion**(-1d0/n)
    T     = T*expansion**(-(gamma - 1d0)/n)
    ! React: same energy, same volume
    call CEA_solve(T, rho*Y, T_new, Y, status)
    if (status /= 0) error stop 'no equilibrium in the nozzle'
    T = T_new
    p = rho*f_Rtot(Y)*T
    ! The total enthalpy gives the velocity, the mass flow gives the area. The throat is where rho*u is largest
    u        = sqrt(2d0*(h0 - H(p, rho*Y)))
    flux     = rho*u
    flux_max = max(flux_max, flux)
    if (flux < flux_max .and. mod(i, 500) == 0) print '(4f11.3)', flux_max/flux, p/1d5, T, u
  end do
end program nozzle
```

```text
Chamber:  109.73 bar 3980.74 K
 area ratio    p (bar)      T (K)    u (m/s)
      1.018     54.105   3727.745   1512.389
      1.369     26.776   3500.844   2092.788
      2.125     13.292   3294.652   2510.422
      3.494      6.613   3104.369   2841.678
      5.930      3.295   2925.226   3116.958
     10.266      1.641   2751.702   3352.184
     18.011      0.815   2576.327   3556.967
     31.910      0.402   2388.731   3737.566
     56.961      0.196   2179.787   3897.873
    102.323      0.094   1954.588   4039.536
```

The table starts after the throat. To get the frozen flow, which keeps the composition of the chamber, remove the
three lines after `! React` from the loop.

[Equilibrium](../verification/equilibrium.md#a-rocket-nozzle) compares this nozzle with Cantera.

## More programs

- `src/test/equilibrium/test-nozzle.f90` is the nozzle above, in equilibrium and frozen, with more results.
- `examples/find_package/` is a small CMake project that uses an installed FLINT.
- `src/test/batch/test-batchF.f90` runs the reactors of the [Accuracy and performance](../verification/index.md) pages.
