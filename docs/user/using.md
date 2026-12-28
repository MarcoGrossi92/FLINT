# Using the library

Every program that uses FLINT follows the same steps: load the tables once at the start, then call the functions you need
in every cell. This page goes through properties, reactions and equilibrium. For the full list of arguments and return
codes, see the [API reference](api.md).

FLINT works in SI units, with moles in kmol. It describes a gas mixture by the partial densities of its species, `rhoi`,
in kg/m³. The species are in the order of the input files, and `species_names` tells you which is which.

## Gas properties

Load the tables of the mechanism:

```fortran
use FLINT_Load_ThermoTransport
use FLINT_Lib_Thermodynamic

err = read_idealgas_thermo('INPUT')
err = read_idealgas_transport('INPUT')     ! only if you need viscosity and conductivity
```

Both return 0 if all went well. After loading, `ns` is the number of species, `species_names` their names and `Ri_tab`
their gas constants. Then compute what you need:

```fortran
rho = sum(rhoi)
R   = f_Rtot(rhoi)
T   = EOS(p, rho, R)

cp    = f_cp(rhoi, T, rho)
gamma = f_gamma(rhoi, p, rho, R)
c     = f_ss(rhoi, p, rho, R)              ! speed of sound
call co_k_mi_lam_Wilke(rhoi, rho, T, mu, k)
```

For a finite-volume solver, `prim2cons` and `cons2prim` convert between primitive and conservative variables.

## Reactions

Load the reactions after the properties, then choose how to compute the rates:

```fortran
use FLINT_Load_Chemistry
use FLINT_Lib_Chemistry_wdot

err = read_chemistry('INPUT', mech_name)
call Assign_Mechanism(mech_name)
```

You can now get the source terms in every cell:

```fortran
call chemistry_source(rhoi, T, wdot)       ! kg/(m3 s)
```

`Assign_Mechanism` looks for a compiled routine with the name of your mechanism. If it finds one, `chemistry_source` calls
it. If not, FLINT prints a warning and uses its general procedure, which works for any mechanism but is slower.
[Compiled routines](chemistry_routines.md) helps you choose.

### Integrating the reactions

If your solver splits chemistry from transport, each cell becomes a small adiabatic reactor of constant volume. FLINT has
its equations ready for the ODE solvers of OSLO. The unknowns are the partial densities followed by the temperature:

```fortran
use FLINT_Lib_Chemistry_rhs
use oslo

call set_analytical_jacobian(.true.)       ! once, after Assign_Mechanism

Z(1:ns) = rhoi
Z(ns+1) = T
call run_odesolver(ns+1, t0, t1, Z, rhs_native, jac_native, IJAC_chem, err)
```

[Examples](examples.md#a-reactor) has a complete program, including how to set up the solver.

## Chemical equilibrium

The equilibrium solver finds the burnt state with the same internal energy and volume as the initial one. It needs only
the properties, not the reactions:

```fortran
use FLINT_CEA_solver

call CEA_solve(T, rhoi, T_eq, y_eq, status)
```

`T_eq` is the equilibrium temperature and `y_eq` the mass fractions. If `status` is 1, the solver found no equilibrium and
gives you back the initial state.

Constant energy and volume are also what you need in a flow. In each cell the flow equations give the density and the energy,
and `CEA_solve` gives the temperature and the composition. The same holds without a mesh, as in this
[rocket nozzle](examples.md#a-rocket-nozzle).

## Real fluids

For a single fluid near or above its critical point, FLINT reads its properties from tables in pressure and enthalpy.
Chemistry is not available in this case.

```fortran
err = read_realfluid_thermo('INPUT')
err = read_realfluid_transport('INPUT')    ! only if you need viscosity and conductivity

rho = ph2vars(p, h, rho_tab)
T   = ph2vars(p, h, T_tab)
c   = ph2vars(p, h, sound_tab)
```

`inside_fluid_tables(p, h)` tells you if a state is within the tables. Check it once per step: outside, `ph2vars` extrapolates
without a warning.

If you know the pressure and the temperature instead of the enthalpy, build the inverse table once, then convert:

```fortran
err = ph2pT()                              ! once, after read_realfluid_thermo
h   = pT2h(p, T)
```

The [API reference](api.md#real-fluid-tables) lists all the tables.

## Comparing with Cantera

If you build FLINT with Cantera, `rhs_cantera` computes the same reactor equations with the reaction rates of Cantera. This
is useful to check a mechanism. For production runs, use FLINT's own routines.
