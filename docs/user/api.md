# API reference

Every procedure and module variable that a solver uses, with its arguments and return codes. If you are new to FLINT, start
with [Using the library](using.md), which shows how they fit together.

Some rules hold everywhere:

- Real values are `real(8)`, in SI units with the kilomole: K, Pa, kg/m³, J/kg, J/(kg·K), kg/kmol.
- Arrays over species run from 1 to `ns`, in the order of `phase.txt`. The state of a mixture is given by its partial
  densities `rhoi(ns)`, in kg/m³, with `rho = sum(rhoi)`.
- Row `T` of a table is the value at `T` kelvin, from `Tmin` to `Tmax`. FLINT interpolates linearly between rows, and
  outside the range it uses the value at the end.

## Loading data

These functions are in the module `FLINT_Load_ThermoTransport`, except `read_chemistry`, which is in
`FLINT_Load_Chemistry`. They return an integer, 0 on success.

`folder` is optional: without it they read from `INPUT/`. If your files have a common prefix, set the module variable
`FLINT_phase_prefix`. A table can be Tecplot ASCII (`<name>.dat`) or binary (`<name>.szplt`, if FLINT was built with TecIO).
[Native format](input/native.md) describes the files.

### Ideal gas

`err = read_idealgas_thermo([folder])` reads `phase.txt` (species names and molecular weights), `thermo.dat`
($c_p$, $h$, $s$ per species) and `composition.txt` (elemental composition, used by the equilibrium solver).

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | `phase.txt` not found |
| 2 | `phase.txt` cannot be read |
| 3 | Neither `thermo.dat` nor `thermo.szplt` found |
| 4 | The thermo table cannot be read, a zone is not on the 1 K grid, or the table has fewer zones than the species of `phase.txt` |
| 5 | `composition.txt` not found. The thermo tables are loaded: only the equilibrium solver can't be used |
| 6 | `composition.txt` cannot be read. As for 5 |

`err = read_idealgas_transport([folder])` reads `transport.dat`: viscosity and thermal conductivity per species. Call
it after `read_idealgas_thermo`.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Neither `transport.dat` nor `transport.szplt` found |
| 2 | The table cannot be read, or has fewer zones than the species of `phase.txt` |
| 3 | A zone is not on the 1 K grid, or the table does not cover the [range of the thermo table](input/native.md#the-temperature-grid) |

`err = read_idealgas_diffusion([folder])` reads the binary diffusion coefficients from `diffusion.dat`. Call it after
`read_idealgas_thermo`.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Neither `diffusion.dat` nor `diffusion.szplt` found, or a single species (no pairs) |
| 2 | The table cannot be read |
| 3 | A zone is not on the 1 K grid, or the table does not cover the range of the thermo table |
| 4 | The number of zones is not ns(ns−1)/2 |

`err = read_idealgas_composition([folder])` reads `composition.txt` alone. You rarely need it, because
`read_idealgas_thermo` calls it. It returns 1 if the file is not found and 2 if it cannot be read.

### Real fluid

`err = read_realfluid_thermo([folder])` reads the species name from `phase.txt` and the $(p, h)$ table `thermo.dat`.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | `phase.txt` not found |
| 2 | `phase.txt` cannot be read |
| 3 | Neither `thermo.dat` nor `thermo.szplt` found |
| 4 | The table cannot be read |
| 5 | The table has more than one block |
| 6 | The table has fewer than two pressures or two enthalpies |

`err = read_realfluid_transport([folder])` reads the viscosity and thermal conductivity on the same $(p, h)$ grid.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Neither `transport.dat` nor `transport.szplt` found |
| 2 | The table cannot be read |
| 3 | The table has more than one block |
| 4 | The grid is not that of `thermo.dat` |

`err = ph2pT()` builds the table that `pT2h` needs to give the enthalpy from pressure and temperature. Call it once, after
`read_realfluid_thermo`.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | The table was already built |
| 2 | The grid is too small |
| 3 | The real-fluid thermo table is not loaded |
| 4 | The temperature table cannot be inverted |

### Chemistry

`err = read_chemistry([folder], [mech_name])` reads `chemistry-info.txt` and the rate tables that the mechanism needs.
`mech_name` (`character(*)`, out) returns the mechanism name, for `Assign_Mechanism`. Call it after `read_idealgas_thermo`.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | `chemistry-info.txt` not found |
| 2 | `chemistry-info.txt` cannot be read |
| 3 | A rate table cannot be read |
| 4 | A rate table has fewer zones than its reactions, or `chemistry-Plog.dat` / `chemistry-Chebyshev.dat` is malformed |
| 5 | A value is not allowed: a negative falloff or PLOG rate, a broadening factor that is not finite, invalid pressures |
| 6 | A zone is not on the 1 K grid, or the table does not cover the range of the thermo table |

To load another mechanism, first call `free_chemistry_data()` (module `FLINT_Lib_Chemistry_data`), which frees the tables of
the current one.

### Pyrolysis-gas tables

The module `FLINT_Lib_PyrolysisGas` works without the others. It reads a [`pyrolysis.dat`](input/native.md#pyrolysisdat) and
gives the composition of the pyrolysis gas at any pressure and temperature.

`err = read_pyrolysis_tables(filename, species_names)` reads all the tables of the file, in place of any read before.
`species_names` is the species list of your solver, for example that of `FLINT_Lib_Thermodynamic`, and columns are matched to
it by name. A species that a table doesn't have gets 0. A species of the table that your list doesn't have must be zero
everywhere, or the file is refused. If something is wrong, FLINT prints the line of the file and loads nothing.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | The file cannot be opened |
| 2 | A read error, or the file ends inside a table |
| 3 | The first line is not `format 1` |
| 4 | A header line is not the expected one, or has a value that is not allowed |
| 5 | A species appears twice in a table, or is missing from your list and not zero |
| 6 | Pressures or temperatures not positive and strictly ascending |
| 7 | The values of a row do not sum to 1 within 1e-8 |
| 8 | A row has too few or too many values |
| 9 | `end table` is missing |
| 10 | A row has a negative value |
| 11 | Two tables have the same name |

| Procedure | What it does |
|---|---|
| `n = pyrolysis_table_count()` | Number of tables loaded |
| `call pyrolysis_table_info(id, name, treatment, has_condensed, pmin, pmax, Tmin, Tmax)` | Name, treatment and range of table `id`, and whether it has the condensed-carbon fraction |
| `call pyrolysis_gas_composition(id, p, T, y [, x_condensed])` | Mass fractions `y` at `p` (Pa) and `T` (K), in the order of your list, and the mass fraction of condensed carbon (0 if the table has none) |

The composition is interpolated linearly in pressure and temperature. Outside the table you get the value at its nearest
edge.

## Module variables

These are in the module `FLINT_Lib_Thermodynamic`. The loaders fill them, and your solver can read them.

### Ideal-gas tables

| Variable | Description | Unit |
|---|---|---|
| `ns` | Number of species | |
| `species_names(ns)` | Species names | |
| `wm_tab(ns)` | Molecular weights | kg/kmol |
| `Ri_tab(ns)` | Specific gas constants, `Runiv/wm_tab` | J/(kg·K) |
| `Runiv` | Universal gas constant, 8314.46261815324 | J/(kmol·K) |
| `ne`, `elements_names(ne)`, `species_composition(ne, ns)` | Elements and elemental composition | |
| `Tmin`, `Tmax` | First and last row of the temperature tables | K |
| `cp_tab(Tmin:Tmax, ns)` | Specific heat at constant pressure | J/(kg·K) |
| `h_tab(Tmin:Tmax, ns)` | Specific enthalpy | J/kg |
| `s_tab(Tmin:Tmax, ns)` | Specific entropy | J/(kg·K) |
| `dcpi_tab(Tmin:Tmax, ns)` | Temperature derivative of the specific heat | J/(kg·K²) |
| `mi_tab(Tmin:Tmax, ns)` | Dynamic viscosity | Pa·s |
| `k_tab(Tmin:Tmax, ns)` | Thermal conductivity | W/(m·K) |
| `dij_tab(Tmin:Tmax, ndij)` | Binary diffusion coefficients at `dij_pref`, `ndij = ns(ns−1)/2` pairs | m²/s |
| `dij_pref` | Reference pressure of `dij_tab` | Pa |

### Real-fluid tables

They are on the grid of pressure and enthalpy `pmin + i*deltap`, `hmin + j*deltah`, with `i` and `j` from 0.

| Table | Property | Unit |
|---|---|---|
| `rho_tab` | Density | kg/m³ |
| `T_tab` | Temperature | K |
| `dT_tab` | $(\partial\rho/\partial T)_p$ | kg/(m³·K) |
| `rh_tab` | $(\partial\rho/\partial h)_p$ | kg²/(m³·J) |
| `hT_tab` | $c_p = (\partial h/\partial T)_p$ | J/(kg·K) |
| `s_tab2D` | Specific entropy | J/(kg·K) |
| `rp_tab` | $(\partial\rho/\partial p)_h$ | kg/(m³·Pa) |
| `sound_tab` | Speed of sound | m/s |
| `mi_tab2D` | Dynamic viscosity | Pa·s |
| `k_tab2D` | Thermal conductivity | W/(m·K) |

## Ideal-gas properties

Module `FLINT_Lib_Thermodynamic`. All procedures are `pure`.

| Procedure | Returns |
|---|---|
| `f_Rtot(rhoi)` | Gas constant of the mixture, J/(kg·K) |
| `f_molecularWeight(rhoi)` | Molecular weight of the mixture, kg/kmol |
| `call co_rotot_Rtot(rhoi, rho, R)` | `rho = sum(rhoi)` and `R = f_Rtot(rhoi)` |
| `EOS(p, rho, R)` | Temperature of the perfect gas, `p/(rho*R)`, K |
| `f_cp(rhoi, T, rho)` | $c_p$ of the mixture, J/(kg·K) |
| `f_gamma(rhoi, p, rho, Rtot)` | Ratio of specific heats $\gamma$ |
| `f_ss(rhoi, p, rho, Rtot)` | Speed of sound, m/s |
| `H(p, rhoi)`, `H0(p, rhoi, u)` | Static and total ($+u^2/2$) specific enthalpy of the mixture, J/kg |
| `E(p, rhoi)`, `E0(p, rhoi, u)` | Static ($H - p/\rho$) and total specific internal energy, J/kg |
| `cpi(i, T)`, `H0i(i, T)`, `S0i(i, T)` | $c_p$, $h$ and $s$ of species `i` |
| `f_tabT(T, i, tab)` | Any `(Tmin:Tmax, ns)` table of species `i` at `T` |
| `mass2molar(Y)`, `molar2mass(X)` | Mole fractions from mass fractions, and the converse |
| `f_laminarViscosity(rhoi, p, rho, Rtot)` | Viscosity of the mixture (Wilke), Pa·s |
| `call co_k_mi_lam_Wilke(rhoi, rho, T, mu, k)` | Viscosity and thermal conductivity of the mixture (Wilke) |
| `call co_DS(rhoi, p, rho, Rtot, Dm)` | Mixture-averaged diffusion coefficients `Dm(ns)`, m²/s: see [Species diffusion](../theory/thermo.md#species-diffusion) |
| `prim2cons(prim)`, `cons2prim(cons, T)` | Conservative from primitive variables, and the converse |
| `call check_gas_state(rhoi, p, error)` | Raises every `rhoi` to at least 1e-20; `error` = 1 for `p < 0`, 2 for a temperature out of `Tmin..Tmax-1`, 0 otherwise |

The primitive variables are `(rhoi(1:ns), u(1:nd), p)` and the conservative ones `(rhoi(1:ns), rho*u(1:nd), rho*E0)`, where
`nd` is the number of velocity components.

In `cons2prim`, `T` is only a first guess, and the previous temperature of the cell is a good one. The result doesn't depend
on it. There is no tolerance either: `prim2cons` gives back the same conservative variables to round-off.

If the energy is outside the table, no temperature matches it. `cons2prim` then returns a temperature outside the range, and
`check_gas_state` reports it.

### Real fluid

| Procedure | Returns |
|---|---|
| `ph2vars(p, h, tab2D)` | The value of a real-fluid table (`rho_tab`, `T_tab`, …) at pressure `p` and enthalpy `h` |
| `pT2h(p, T)` | The specific enthalpy at pressure `p` and temperature `T`, J/kg. Call `ph2pT()` once before |
| `inside_fluid_tables(p, h)` | `.true.` if `p` and `h` are within the tables, edges included |

Outside the tables, `ph2vars` and `pT2h` continue the nearest cell in a straight line and give no warning. The value soon becomes
wrong, so check the state with `inside_fluid_tables`.

## Finite-rate chemistry

Module `FLINT_Lib_Chemistry_wdot`.

`call Assign_Mechanism(name)` chooses how the source terms are computed. If FLINT has a compiled routine with that name, it uses
it, with its analytical Jacobian if there is one. Otherwise it uses the general procedure and prints a warning.

These names have a compiled routine:

`WD`, `WD-Andersen`, `JLR-Nasuti`, `Frassoldati`, `CKJLR-10sp`, `Smooke`, `CORIA-CNRS`, `TSR-CDF-13`, `TSR-GP-24`,
`TSR-Rich-31`, `ZK`, `CoronettiC4H6`, `Singh`, `Singh-WC32`, `Frolov`, `Frolov_nopressure`, `Nassini`, `Troyes`,
`Ecker`, `Cross`, `Pelucchi`, `OSK`, `ONERA-7`, `SanDiego`, `FFCMy-12`, `Gerlinger-9`.

The TSR names, and those of any other [external mechanism](database.md#external-mechanisms), work only if their folder is in
`database/external/`.

For a compiled routine, FLINT checks that the species and the rate tables you loaded are the right ones, and
[stops if they are not](chemistry_routines.md#mechanism-contract-check). If you call `Assign_Mechanism` before loading the data,
the check waits until the first call of `chemistry_source`.

If you want the program to stop rather than fall back on the general procedure, set the module variable
`FLINT_strict_mechanism = .true.`, or the environment variable `FLINT_STRICT_MECHANISM=1`.

| Procedure pointer | Arguments |
|---|---|
| `call chemistry_source(roi, temp, omegadot)` | `roi(ns)`, partial densities, kg/m³ (inout); `temp`, K (in); `omegadot(ns)`, net mass production rates, kg/(m³·s) (out) |
| `call chemistry_jacobian(roi, temp, dwdr, dwdT)` | `dwdr(i,j)` = $\partial\dot\omega_i/\partial\rho_j$, `dwdT(i)` = $\partial\dot\omega_i/\partial T$ (out). Null if the mechanism has no analytical Jacobian |

### Constant-volume reactor

The module `FLINT_Lib_Chemistry_rhs` has the equations of an adiabatic reactor of constant volume. Its state is
`Z = (rhoi(1:ns), T)`, with `nz = ns + 1` values. The procedures have the arguments that OSLO's ODE solvers expect.

| Procedure | Description |
|---|---|
| `call rhs_native(nz, time, Z, F)` | `F = (omegadot(1:ns), dT/dt)`. If `T` is NaN or outside the tables, every `F` is −1 |
| `call jac_native(nz, time, Z, DFY, LDFY, RPAR, IPAR)` | Analytical Jacobian of `rhs_native` |
| `call set_analytical_jacobian(flag)` | With `.true.`, the ODE solver uses `jac_native`. If the mechanism has no analytical Jacobian, a message says so and the solver keeps finite differences. Call it after `Assign_Mechanism` |
| `call rhs_cantera(nz, time, Z, F)` | As `rhs_native`, with Cantera's rates for the phase `gas` (module variable). Only with `USE_CANTERA` |

By default, small negative densities go into the rates as they are, as in Cantera. The alternative is to set them to zero with
`clip_negative_concentrations = .true.` (module variable), as older versions did. This puts a kink in the rates at zero, which can make a
stiff solver take tiny steps.

### Rate constants

The compiled routines read the tables with the functions below. You need them only if you write a routine by hand.

| Module | Functions |
|---|---|
| `FLINT_Lib_Chemistry_data` | `f_kf`, `f_kb` |
| `FLINT_Lib_Chemistry_falloff` | `f_k_troe`, `f_k_lindemann`, `f_k_sri`, `f_k_plog`, `f_k_chebyshev` |

Each has a form ending in `_deriv` that also gives the derivative with respect to temperature.

They interpolate linearly in temperature. With `smooth_rate_tables = .true.` (module `FLINT_Lib_Chemistry_data`) they use a cubic
instead: see [Interpolation of the rate tables](chemistry_routines.md#interpolation-of-the-rate-tables).

## Chemical equilibrium

Module `FLINT_CEA_solver`. It needs the thermo tables and `composition.txt`, so `read_idealgas_thermo` must have returned 0.

`call CEA_solve(T_in, rhoi_in, T_out, rhoi_out, [status])` finds the equilibrium of the state `(T_in, rhoi_in)` at constant
internal energy and volume. `T_out` is the temperature in K. Despite its name, `rhoi_out(ns)` holds **mass fractions**.

`status` (integer, optional) is 0 if the iteration converged and 1 if it didn't, for example because the energy is beyond the
tables. Without convergence you get back the temperature and the mass fractions of the input, and FLINT prints a warning:

```text
[WARNING] FLINT CEA_solve: no equilibrium for T_in =  3.0000E+04 K, rho =  3.2500E+00 kg/m3: returning T_in and the input mass fractions (status 1)
```

## Cantera

Module `FLINT_cantera_load`, only with `USE_CANTERA`.

`call load_phase(phase, filename, [phase_name])` reads a phase from a Cantera file into `phase`, a `type(phase_t)` of
Cantera's Fortran interface.
