# API Reference

This page lists the procedures and the module variables that a solver uses, module by module, with their arguments
and return codes. [Using the Library](using.md) shows how they fit together.

Conventions:

- Values are `real(8)` in SI units: K, Pa, kg/m³, J/kg, J/(kg·K), kg/kmol.
- Arrays over species run over `1:ns`, in the order of `phase.txt`. A mixture state is given by its partial
  densities `rhoi(ns)` (kg/m³), with `rho = sum(rhoi)`.
- The loaders read from the folder given, or from `INPUT/` when `folder` is absent, and prepend the module variable
  `FLINT_phase_prefix` (empty by default) to every file name. They return an `integer`: 0 on success.
- A table with a temperature axis has one row per kelvin: row `T` holds the value at `T` K, from `Tmin` to `Tmax`.
  Between rows the value is interpolated linearly. Out of the range, temperatures are clamped to it.

---

## Loading data

Module `FLINT_Load_ThermoTransport`, except `read_chemistry` (module `FLINT_Load_Chemistry`). The input files are
described in [Native Format](input/native.md). Each table is read from `<name>.dat` (Tecplot ASCII) or `<name>.szplt`
(Tecplot binary, which needs FLINT built with TecIO).

### Ideal gas

`err = read_idealgas_thermo([folder])` reads `phase.txt` (species names and molecular weights), `thermo.dat`
($c_p$, $h$, $s$ per species) and `composition.txt` (elemental composition, used by the equilibrium solver).

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | `phase.txt` not found |
| 2 | `phase.txt` cannot be read |
| 3 | Neither `thermo.dat` nor `thermo.szplt` found |
| 4 | The thermo table cannot be read, a zone is not on the 1 K grid, or the table has fewer zones than the species of `phase.txt` (one zone per species, in the order of `phase.txt`; an `[ERROR]` line names the file and the species without a zone) |
| 5 | `composition.txt` not found: the thermo tables are loaded, the equilibrium solver cannot be used |
| 6 | `composition.txt` cannot be read: as for 5 |

`err = read_idealgas_transport([folder])` reads `transport.dat`: viscosity and thermal conductivity per species. Call
it after `read_idealgas_thermo`.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Neither `transport.dat` nor `transport.szplt` found |
| 2 | The table cannot be read, or it has fewer zones than the species of `phase.txt` (one zone per species, in the order of `phase.txt`; an `[ERROR]` line names the file and the species without a zone) |
| 3 | A zone is not on the 1 K grid, or the table does not cover the thermo range (it must end at the last thermo temperature and start at or below the first) |

`err = read_idealgas_diffusion([folder])` reads `diffusion.dat`: the binary diffusion coefficients $D_{ij}$, one zone
per species pair in the order (1,2), (1,3), …, (1,ns), (2,3), …, at the reference pressure given in its title
(`Pref=<value> Pa`; 101325 Pa without it). Call it after `read_idealgas_thermo`.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Neither `diffusion.dat` nor `diffusion.szplt` found, or a single species (no pairs) |
| 2 | The table cannot be read |
| 3 | A zone is not on the 1 K grid, or the table does not cover the thermo range |
| 4 | The number of zones is not ns(ns−1)/2 |

`err = read_idealgas_composition([folder])` reads `composition.txt` alone (0 success, 1 not found, 2 cannot be
read); `read_idealgas_thermo` calls it.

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

`err = read_realfluid_transport([folder])` reads the viscosity and thermal conductivity on the same $(p, h)$ grid.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Neither `transport.dat` nor `transport.szplt` found |
| 2 | The table cannot be read |
| 3 | The table has more than one block |
| 4 | The grid is not that of `thermo.dat` |

`err = ph2pT()` builds the $(p, T)$ table of the enthalpy, `h_tab2D`, that `pT2h` reads, by inverting `T_tab`. Call it
once, after `read_realfluid_thermo`: 0 success, 1 already built, 2 grid too small, 3 real-fluid thermo not loaded, 4 a
row of `T_tab` cannot be inverted.

### Chemistry

`err = read_chemistry([folder], [mech_name])` reads `chemistry-info.txt` (the reactions, their third-body efficiencies
and, optionally, their reaction orders) and the rate tables `chemistry-Arrhenius.dat`, `chemistry-Troe.dat` and
`chemistry-Lindemann.dat`. `mech_name` (`character(*)`, out) returns the mechanism name, the first line of
`chemistry-info.txt`. Call it after `read_idealgas_thermo`.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | `chemistry-info.txt` not found |
| 2 | `chemistry-info.txt` cannot be read, or gives reaction orders for a falloff reaction |
| 3 | A rate table cannot be read |
| 4 | A rate table has fewer zones than its reactions |
| 5 | A falloff table is not admissible: $k_\infty$ or $k_0$ negative, or $F_\text{cent}$ not finite |
| 6 | A zone is not on the 1 K grid, or the table does not cover the thermo range |

`call free_chemistry_data()` (module `FLINT_Lib_Chemistry_data`) deallocates the chemistry tables, before loading
another mechanism.

### Pyrolysis-gas tables

Module `FLINT_Lib_PyrolysisGas`, independent of the other modules. The file is described in
[Native Format](input/native.md#7-pyrolysisdat-pyrolysis-gas-composition-tables).

`err = read_pyrolysis_tables(filename, species_names)` reads every table of `filename` and maps its columns by name onto
`species_names` (the species list of the solver, e.g. `species_names` of `FLINT_Lib_Thermodynamic`): a species of the
list that a table lacks gets 0; a species of a table that the list lacks must have a column of zeros. Tables read before
are dropped. On an error the message, with the line of the file, is printed on the standard output and on the error
unit, and no table is loaded.

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | The file cannot be opened |
| 2 | A read error, or the file ends inside a table |
| 3 | The first line is not `format 1` |
| 4 | A header line is not the one expected or holds a value out of range (counts, treatment, condensed flag against the treatment, elemental makeup not summing to 1 within 1e-8, a line after the last table) |
| 5 | A species of a table twice, or absent from the list with a column that is not identically 0 |
| 6 | Pressures or temperatures not positive and strictly ascending |
| 7 | A row whose values do not sum to 1 within 1e-8 |
| 8 | A data row without the number of values of its table |
| 9 | No `end table` after the last data row of a table |
| 10 | A data row with a negative value (a mass fraction, or `X_C`) |
| 11 | A table with the name of a table before it |

`n = pyrolysis_table_count()` is the number of tables loaded (0 before a successful read).
`call pyrolysis_table_info(id, name, treatment, has_condensed, pmin, pmax, Tmin, Tmax)` returns the name, the treatment
(`gas-only`, `strip` or `condensed`), whether the rows carry the condensed-carbon fraction, and the range of table `id`.
`call pyrolysis_gas_composition(id, p, T, y [, x_condensed])` (pure) returns the composition at `p` [Pa] and `T` [K] on
the order of `species_names` (`y` of its size), bilinear in $(p, T)$ on the cell of the grid that holds the point, and
the condensed-carbon mass fraction (0 without that column). A point outside the table takes the value at the nearest
point of its boundary. A table of one pressure is linear in $T$.

---

## Module variables

Module `FLINT_Lib_Thermodynamic`. The loaders set them; a solver reads them.

| Variable | Description | Unit |
|---|---|---|
| `ns` | Number of species | |
| `species_names(ns)` | Species names | |
| `wm_tab(ns)` | Molecular weights | kg/kmol |
| `Ri_tab(ns)` | Specific gas constants, `Runiv/wm_tab` | J/(kg·K) |
| `Runiv` | Universal gas constant, 8314.46261815324 (exact SI value) | J/(kmol·K) |
| `ne`, `elements_names(ne)`, `species_composition(ne, ns)` | Elements and elemental composition | |
| `Tmin`, `Tmax` | First and last row of the temperature tables | K |
| `cp_tab(Tmin:Tmax, ns)` | Specific heat at constant pressure | J/(kg·K) |
| `h_tab(Tmin:Tmax, ns)` | Specific enthalpy | J/kg |
| `s_tab(Tmin:Tmax, ns)` | Specific entropy | J/(kg·K) |
| `dcpi_tab(Tmin:Tmax, ns)` | The `dCp` column of `thermo.dat` | |
| `mi_tab(Tmin:Tmax, ns)` | Dynamic viscosity | Pa·s |
| `k_tab(Tmin:Tmax, ns)` | Thermal conductivity | W/(m·K) |
| `dij_tab(Tmin:Tmax, ndij)` | Binary diffusion coefficients at `dij_pref`, `ndij = ns(ns−1)/2` pairs | m²/s |
| `dij_pref` | Reference pressure of `dij_tab` | Pa |

Real fluid, on the $(p, h)$ grid `pmin + i*deltap`, `hmin + j*deltah`, with `i` and `j` from 0:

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

---

## Ideal-gas properties

Module `FLINT_Lib_Thermodynamic`. Every procedure is `pure`.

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
| `call co_DS(rhoi, p, rho, Rtot, Dm)` | Mixture-averaged diffusion coefficients `Dm(ns)`, m²/s: $(1-X_s)/\sum_{j\neq s} X_j/D_{sj}$, scaled from `dij_pref` to `p` |
| `prim2cons(prim)`, `cons2prim(cons, T)` | Conservative from primitive variables, and the converse (see below) |
| `call check_gas_state(rhoi, p, error)` | Raises every `rhoi` to at least 1e-20; `error` = 1 for `p < 0`, 2 for a temperature out of `Tmin..Tmax-1`, 0 otherwise |

The primitive variables are `(rhoi(1:ns), u(1:nd), p)` and the conservative ones `(rhoi(1:ns), rho*u(1:nd), rho*E0)`,
for `nd` velocity components. `cons2prim` finds the temperature that gives the energy exactly, inverting the 1 K
table to round-off: `prim2cons(cons2prim(cons, T))` returns `cons`. `T` is a first guess, the bin of the table
searched first (the previous temperature of the cell); there is no tolerance. An energy outside the table has no
temperature, because the properties are constant beyond it: `cons2prim` returns one outside `Tmin..Tmax-1`, which
`check_gas_state` flags, and that state does not go back to `cons`.

### Real fluid

| Procedure | Returns |
|---|---|
| `ph2vars(p, h, tab2D)` | The value of a real-fluid table (`rho_tab`, `T_tab`, …) at $(p, h)$, by bilinear interpolation; $(p, h)$ must lie on the grid |
| `pT2h(p, T)` | The specific enthalpy at $(p, T)$, J/kg; needs `ph2pT()` |

---

## Finite-rate chemistry

Module `FLINT_Lib_Chemistry_wdot`.

`call Assign_Mechanism(name)` selects the procedure that computes the source terms. A name with a compiled routine
selects that routine, and its analytical Jacobian when it has one:

`WD`, `WD-Andersen`, `JLR-Nasuti`, `Frassoldati`, `CKJLR-10sp`, `Smooke`, `CORIA-CNRS`, `TSR-CDF-13`, `TSR-GP-24`,
`TSR-Rich-31`, `ZK`, `CoronettiC4H6`, `Singh`, `Singh-WC32`, `Frolov`, `Frolov_nopressure`, `Nassini`, `Troyes`,
`Ecker`, `Cross`, `Pelucchi`, `OSK`, `ONERA-7`, `SanDiego`, `FFCMy-12`, `Gerlinger-9`.

The TSR names, and the names of any other [external mechanism](database.md#external-mechanisms), are hooked only
when their family is in `database/external/`.

For these names the loaded species and rate tables must match the routine: `Assign_Mechanism` checks them and stops
with the expected and the loaded lists when they differ. Called before the data are loaded, it checks them at the
first call of `chemistry_source`. Any other name selects the general procedure, which evaluates the mechanism of
`chemistry-info.txt`, and prints a WARNING; in strict mode it stops instead. Strict mode is set by the module
variable `FLINT_strict_mechanism` (`logical`, default `.false.`) or by the environment variable
`FLINT_STRICT_MECHANISM` set to `1`, `true`, `yes` or `on`, in any letter case.

| Procedure pointer | Arguments |
|---|---|
| `call chemistry_source(roi, temp, omegadot)` | `roi(ns)`, partial densities, kg/m³ (inout); `temp`, K (in); `omegadot(ns)`, net mass production rates, kg/(m³·s) (out) |
| `call chemistry_jacobian(roi, temp, dwdr, dwdT)` | `dwdr(i,j)` = $\partial\dot\omega_i/\partial\rho_j$, `dwdT(i)` = $\partial\dot\omega_i/\partial T$ (out). Null when the mechanism has no analytical Jacobian |

### Constant-volume reactor

Module `FLINT_Lib_Chemistry_rhs`. The state of an adiabatic constant-volume reactor is `Z = (rhoi(1:ns), T)`, with
`nz = ns + 1`, and the signatures are those of the ODE solvers of OSLO.

| Procedure | Description |
|---|---|
| `call rhs_native(nz, time, Z, F)` | `F = (omegadot(1:ns), dT/dt)`. Evaluates concentrations unclipped by default (matching Cantera); set `clip_negative_concentrations = .true.` to restore legacy `max(Z(1:ns), 0)` clipping. Every `F` is −1 when `T` is NaN or out of the thermo or rate tables |
| `call jac_native(nz, time, Z, DFY, LDFY, RPAR, IPAR)` | Analytical Jacobian of `rhs_native`, from `chemistry_jacobian` (honours `clip_negative_concentrations`) |
| `call set_analytical_jacobian(flag)` | Sets `IJAC_chem` to 1, so that the ODE solver calls `jac_native`, when `flag` is true and the mechanism has an analytical Jacobian; otherwise 0 (finite differences, with a message if `flag` is true). Call it after `Assign_Mechanism` |
| `call rhs_cantera(nz, time, Z, F)` | As `rhs_native`, with the rates of Cantera's phase `gas` (module variable; `USE_CANTERA` only) |

Module variable `clip_negative_concentrations` (`logical`, default `.false.`): when `.false.`, `rhs_native` and `jac_native` pass `Z(1:ns)` directly to `chemistry_source` and `chemistry_jacobian` without clipping negative partial densities to zero, avoiding the $C^0$ kink at $Z_i = 0$ that corrupts finite-difference Jacobians and collapses stiff ODE step sizes when trace species hover near zero. Set to `.true.` to compare against the legacy `max(Z(1:ns), 0)` behaviour.

The rate coefficients of the tables are read by `f_kf`, `f_kb` (module `FLINT_Lib_Chemistry_data`), `f_k_troe`, `f_k_lindemann` and `f_k_plog` (module `FLINT_Lib_Chemistry_falloff`), which the mechanism routines call; see
[Mechanism Routines](chemistry_routines.md).

---

## Chemical equilibrium

Module `FLINT_CEA_solver`. It needs the thermo tables and `composition.txt` (`read_idealgas_thermo` returning 0).

`call CEA_solve(T_in, rhoi_in, T_out, rhoi_out, [status])` computes the equilibrium at constant internal energy and
volume of the state `(T_in, rhoi_in)`: `T_out`, K, and `rhoi_out(ns)`, the equilibrium **mass fractions**. It
initializes the solver (`CEA_initialize_global`, module `FLINT_CEA_setup`) at its first call in each thread.

`status` (`integer`, out, optional) is 0 when the iteration converged and 1 when it did not, for instance for a state
whose energy lies beyond the thermo tables. Without convergence `T_out = T_in`, and `rhoi_out` holds the mass
fractions of the input state, `rhoi_in/sum(rhoi_in)`. Each such call also writes one line, to standard output and to
standard error, with the input state:

```text
[WARNING] FLINT CEA_solve: no equilibrium for T_in =  3.0000E+04 K, rho =  3.2500E+00 kg/m3: returning T_in and the input mass fractions (status 1)
```

---

## Cantera

Module `FLINT_cantera_load`, built with `USE_CANTERA` only.

`call load_phase(phase, filename, [phase_name])` imports the phase `phase_name` of the Cantera file `filename` into
`phase` (`type(phase_t)`, from Cantera's Fortran interface).
