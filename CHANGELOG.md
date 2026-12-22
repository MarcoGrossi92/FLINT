# Changelog

All notable changes to FLINT are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html): see
[Semantic Versioning](https://marcogrossi92.github.io/FLINT/development/versioning/) in the documentation for what
a major, a minor and a patch release of FLINT may change.

## [Unreleased]

### Added

- Support for `pressure-dependent-Arrhenius` (PLOG) reactions in the chemistry loader, `f_k_plog`
  (`FLINT_Lib_Chemistry_falloff`), and the `general` procedure: plain-text `chemistry-Plog.dat`
  (`format 1`, matching `pyrolysis.dat`, allowing a variable number of pressure levels per reaction,
  multi-line pressure lists, and blank lines/`#` comments in both headers and `data`), strict 1 K
  grid (`|T_row - T| <= 1e-8` K), exact per-line column-count, and value checks (`ios = 3..6`),
  Cantera 3.x logarithmic interpolation in `ln p` using ideal-gas pressure `p = Runiv * T * sum(coi)`,
  endpoint clamping (including `np = 1` and `p <= 0`), `1e-300` underflow floor, and `kc <= 0` for
  irreversible reactions. Mechanisms with no Arrhenius-type reactions (`nrc_arrh == 0`) no longer
  require `chemistry-Arrhenius.dat`. Test `chemistry/plog` (quick) with generator
  `test/chemistry/plog/make_plog.py`.
- Explicit forward reaction orders (`Reaction orders` block of `chemistry-info.txt`) are now
  accepted on PLOG reactions in `read_chemistry` and evaluated in `general` via `pow_order`
  (including negative orders yielding zero rate at zero concentration, non-reactant orders, and
  explicit zero orders overriding reactant stoichiometry). Falloff reactions (`falloff-Troe`,
  `falloff-Lindemann`) continue to be refused (`ios = 2`).
- `pow_order` and `ipow` moved to `FLINT_Lib_Chemistry_data` (re-exported by
  `FLINT_Lib_Chemistry_wdot`) so compiled mechanism routines can call `pow_order` without circular
  dependencies.
- Test `chemistry/ytf` (quick) verifying `utils/YTF.py`-generated subroutines and analytical
  Jacobians against `general`, Cantera 3.x, `jac_native_fd`, and `H-radau5` (`IJAC = 1` vs `0`)
  (`test/chemistry/ytf/make_ytf.py`).
- `utils/YTF.py --jacobian` option generating an exact analytical Jacobian subroutine
  `<name>_jac(roi, temp, dwdr, dwdT)` (`chemjac_if`) alongside `<name>`, covering elementary
  Arrhenius, three-body with efficiencies, Troe and Lindemann falloff (including the Troe
  broadening factor), PLOG (including $\partial\ln k/\partial\ln p$ on all species and $T$),
  explicit reaction orders (`dpow_order` in `FLINT_Lib_Chemistry_data`), fractional stoichiometry,
  and irreversible reactions, with exact derivative helpers (`f_k_troe_deriv`,
  `f_k_lindemann_deriv`, `f_k_plog_deriv`, `f_F_deriv`) in `FLINT_Lib_Chemistry_falloff`.
- External mechanisms (`FLINT_Lib_Chemistry_external::external_mechanism` and
  `utils/mechanism_contract.py`) can now register an analytical Jacobian via the `"jacobian"`
  contract field so `Assign_Mechanism` hooks `chemistry_jacobian` and
  `set_analytical_jacobian(.true.)` sets `IJAC_chem = 1`.

### Changed

- `utils/YTF.py`: added PLOG (`f_k_plog`), explicit forward reaction orders (including negative,
  zero-override, and non-reactant orders), exact double-precision fractional stoichiometric
  coefficients (replacing `int()` truncation), irreversibility read from `reaction.reversible`,
  `third_body.default_efficiency` support for Troe and Lindemann falloff reactions with compact `M`
  expressions, chunked `omegadot` accumulation for large mechanisms, error on unsupported reaction
  types, and optional `-o`/`--output` and `--name` CLI flags.
- `utils/mechanism_contract.py` (and regenerated `Lib_Chemistry_contract.f90` /
  `Lib_Chemistry_external.f90`): extended reaction-count checks to include PLOG (`nrc_plog`,
  defaulting to `0` in existing JSON records) and updated the fingerprint parser for `f_k_plog`,
  `pow_order`, compact `M`, irreversible reactions, and chunked `omegadot`.
- `read_chemistry` parses `N.ro reactions` after `=` instead of a fixed `I4` field (removing the
  9999-reaction limit).
- `rhs_native` and `jac_native` (`FLINT_Lib_Chemistry_rhs`) no longer clip negative partial
  densities with `max(Z(1:ns), 0)` by default, matching Cantera and eliminating the $C^0$ kink at
  zero that degraded finite-difference Jacobians and step-size control of stiff ODE solvers.
  Set `clip_negative_concentrations = .true.` to restore the legacy clipping. For negative-value
  safety, `f_F` now uses Cantera's `log10(max(Pr, 1e-300))` floor (continuous across `Pr = 0`),
  `general` evaluates Troe/Lindemann concentration products via `pow_order`, and `Frolov` guards
  `p <= 0`. Test `chemistry/rhs-clip` (quick).
- `general` (`FLINT_Lib_Chemistry_wdot`) now evaluates Arrhenius, Troe, Lindemann, and PLOG
  reactions over compressed-row sparse species lists (`rxn_sparse_t`, built in `read_chemistry`
  and released in `free_chemistry_data`) instead of scanning all `ns` species three times per
  reaction, computing third-body concentrations from the total molar concentration plus sparse
  non-baseline efficiency deltas (as in Cantera), skipping reverse products on irreversible steps,
  and scaling by molecular weights once at the end. Results agree with the previous dense loop to
  round-off (`<= 1e-15` relative difference). Test `chemistry/general-sparse` (quick).

### Fixed

- The 1 K grid check of the thermo, transport and rate tables (`grid_1K_zone`: `thermo.dat`, `transport.dat`, `diffusion.dat`,
  `chemistry-Arrhenius.dat`, `chemistry-Troe.dat`, `chemistry-Lindemann.dat`) compares every row temperature with
  its integer within `1e-8` K: `nint` took a row labelled 1000.4 K as the 1000 K row, so its values were stored at
  the wrong temperature. A non-finite row temperature is refused too (it was passed to `nint`). Tests in
  `chemistry/ranges`.

## [2.1.1] - 2026-12-10

### Fixed

- `cons2prim` inverts the energy table exactly: `prim2cons(cons2prim(cons))` returns the energy to round-off (it
  was off by about 1e-11 per call, more with an energy near zero). Results change in the last digits. Issue #18.
- The 0 K row the thermo loader adds holds `h(1 K) - cp(1 K) * 1 K`, along the constant `cp` of that row: it was 0,
  so the enthalpy jumped by the formation enthalpy between 0 and 1 K.
- `check_gas_state` flags a temperature above `Tmax-1`, where the tables stop (was `Tmax`).
- `read_idealgas_thermo` and `read_idealgas_transport` refuse a table with fewer zones than species (`ios = 4` /
  `2`), naming the species without a zone: it was read past its last zone (segmentation fault).

## [2.1.0] - 2026-11-13

### Added

- Pyrolysis-gas composition tables (module `FLINT_Lib_PyrolysisGas`, file `src/lib/Lib_PyrolysisGas.f90`): the
  equilibrium composition y(p, T) of the gas that a pyrolysing material blows through its char, read from a plain-text
  file (`INPUT/<prefix>pyrolysis.dat`, written by ATLAS GPB; format in Native Format) with one table per material,
  mapped by name onto the species list of the solver, and interpolated bilinearly in (p, T), clamped to the table.
  `read_pyrolysis_tables(filename, species_names)` (return codes 0-11), `pyrolysis_table_count()`,
  `pyrolysis_table_info(id, ...)`, `pyrolysis_gas_composition(id, p, T, y [, x_condensed])` (pure). Test
  `thermo/pyrolysis-gas` (quick). Nothing else changes.

- External mechanisms: mechanisms kept out of the repository, in the git-ignored folder `database/external/` (`-DFLINT_EXTERNAL_DIR=<path>` for another one). Each family holds its mechanism
  folders, its routines (`FLINT/src/*.f90`) and their records of the mechanism contract
  (`FLINT/mechanism_contract.json`).

- The TSR mechanisms (`TSR-CDF-13`, `TSR-GP-24`, `TSR-Rich-31`) are external mechanisms, in the private submodule `database/external/TSR-Family` (`update = none`: a clone leaves it empty).

### Changed

- The documentation site is built with [Zensical](https://zensical.org), the successor of Material for MkDocs
  (in maintenance mode, with end of life on 2027-05-05), from the same `mkdocs.yml`. The GitHub workflow builds it
  in strict mode on every pull request that changes it, with the versions of `requirements-docs.txt`, and
  publishes it from `main`. The figures are inlined with `pymdownx.snippets` in place of the macros plugin, which
  Zensical 0.0.59 left as text, and a missing figure fails the build.
- The documentation is organized anew. A home page, in the navigation, says what FLINT is. Quick Start builds and runs
  a first program that uses FLINT, fetched with CMake; the test suite moves to Installation (Verify the Build). The
  User Guide holds the Examples and Using FLINT in a CMake Project, and its page on the dedicated routines is
  Mechanism Routines. A Verification tab holds the comparisons with Cantera (Accuracy) and the timings
  (Performance). Pages moved: `examples/definition/` is `user/examples/`, `examples/verification/` is
  `verification/accuracy/`, and the section Using FLINT in a CMake Project of `getting-started/installation/` is
  `user/cmake/`.

### Fixed

- SemVerDeps 1.1.1: the version of a local checkout (`FETCHCONTENT_SOURCE_DIR_<NAME>`) is the newest `vX.Y.Z` tag
  merged into its HEAD. It was the nearest tag, so a pre-release such as `v2.2.0-rc1` after a release left the
  checkout without a version.
- The documentation no longer gives `./install.sh compile`, which `install.sh` refuses, a command-line converter,
  which FLINT does not have, or an installation by pip. The installation guide and the README give what Cantera
  needs to build: a C++ compiler, Python 3.10 and SCons 4.0 or newer, and the Boost headers, downloaded when the
  machine has none. The License page lists the licenses of Cantera, SUNDIALS, Boost, TecIO and BLAS/LAPACK, and the
  Acknowledgements no longer name projects that FLINT does not use.
- The Examples call `CEA_solve` and OSLO's `run_odesolver` with their arguments: `CEA_solve(T, rhoi, T_out, rhoi_out,
  [status])`, without the pressure that the example gave, and `run_odesolver` with the Jacobian `jac_native` and
  `IJAC_chem`.

## [2.0.0] - 2026-11-02

Two changes break the projects that use FLINT (**Breaking**): FLINT requires ORION 2, and it requires ORION and OSLO
by release, no longer as submodules.

### Added

- `cmake/SemVerDeps.cmake` and its function `semver_dependency`: a project requires its in-house libraries by a
  range of releases (`VERSION 2.1`: 2.1.0 or a later 2.x), and CMake fetches them at configure time, one copy of each
  per build tree. The first project of the tree that requires a library selects its release; the others check it,
  and the configure stops, naming both, when a requirement is not satisfied. The releases selected are kept in
  `deps.lock`, in the top-level source folder, for the next configures, which then need no network;
  `-DSEMVER_UPDATE=ALL` (or `=<name>`) selects the newest ones again. FLINT does not commit its `deps.lock`. With
  `SOURCE_DIR <folder>`, the release is checked out in that folder, out of the build tree, and kept from a build to
  the next: a checkout at the release is built as it is, local changes included, and one at another release is moved
  only if it is a detached HEAD without changes, otherwise the configure stops and leaves it alone. As for
  FetchContent, `FETCHCONTENT_FULLY_DISCONNECTED` and `FETCHCONTENT_UPDATES_DISCONNECTED` restrict the network.
- `--use-cantera` on a machine without Boost: the configure downloads the headers of Boost 1.86.0 into the build
  folder, which are all that Cantera needs of Boost (1.70 or newer) to build. It stopped, asking to install Boost.
- The static library target `FLINT` (alias `FLINT::FLINT`), next to the list of sources `FLINT_SRC`. It is
  compiled once per build tree, with the flags of the top-level project, and only for the targets that link it; it
  carries its dependencies (ORION, OSLO, BLAS/LAPACK, and Cantera and OpenMP when enabled) and its module folder.
- The options `USE_OPENMP` and `USE_MPI` of FLINT, both off, declared before ORION and OSLO are added. OSLO's own
  options, on by default, turned OpenMP and MPI on in the whole build tree. A project that adds FLINT sets them
  first, and FLINT's then do nothing.
- `install.sh build --update-deps`, which selects the newest releases of ORION and OSLO again. `install.sh` keeps
  TecIO and SUNDIALS in `build-deps/` (`-DORION_TECIO_DIR`, `-DOSLO_SUNDIALS_DIR`), so that a new build folder does
  not build them again.
- This changelog, `CONTRIBUTING.md`, templates for issues (question, bug report, feature request) and pull requests,
  and the page Semantic Versioning of the Developer Guide. The README, `CONTRIBUTING.md` and the About page say where
  to ask for help: the issue tracker.
- An API Reference in the User Guide: the procedures and module variables that a solver uses, module by module, with
  their arguments, units and return codes.
- An optional argument `status` of `CEA_solve`: 0 when the equilibrium iteration converged, 1 when it did not.

### Changed

- **Breaking.** ORION and OSLO are no longer submodules of FLINT, added from the folders `ORION_PATH` and
  `OSLO_PATH`: FLINT requires OSLO 1.1.0 or a later 1.x and ORION 2.1.0 or a later 2.x, which the configure checks
  out in `lib/OSLO` and `lib/ORION`, out of the build folder, so that a new build folder needs no network (see
  Added). The variables `ORION_PATH` and `OSLO_PATH` are removed;
  `-DFETCHCONTENT_SOURCE_DIR_ORION=<folder>` (and `_OSLO`) builds a local checkout instead, which is what
  `install.sh build --include-orion=<folder>` and `--include-oslo=<folder>` now pass. A project that adds ORION or
  OSLO itself, with `add_subdirectory`, and then FLINT, gets two targets of the same name and stops at configure: it
  requires them with `semver_dependency`, as FLINT does, before it makes any of them available (Installation, Using
  FLINT in a CMake project).
- **Breaking.** ORION 2 in place of ORION 1 (the submodule was at 1.7.0). ORION 2.0 removed
  `tec_read_points_multivars`, and FLINT reads its tables with `tec_read_structured_multiblock`: the same files, with
  the same values. A build tree that holds FLINT and a project that requires ORION 1 stops at configure. ORION 2.1 is
  the first release with `ORION_TECIO_DIR`, which `install.sh` and the GitHub workflow pass.
- The Cantera submodule (`lib/cantera`) is at the release v3.2.0. It was at a development commit of Cantera 3.3.0a1
  (ef09fb4, 20 commits after v3.2.0) that removes the legacy C library on which Cantera's Fortran interface is built.
  FLINT does not rebuild a Cantera already built in `lib/cantera`: clean it (`scons clean` in `lib/cantera`) to
  build v3.2.0.
- The test `test-thermo-real` is `thermo/thermo-real`, with its tables in `test/thermo/INPUT`: the area `thermo` of
  the test suite holds the real-fluid test, and the area and label `realfluid` are removed.
- The GitHub workflow runs on every pull request and on demand, no longer on every push to `main`: the commits of a
  branch are tested through its pull request. It configures twice: without TecIO, to select the releases of ORION
  and OSLO, then with TecIO, kept in a cache for each release of ORION.

### Removed

- `test-runiv`, the test of the universal gas constant added in 1.1.0.

### Fixed

- `CEA_solve` returns mass fractions in `rhoi_out` also when the iteration does not converge: those of the input
  state, with `T_out = T_in`. It returned the partial densities given, `rhoi_in`, with nothing to tell them from the
  mass fractions of a converged call (for instance for a state whose energy lies beyond the thermo tables).
  `test-CEA` checks both cases.
- A `CEA_solve` call that does not converge writes one `[WARNING] FLINT CEA_solve` line with the input temperature
  and density, to standard output and standard error. It printed two bare integers, the iteration limit and the
  point index (`50 1`), to standard output only, and only when the iteration limit was reached.
- Cantera is built with its own copies of fmt and yaml-cpp (`system_fmt=n system_yamlcpp=n`). It took the copies it
  found on the machine, also those of an active conda environment, which `libcantera.a` does not hold: every
  executable linked with Cantera failed with undefined `fmt::` and `YAML::` symbols.
- `cantera_fortran` is linked before `cantera`, which it calls, and both before the SUNDIALS libraries and the C++
  runtime that Cantera calls (the interface target `FLINT_Cantera`). GNU ld searches a static library only where it
  is on the command line, so in the former order the Cantera symbols of the Fortran interface were left undefined.
- Cantera builds in an active conda environment: scons runs without `CONDA_PREFIX`. With it, Cantera added the
  paths of the environment and ran its configure checks with the environment's `libstdc++`, older than that of the
  compiler, and they crashed.
- Cantera finds the SUNDIALS of OSLO in its `lib` or `lib64` folder. FLINT gave `lib64` on Linux, and on Ubuntu,
  where SUNDIALS is in `lib`, Cantera could not link it.
- Cantera is built with its legacy CLib (`clib_legacy=y`), on which its Fortran interface is built: the generated
  CLib, the default of Cantera 3.2, needs Doxygen.
- A Cantera build that failed or was interrupted no longer counts as built: the configure looks for the libraries
  and the Fortran module that FLINT uses (`libcantera.a`, `libcantera_fortran.a`, `cantera.mod`), not for
  `config.log`, which scons writes when it starts. The next builds skipped Cantera and failed on `cantera.mod`.
- The targets that use Cantera wait for its build (`cantera_world`), when the configure builds it: a parallel build
  could compile FLINT's sources before Cantera's Fortran modules existed.
- The README and the installation guide give the option of `install.sh` that selects the compilers as
  `--compilers=gnu` (or `intel`). They gave `--compiler`, which `install.sh` refuses, so the command of the Quick Start
  stopped at once. The README no longer advises installing Cantera apart: `--use-cantera` builds it from `lib/cantera`.
- Using the Library names the procedures as the code does: `read_realfluid_transport` (it gave
  `read_realgas_transport`), `chemistry_source(rhoi, T, wdot)` after `Assign_Mechanism` (it gave
  `Chemistry_Source(T, rhoi, wdot)`), `rhs_native(nz, time, Z, F)`, and `ph2pT()` before `pT2h`. The real-fluid
  `thermo.dat` of Native Format has 8 variables, with $(\partial\rho/\partial h)_p$ fourth (it listed 7, so every
  index from the fourth on was wrong), and its table `h_tab2D` is built by `ph2pT()`, not read from the file.

## [1.1.0] - 2026-10-09

### Added

- A CTest suite: every test has an area label (`thermo`, `realfluid`, `chemistry`, `equilibrium`, `batch`) and a
  tier label (`quick`, `long`), and runs in `test/<area>/` with its fixtures. `ctest -L quick` runs the subset that a
  GitHub workflow runs on every push to `main` and every pull request.
- The test drivers `test-contract`, `test-ranges`, `test-tables`, `test-falloff`, `test-orders`, `test-stoich`,
  `test-andersen` and `test-runiv`, each with its fixtures and, where it compares with Cantera, references written
  by Cantera.
- An optional last block of `chemistry-info.txt`, `Reaction orders`: explicit reaction orders, fractional or on
  species that are not reactants, which the general procedure applies to the Arrhenius-type reactions as Cantera
  does. Orders on falloff reactions are refused. A file without the block, which comes from an older table writer,
  gives a WARNING; without it the rates are those of 1.0.0, bit for bit.
- A contract of the compiled mechanism routines: for each mechanism name with a compiled routine, its species slots
  (name and elemental composition) and its counts of Arrhenius, Troe and Lindemann reactions, in the module
  `FLINT_Lib_Chemistry_contract`, generated by `utils/mechanism_contract.py` from
  `src/lib/Lib_ChemMech/mechanism_contract.json`. `Assign_Mechanism` checks the loaded species and tables against
  it, and stops with the expected and the loaded lists when they differ: an INPUT folder with the name of a compiled
  routine and another species order produced source terms on the wrong species, without a message.
  `mechanism_contract.py --check` verifies that the committed module and the contract match the sources.
- A strict mode of `Assign_Mechanism`, off by default: a mechanism name without a compiled routine stops the program
  instead of falling back to the general procedure. It is turned on by the module flag `FLINT_strict_mechanism` or
  by the environment variable `FLINT_STRICT_MECHANISM` (`1`, `true`, `yes` or `on`, in any letter case; another
  value is reported).

### Changed

- The universal gas constant `Runiv` (and `Rr` of the CEA data) is the exact SI value, 8314.46261815324 J/(kmol K),
  that Cantera uses and with which the tables of `database/` are made. It was 8314.51: every pressure computed from
  a density was 5.7e-6 (relative) higher.
- `read_chemistry` reads the mechanism name as the whole first line of `chemistry-info.txt`. A name with a blank, a
  comma or a slash was cut at the separator ('Aramco 2.0' was read as 'Aramco').
- The loaders refuse a table with fewer zones than its reactions, and a table whose temperature step is not 1 K (with
  an `[ERROR]` line and a nonzero return value); the rate, transport and diffusion tables of a folder must also cover
  the range of its thermo tables. Every refusal is printed on the error unit as well as on standard output. Tables
  on a 1 K step with one zone per reaction, as the table writers produce them, are read as before.
- The WARNING of `Assign_Mechanism` for a name without a compiled routine is printed on the error unit as well.
- The species of `database/WD` are in the slot order of the routine WD (CH4 O2 CO2 H2O CO); they were in alphabetical
  order (see Fixed).
- The INPUT folders of the tests are in `database/`.
- ORION 1.7.0 and a newer OSLO, as submodules.

### Fixed

- The hand-written mechanism routines (WD, JLR, singh, coronetti, global-H2) read the rate at T kelvin from tables
  that do not start at 1 K; they read the rate at T + T0 - 1 for a table that starts at T0. `comp_ch_tabT` keeps its
  interface. The tables of `database/` start at 1 K, or are read by generated routines, so their results do not
  change.
- The general procedure raises the concentrations of Arrhenius reactions to their real stoichiometric coefficients;
  it rounded them to integers (H2 + 0.5 O2 <=> H2O ran with [O2]^1, 0.25 O2 with [O2]^0). The Troe and Lindemann
  reactions already used the real coefficients.
- With `database/WD` in alphabetical order the routine WD took CO as the oxidizer and wrote the source of O2 into the
  column of CO.
- WD-Andersen computes step 3 with the Andersen law, kf [CO2] [H2O]^0.5 [O2]^-0.25 (it used kf [CO2]^1.25), so steps
  2 and 3 reach the equilibrium of CO + 0.5 O2 <=> CO2. A step with a species of nonzero order at zero concentration
  has a zero rate, Cantera's convention, and no negative power of zero is evaluated: it stopped the DEBUG builds.
- Falloff reactions give finite rates where the tables vanish (with no third body, log10(0) gave a NaN broadening
  factor), and a reaction with k_c <= 0 is irreversible.
- `rhs_native` and `jac_native` return their bail-out value also for a temperature outside the rate tables (they
  read below the first row) and for a NaN temperature, now tested on its bit pattern: with `-ffast-math`, `isnan`
  was folded to false and a NaN indexed the tables at `-huge`.
- `jac_native` zeroes the source and Jacobian blocks before it calls the mechanism routine, and the routines define
  their whole INTENT(OUT) arguments: with species loaded after the slots of a routine, undefined values entered the
  energy row.
- The analytical Jacobian of ONERA-7 accepts species loaded after its seven slots (a shape mismatch, which
  `-fcheck=all` stops).
- The test drivers are linked as Fortran programs with TecIO on: with ifx the C++ link dropped their main program.
- `test-equilCXX` stops at a state without equilibrium and writes a reference only when it is complete.

## [1.0.0] - 2026-09-02

First release: ideal-gas and real-fluid (pressure-enthalpy tables) thermodynamics, transport properties (viscosity,
thermal conductivity, diffusion), finite-rate chemical kinetics with compiled routines for the mechanisms of
`database/` and a general procedure for the others, equilibrium chemistry, and 0-D reactors, with an optional
Cantera backend.
