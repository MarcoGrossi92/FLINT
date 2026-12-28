# Code structure

## The folders

| Folder | What is in it |
|---|---|
| `src/lib/` | the library |
| `src/lib/Lib_ChemMech/` | the compiled routines, one file per mechanism or family |
| `src/test/` | the test programs |
| `test/` | the data of the tests, and their outputs |
| `database/` | the mechanisms: the Cantera file of each one, and for some also the tables |
| `utils/` | Python scripts: `yaml2flint.py` and the mechanism contract |
| `cmake/` | compiler flags, dependencies, installed package |
| `examples/find_package/` | a small project that uses an installed FLINT |
| `docs/` | these pages; `docs/homepage/` has the script and the data behind the figures of the home page |
| `lib/` | ORION, OSLO and Cantera, once CMake or Git has fetched them |
| `bin/` | compiled programs |

## The library

The modules are in three layers. Each uses only those above it.

**Data.** `Lib_ThermoTransport.f90` holds the property tables and computes the properties of a mixture.
`Lib_Chemistry_data.f90` holds the reactions and their tables. `Load_ThermoTransport.f90` and `Load_Chemistry.f90` fill them from the input
files. After loading, the tables don't change, so any number of threads can read them.

**Rates.** `Lib_Chemistry_falloff.f90` computes the rate constants that depend on pressure. The source terms come from a routine
in `Lib_ChemMech/` or from the general procedure in `Lib_Chemistry_wdot.f90`, which works for any mechanism.
`Assign_Mechanism`, in the same file, points `chemistry_source` to one or the other, after `Lib_Chemistry_contract.f90` has
[checked the data](mechanism_contract.md).

**Problems.** `Lib_Chemistry_rhs.f90` has the equations of the constant-volume reactor. The files `Lib_CEA_*.f90` are the
equilibrium solver. It uses the thermo tables and the composition of the species, and doesn't need the reactions.

Two modules stand apart: `Lib_PyrolysisGas.f90`, which works alone, and `Load_Cantera.f90`, compiled only with `USE_CANTERA`.

`external/` holds the hook for [external mechanisms](../user/database.md#external-mechanisms), which are compiled into FLINT
without being part of it.

## The mechanisms

`database/` has one folder per mechanism, with its Cantera file and, for some, the
[input files](../user/input/native.md) made from it. Most routines in `Lib_ChemMech/` were generated from the Cantera file. A few were
written by hand and have [rate laws of their own](../user/chemistry_routines.md#rate-laws-coded-in-the-routines).

## The dependencies

CMake fetches a release of [ORION](https://github.com/MarcoGrossi92/ORION) (reading files) and one of
[OSLO](https://github.com/MarcoGrossi92/OSLO) (ODE solvers) into `lib/` when it configures the build. Which release, and how
to use your own copy, is explained in [Versions and releases](versioning.md#how-flint-requires-its-libraries).

Cantera is optional. It is a Git submodule in `lib/cantera`.

## The home page

The text of the documentation's home page is in `docs/index.md`, its style in `docs/stylesheets/home.css` and its figures in
`docs/javascripts/home.js`. The numbers in the figures are not typed by hand: `docs/homepage/update_data.py` writes them to
`home-data.json` from the tables, the tests and the timings of the repository.
