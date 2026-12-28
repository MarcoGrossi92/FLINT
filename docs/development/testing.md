# Testing

The tests are small Fortran programs that check FLINT against stored results, most of them from Cantera. You don't need
Cantera to run them. They are compiled with the library, and CTest runs them.

## Running the test suite

From the build folder:

```bash
ctest -L quick                # the quick tests, about 30 s
ctest -j8                     # all of them
ctest -L chemistry            # one area
ctest -R batch/ZK -V          # one test, with its output
```

Run the quick ones before every pull request; GitHub runs them too. Run them all after a change to the loaders, the
thermodynamics or the kinetics.

Some tests are skipped or disabled depending on your build:

- Without TecIO, those that read binary tables: Troyes, TSR-GP-24 and TSR-Rich-31.
- Without the private submodule `database/external/TSR-Family`, those of the TSR mechanisms.

## What is tested

A test is called `<area>/<name>`. Its source is `src/test/<area>/test-<name>.f90` and its data are in `test/<area>/`. The comment at the
top of each source file says exactly what it checks.

| Test | What it checks |
|---|---|
| **thermo** | |
| `thermo-real` | real-fluid tables, also at their edges and outside, and the enthalpy from pressure and temperature |
| `cons2prim` | the conversion between conservative and primitive variables, both ways |
| `pyrolysis-gas` | pyrolysis tables: values, and the refusal of wrong files |
| **chemistry** | |
| `tables` | row T of a table is the value at T kelvin, wherever the table starts |
| `ranges` | tables on different temperature ranges are accepted or refused as they should be |
| `rhs-range` | the reactor equations outside the tables |
| `rhs-clip` | the reactor equations with slightly negative densities |
| `smooth` | the smooth interpolation of the rate tables |
| `contract` | the [mechanism contract](mechanism_contract.md) |
| `inert` | additional species stay inert |
| `falloff`, `plog` | falloff rates where the tables vanish; PLOG rates |
| `ytf`, `yaml2flint` | routines and Jacobians made by yaml2flint, for every type of reaction |
| `general-sparse` | the general procedure against a simpler version of itself |
| `orders`, `orders-warn` | reaction orders, and the warning when they are missing |
| `stoich` | fractional stoichiometric coefficients |
| `andersen` | the routine `WD-Andersen` |
| **equilibrium** | |
| `CEA` | equilibrium states of four mechanisms |
| `nozzle` | a rocket nozzle, in equilibrium and frozen |
| **batch** | |
| one per mechanism | ignition in a constant-volume reactor |
| `ZK-smooth` | the same for ZK, with smooth tables |
| **package** | |
| `find_package` | an installed FLINT, used by a separate project |

All are quick except nine: the batch tests of Ecker, Cross, Smooke, CORIA, TSR-CDF-13, ZK, TSR-Rich-31 and GRI-3.0, and
`ZK-smooth`. They take 10–20 s each.

Two more programs, `test-thermo-ideal` and `test-wdot`, compare FLINT with Cantera in a build that has it. They give no verdict,
so CTest doesn't run them.

### The batch tests

`test/batch/cases.txt` has one line for each case: mechanism, Cantera file, end time and initial state. For each one the test runs
the compiled routine and the general procedure with tolerances of 1e-7, and compares them with Cantera:

| Quantity | Allowed difference |
|---|---|
| final temperature | 5e-4, relative |
| time of half the temperature rise | 2e-3, relative |
| temperature along the run, on average | 1e-3 of the temperature rise |
| compiled routine and general procedure, at any time | 1e-5 of the temperature rise |

If the mechanism has an analytical Jacobian, the test also compares it with finite differences, and runs the reactor with it.

The tables of GRI-3.0 are not in the repository. `cases.txt` says how to make them.

### Testing an installed FLINT

You can also build the tests against an installed FLINT, without its source tree in between:

```bash
cmake -S src/test -B build-installed -DCMAKE_PREFIX_PATH=/path/to/flint
cmake --build build-installed -j8
ctest --test-dir build-installed -j8
```

## Adding a test

1. Write `src/test/<area>/test-<name>.f90`. Every program in that folder is compiled. It runs in `test/<area>/`, so the
   database is at `../../database/`.
2. Compare with a reference, with a clear tolerance. End with `stop 1` if it fails.
3. Register it in `src/test/CMakeLists.txt`:

    ```cmake
    flint_add_test(<area> <name> quick test-<name>)
    ```

4. Commit its data together with the script that makes them, and list the files it writes in `test/.gitignore`. If two tests
   write the same file, give them a common `RESOURCE_LOCK`.

Keep a test on one subject, and fast. Use `long` in place of `quick` if it takes more than a few seconds.

## Adding a mechanism

1. Put the Cantera file and the input files in `database/<Mechanism>/`.
2. Generate the routine:

    ```bash
    python3 utils/yaml2flint.py <Mechanism>.yaml --no-input --source src/lib/Lib_ChemMech/<Mechanism>.f90
    ```

3. Hook it in `Lib_Chemistry_wdot.f90`, and [add its contract record](mechanism_contract.md#adding-a-record).
4. Add a line to `test/batch/cases.txt`. The test `batch/<Mechanism>` then exists, as a long one unless you add it to
   `BATCH_QUICK` in `src/test/CMakeLists.txt`.
5. Write its reference with Cantera, as described below, and commit it.

A mechanism that you don't want in FLINT itself can stay
[outside the repository](../user/database.md#external-mechanisms).

## Working with Cantera

You need Cantera to write new references and to redraw the figures. Make a second build with it, so that the first stays as it
is. Cantera needs SUNDIALS, which OSLO builds:

```bash
cmake -S . -B build-cantera -DUSE_CANTERA=ON -DUSE_SUNDIALS=ON -DUSE_TECIO=ON -DUSE_MPI=OFF -DUSE_OPENMP=OFF \
      -DFLINT_TEST_BINDIR=$PWD/bin/test-cantera
cmake --build build-cantera -j8
```

### Writing the references

The references are stored in the repository. Write them again only if you change a case, a mechanism or the version of Cantera:

```bash
cmake --build build-cantera --target batch-reference          # every batch case
cmake --build build-cantera --target equilibrium-reference
```

For only some of the batch cases, run this from `test/batch`:

```bash
../../bin/test-cantera/test-batchCXX --reference ZK Gerlinger
```

The references use very tight tolerances (1e-10 relative, 1e-15 absolute). With an absolute tolerance of 1e-7 Cantera loses
the radicals that start at zero, and Gerlinger doesn't ignite.

### Redrawing the figures

The figures of [Accuracy and performance](../verification/index.md) come from these programs:

```bash
cd test/batch
../../bin/test-cantera/test-batchCXX verification                             # Cantera
../../bin/test-cantera/test-batchF verification --solver=cvode --atol=1e-12   # FLINT
python3 batch-verification.py

cd ../equilibrium
../../bin/test-cantera/test-CEA
../../bin/test-cantera/test-nozzle
python3 eq-verification.py
```

The two scripts write the figures in `docs/verification/images/` and print the errors of the accuracy table.

### Timings

The [timings](../verification/performance.md) come from the same programs, run from `test/batch`:

```bash
../../bin/test-cantera/test-batchCXX performance --calls=100                          # Cantera
../../bin/test-cantera/test-batchF performance --solver=cvode --calls=100             # FLINT
../../bin/test-cantera/test-batchF performance --solver=cvode --calls=100 --smooth    # FLINT with smooth tables
python3 batch-performance.py                                                          # the figure
```

`--calls` is the number of calls into which a run is split, 1 by default. `--rtol` sets the relative tolerance. Each program writes its
times to `comp-batch-<series>.dat`. A time is left out if one of its runs fails.

To compare several machines, give the script one folder for each, `batch-performance.py LABEL=DIR ...`. Each may have a subfolder
per round. `--row TITLE=SUBDIR` adds a row of panels.

The analytical Jacobian is timed only if the solver uses it. These are `H-radau5`, `H-rodas`, `H-sdirk4`, and `cvode` with an OSLO
newer than 1.1.2.

For the same compiler flags in both libraries, build Cantera with `scons build optimize_flags="-O3 -march=native"`, set
`export CFLAGS=-march=native` for SUNDIALS, and configure FLINT with all of these:

```bash
-DCMAKE_Fortran_FLAGS="-fno-underscoring -march=native -cpp -ffree-line-length-none"
-DCMAKE_Fortran_FLAGS_RELEASE="-O3" -DCMAKE_Fortran_FLAGS_TESTING="-O2" -DCMAKE_Fortran_FLAGS_DEBUG="-g"
-DCMAKE_CXX_FLAGS="-march=native" -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG"
```

Give all three build types. If one is missing, CMake adds FLINT's own flags.

## On GitHub

The workflow `tests.yml` builds FLINT on Ubuntu with gfortran and TecIO, without Cantera and SUNDIALS, and runs the quick tests on
every pull request. It skips changes that touch only the documentation. You can start it by hand on other tests from
**Actions > Tests > Run workflow**, with `batch` for an area or `.` for all of them.
