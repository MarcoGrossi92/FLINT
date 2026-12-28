# Installation

## What you need

- CMake 3.23 or newer
- Git, and an internet connection the first time you configure
- A Fortran compiler (`gfortran`, `ifx` or `ifort`), and the C and C++ compilers that go with it
- BLAS and LAPACK

To build Cantera as well, which is optional, you also need Python 3.10 or newer and SCons 4.0 or newer.

FLINT is built on two libraries by the same author: [ORION](https://github.com/MarcoGrossi92/ORION), which reads the
tables, and [OSLO](https://github.com/MarcoGrossi92/OSLO), which provides the ODE solvers. CMake downloads both.

## Build FLINT

=== "With the script"

    ```bash
    git clone https://github.com/MarcoGrossi92/FLINT.git
    cd FLINT
    ./install.sh build --compilers=gnu
    ```

=== "With CMake"

    ```bash
    git clone https://github.com/MarcoGrossi92/FLINT.git
    cd FLINT
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_COMPILER=gfortran \
          -DUSE_SUNDIALS=OFF -DUSE_TECIO=OFF
    cmake --build build --parallel
    ```

You get the library, `build/libFLINT.a`, and the test programs, in `bin/test/`.

`install.sh build` always starts from an empty build folder. If you have only edited some sources, `cmake --build build`
is faster.

## Check that it works

```bash
ctest --test-dir build -L quick
```

This takes about 30 seconds. To run every test, use `ctest --test-dir build -j8`. The tests compare FLINT with results
of Cantera stored in the repository, so you don't need Cantera to run them. [Testing](../development/testing.md) has
more about them.

## Install it for other projects {#install-the-package}

```bash
cmake --install build --prefix /path/to/flint
```

You can also build and install in one step, by adding `--prefix=/path/to/flint` to `./install.sh build`. A CMake project
can then find FLINT with `find_package(FLINT CONFIG REQUIRED)`: see [FLINT in a CMake project](../user/cmake.md#as-an-installed-package).

To check the installed copy, build the example project against it:

```bash
cmake -S examples/find_package -B build-example -DCMAKE_PREFIX_PATH=/path/to/flint
cmake --build build-example
ctest --test-dir build-example --output-on-failure
```

## Build options

| `install.sh build` | CMake | Effect |
|---|---|---|
| `--compilers=gnu` or `intel` | `CMAKE_Fortran_COMPILER`, `CMAKE_C_COMPILER`, `CMAKE_CXX_COMPILER` | Choose the compilers: gfortran, gcc and g++, or ifx, icx and icpx |
| `--use-sundials` | `-DUSE_SUNDIALS=ON` | Add the CVODE integrator, through OSLO |
| `--use-tecio` | `-DUSE_TECIO=ON` | Read binary Tecplot tables (`.szplt`), through ORION |
| `--use-cantera` | `-DUSE_CANTERA=ON` | Add the Cantera interface. This also turns SUNDIALS on |
| `--prefix=<path>` | `cmake --install build --prefix <path>` | Install FLINT after the build |
| `--include-orion=<path>` | `-DFETCHCONTENT_SOURCE_DIR_ORION=<path>` | Use your own copy of ORION |
| `--include-oslo=<path>` | `-DFETCHCONTENT_SOURCE_DIR_OSLO=<path>` | Use your own copy of OSLO |
| `--update-deps` | `-DSEMVER_UPDATE=ALL` | Look for newer releases of ORION and OSLO |
| | `-DBUILD_TESTING=OFF` | Leave out the test programs |

The script leaves SUNDIALS and TecIO out unless you ask for them. With CMake it is the opposite: they are on by default, and
you turn them off with `-DUSE_SUNDIALS=OFF` and `-DUSE_TECIO=OFF`.

Add `-v` before `build` to see what the script does: `./install.sh -v build`.

## Cantera

FLINT doesn't need Cantera to run. The interface is there to compare results.

With `--use-cantera`, the first build also compiles Cantera 3.2.0 from the submodule `lib/cantera`. If your machine doesn't
have the Boost headers (1.70 or newer), they are downloaded. Later builds reuse the compiled Cantera. To compile it again,
delete `lib/cantera/build`.

If the build of Cantera fails, look at the last SCons messages in the build log and at `lib/cantera/config.log`.

!!! note "An error about LAPACK"
    A Cantera compiled by an older version of FLINT may need the LAPACK of your system. If CMake can't find it, either
    delete `lib/cantera/build`, or give the paths with `-DCANTERA_LAPACK_LIBRARY=<path>` and
    `-DCANTERA_BLAS_LIBRARY=<path>`.

## ORION and OSLO

The first time you configure, CMake picks the newest compatible releases of ORION and OSLO and puts them in `lib/`. It also
writes the versions to `deps.lock`, so later builds use the same ones and don't need the network. To move to newer
releases, use `--update-deps`.

You can edit the sources in `lib/ORION` and `lib/OSLO`: FLINT builds them as they are. If an update would overwrite your
changes, CMake stops and tells you what to do.

To work without the network once everything is downloaded, configure with `-DFETCHCONTENT_FULLY_DISCONNECTED=ON`.

TecIO and SUNDIALS are compiled again in every new build folder. To compile them once and keep them, give a folder with
`-DORION_TECIO_DIR=<folder>` and `-DOSLO_SUNDIALS_DIR=<folder>`. `install.sh` already does this, in `build-deps/`.

[Versioning](../development/versioning.md) explains which releases count as compatible.
