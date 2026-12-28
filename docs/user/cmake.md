# FLINT in a CMake project

There are two ways to use FLINT in your project:

- [Build it with your solver](#in-the-build-tree). CMake downloads FLINT and compiles it with your own flags, so the
  compiler can optimize across the two. This is the best choice for a flow solver.
- [Install it once](#as-an-installed-package) and let each project find it. This is simpler if you have several small
  programs.

## Build it with your solver {#in-the-build-tree}

Copy `cmake/SemVerDeps.cmake` from FLINT's repository into your project, then add:

```cmake
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/SemVerDeps.cmake)
semver_dependency(FLINT GIT_REPOSITORY https://github.com/MarcoGrossi92/FLINT.git VERSION 2.0
                  GIT_SUBMODULES "")
FetchContent_MakeAvailable(FLINT)

target_link_libraries(your_target PUBLIC FLINT)
```

`VERSION 2.0` accepts FLINT 2.0.0 and any later 2.x. The empty `GIT_SUBMODULES` avoids downloading Cantera; if you turn
`USE_CANTERA` on, FLINT gets it by itself.

Set your compiler flags and FLINT's options (`USE_OPENMP`, `USE_MPI`, `USE_CANTERA`) before these lines. FLINT is compiled
with the same flags as your code. If your project adds OSLO before FLINT, always set `USE_OPENMP` and `USE_MPI`, because
OSLO turns both on by default.

!!! note "Several projects in one build"
    If your solver and another library both need FLINT, ORION or OSLO, they share one copy. The first project that asks
    for a library chooses its version, so the top-level project should list all of its libraries before making any of them
    available. If two projects need incompatible versions, CMake stops and names both.

### Compile the sources in your own target

Instead of linking the library, you can add FLINT's source files to one of your targets:

```cmake
add_library(your_lib ${your_sources} ${FLINT_SRC})
link_FLINT_dependencies(your_lib)
```

`FLINT_SRC` is defined only in the folder that adds FLINT, so this works for one project per build. You also have to pass
FLINT's `CANTERA` definition and OpenMP flag to your target yourself. Don't mix the two methods in the same build, because
FLINT would be compiled twice.

### Optimizing across files with Intel compilers

FLINT's property functions are small and called very often, so inlining them into your solver makes a difference. With the
Intel compilers, use `-ipo` for both compiling and linking, and set `CMAKE_AR` and `CMAKE_RANLIB` to `llvm-ar` and
`llvm-ranlib`. Do this before you add FLINT. If FLINT is compiled without `-ipo`, the solver still works but runs slower,
and you get no warning.

## Install it once {#as-an-installed-package}

First [install FLINT](../getting-started/installation.md#install-the-package). Then, in your project:

```cmake
find_package(FLINT 2.1 CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE FLINT::FLINT)
```

and tell CMake where FLINT is:

```bash
cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/flint
```

`FLINT::FLINT` brings everything FLINT needs, including ORION and OSLO. The folder `examples/find_package/` in the
repository is a complete project of this kind.

A few things to know:

- Use the same Fortran compiler that built FLINT. Fortran module files don't work across compilers, and CMake stops if they
  differ. A different version of the same compiler may also fail.
- The mechanism tables (`database/`) are not installed. Your program reads them from the folder you give it.
- If your project also builds its own ORION or OSLO, use the first method. A program can't link two copies.
- You can move the installed folder on the same machine. On another machine, BLAS and LAPACK must be in the same place.
- To find out how FLINT was built, check `FLINT_USE_SUNDIALS`, `FLINT_USE_TECIO`, `FLINT_USE_CANTERA`, `FLINT_USE_OPENMP`,
  `FLINT_USE_MPI`, `FLINT_ORION_VERSION` and `FLINT_OSLO_VERSION`.
