# Quick start

In this page you build a small program that loads a mechanism, then computes the properties of a gas mixture and its
chemical source terms. You need CMake 3.23 or newer, Fortran, C and C++ compilers, Git and an internet connection. You
don't need to install FLINT first.

## 1. Create the project

Make a folder with three files:

```text
quickstart/
├── CMakeLists.txt
├── cmake/SemVerDeps.cmake
└── main.f90
```

`SemVerDeps.cmake` is a small CMake module that downloads FLINT. Get it from FLINT's repository:

```bash
mkdir -p quickstart/cmake && cd quickstart
curl -fL -o cmake/SemVerDeps.cmake https://raw.githubusercontent.com/MarcoGrossi92/FLINT/v2.0.0/cmake/SemVerDeps.cmake
```

`CMakeLists.txt` downloads FLINT, builds the program and copies one of FLINT's mechanisms next to it. We use
Westbrook-Dryer (`WD`), a global scheme with five species: CH4, O2, CO2, H2O and CO.

```cmake
cmake_minimum_required(VERSION 3.23)
project(quickstart LANGUAGES Fortran)

# Download FLINT 2.0.0 or a later 2.x, together with ORION and OSLO
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/SemVerDeps.cmake)
semver_dependency(FLINT GIT_REPOSITORY https://github.com/MarcoGrossi92/FLINT.git VERSION 2.0
                  GIT_SUBMODULES "")
FetchContent_MakeAvailable(FLINT)

add_executable(quickstart main.f90)
target_link_libraries(quickstart PRIVATE FLINT)

# Copy the Westbrook-Dryer mechanism to INPUT/ in the build folder, where the program looks for it
file(COPY ${flint_SOURCE_DIR}/database/WD/ DESTINATION ${CMAKE_BINARY_DIR}/INPUT)
```

`main.f90` is the program:

```fortran
program quickstart
  use FLINT_Load_ThermoTransport, only: read_idealgas_thermo
  use FLINT_Load_Chemistry,       only: read_chemistry
  use FLINT_Lib_Thermodynamic,    only: ns, species_names, Ri_tab, f_cp, f_gamma, f_ss
  use FLINT_Lib_Chemistry_wdot,   only: Assign_Mechanism, chemistry_source
  implicit none
  character(len=64) :: mech_name
  real(8), allocatable :: Y(:), rhoi(:), wdot(:)
  real(8) :: p, T, R, rho
  integer :: i

  ! Load the species, their properties and the reactions
  if (read_idealgas_thermo('INPUT') /= 0) error stop 'cannot load the thermodynamic data'
  if (read_chemistry('INPUT', mech_name) /= 0) error stop 'cannot load the chemistry'
  call Assign_Mechanism(mech_name)            ! select the compiled routine of the mechanism

  ! 20% CH4 and 80% O2 by mass, at 1 atm and 1500 K. FLINT works with partial densities
  allocate(Y(ns), rhoi(ns), wdot(ns))
  Y = 0d0
  do i = 1, ns
    select case (trim(species_names(i)))
    case ('CH4'); Y(i) = 0.2d0
    case ('O2');  Y(i) = 0.8d0
    end select
  end do
  p = 101325d0
  T = 1500d0
  R = sum(Y*Ri_tab)                           ! gas constant of the mixture, J/(kg K)
  rho = p/(R*T)
  rhoi = rho*Y

  ! Properties of the mixture, then the chemical source terms
  print '(a,f10.2,a)', 'cp    = ', f_cp(rhoi, T, rho), ' J/(kg K)'
  print '(a,f10.4)',   'gamma = ', f_gamma(rhoi, p, rho, R)
  print '(a,f10.2,a)', 'c     = ', f_ss(rhoi, p, rho, R), ' m/s'
  call chemistry_source(rhoi, T, wdot)
  do i = 1, ns
    print '(a6,es12.4,a)', trim(species_names(i)), wdot(i), ' kg/(m3 s)'
  end do
end program quickstart
```

## 2. Build and run

```bash
cmake -S . -B build -DUSE_TECIO=OFF -DUSE_SUNDIALS=OFF
cmake --build build
cd build && ./quickstart
```

The first command takes a while, because it downloads FLINT, ORION and OSLO. The two options leave out TecIO and SUNDIALS,
which this program doesn't use. You should see:

```text
cp    =    2046.64 J/(kg K)
gamma =     1.1795
c     =     742.42 m/s
   CH4 -2.1476E+02 kg/(m3 s)
    O2 -6.4252E+02 kg/(m3 s)
   CO2  0.0000E+00 kg/(m3 s)
   H2O  4.8232E+02 kg/(m3 s)
    CO  3.7496E+02 kg/(m3 s)
```

Methane and oxygen are consumed, water and carbon monoxide are produced, and the source terms add up to zero.

## 3. How it works

The program does three things that every program using FLINT does:

1. It loads the data. `read_idealgas_thermo` reads the species and their properties, `read_chemistry` reads the reactions
   and returns the name of the mechanism.
2. It chooses how to compute the reaction rates. `Assign_Mechanism` looks for a compiled routine with that name. If there
   is none, FLINT uses its general procedure, which works for any mechanism.
3. It calls the functions with the partial densities `rhoi`, in kg/m³, and the temperature or the pressure.

## Try another mechanism

Replace `WD` in `CMakeLists.txt` with `ZK` or [another mechanism of the database](../user/database.md), and choose species
of that mechanism in `main.f90`.

## Where to go next

- [Using the library](../user/using.md) shows how to use each part of FLINT in a solver.
- [Examples](../user/examples.md) has two more programs: a reactor and an equilibrium calculation.
- [From a YAML mechanism](../user/input/yaml.md) explains how to use your own mechanism.
