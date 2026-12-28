# FLINT — Fortran Library for INtegrated Thermochemistry

FLINT gives a Fortran flow solver the thermochemistry it needs: gas properties, chemical source terms and chemical
equilibrium. Your solver calls it through one interface, and doesn't need to know which mechanism is behind it.

**[Documentation](https://marcogrossi92.github.io/FLINT/)** ·
[Quick start](https://marcogrossi92.github.io/FLINT/getting-started/quick-start/) ·
[API reference](https://marcogrossi92.github.io/FLINT/user/api/) ·
[Comparison with Cantera](https://marcogrossi92.github.io/FLINT/verification/)

## What it does

- Properties of ideal-gas mixtures: specific heats, enthalpy, entropy, speed of sound, viscosity, conductivity, diffusion
- Finite-rate kinetics, with Arrhenius, three-body, falloff, PLOG and Chebyshev reactions
- Chemical equilibrium at constant energy and volume, with the algorithm of NASA CEA

Many mechanisms come with FLINT. If you have another one as a Cantera YAML file,
[`utils/yaml2flint.py`](https://marcogrossi92.github.io/FLINT/user/input/yaml/) turns it into input files, a compiled routine and its
analytical Jacobian.

Cantera is not needed to run FLINT. You can build FLINT with it to compare the two.

## An example

```fortran
program first
  use FLINT_Lib_Thermodynamic
  use FLINT_Load_ThermoTransport
  use FLINT_Load_Chemistry
  use FLINT_Lib_Chemistry_wdot
  implicit none
  character(len=64)    :: mech_name
  real(8), allocatable :: rhoi(:), wdot(:)
  integer :: err

  err = read_idealgas_thermo('database/WD')
  if (err /= 0) stop 'thermo'
  err = read_chemistry('database/WD', mech_name)
  if (err /= 0) stop 'chemistry'
  call Assign_Mechanism(mech_name)

  allocate(rhoi(ns), wdot(ns))
  rhoi = [0.05d0, 0.2d0, 1d-20, 1d-20, 1d-20]   ! CH4, O2, CO2, H2O, CO in kg/m3
  call chemistry_source(rhoi, 1500d0, wdot)     ! kg/(m3 s)
  print *, wdot
end program first
```

## Build it

You need CMake 3.23 or newer, Git, a Fortran compiler (GNU or Intel) with its C and C++ compilers, BLAS and LAPACK.

```bash
git clone https://github.com/MarcoGrossi92/FLINT.git
cd FLINT
./install.sh build --compilers=gnu
ctest --test-dir build -L quick
```

The first build downloads two libraries by the same author, ORION and OSLO.

To use FLINT from another CMake project, install it by adding `--prefix=/path/to/flint` to the build command. Then:

```cmake
find_package(FLINT CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE FLINT::FLINT)
```

`examples/find_package/` is a complete project of this kind.
[Installation](https://marcogrossi92.github.io/FLINT/getting-started/installation/) has all the options, including the build with
Cantera.

## Help and contributions

If you have a question or found a bug, open an [issue](https://github.com/MarcoGrossi92/FLINT/issues). To send a change, read
[CONTRIBUTING.md](CONTRIBUTING.md). What is new in each release is in [CHANGELOG.md](CHANGELOG.md).

## License

GNU General Public License v3.0: see [LICENSE.txt](LICENSE.txt). The equilibrium solver comes from
[NASA CEA](https://github.com/nasa/cea).
