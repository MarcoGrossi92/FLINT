# How yaml2flint works

`utils/yaml2flint.py` turns a Cantera file into the input files of FLINT, a compiled routine and its analytical Jacobian. To
use it, read [From a YAML mechanism](../user/input/yaml.md). This page is about what it writes and how it is organised, in case you
want to change it.

## The code

`utils/yaml2flint.py` only reads the command line. The work is done in the package `utils/yaml2flint_lib`:

| File | What it does |
|---|---|
| `mechanism.py` | reads the YAML file with Cantera, and sorts the reactions into the types that FLINT knows |
| `tables.py` | writes the input files |
| `routine.py`, `jacobian.py`, `fortran.py` | write the Fortran source |
| `install.py` | puts the routine and its [contract record](mechanism_contract.md) where CMake finds them |

Another script, `utils/mechanism_contract.py`, runs at every CMake configure to hook the routines it finds. It doesn't need
Cantera.

## The generated routine

A generated file has one subroutine for the source terms and, with `--jacobian`, another for their derivatives:

```fortran
subroutine <mech>(roi, temp, omegadot)
  real(8), intent(inout) :: roi(ns)       ! partial densities, kg/m^3
  real(8), intent(in)    :: temp          ! temperature, K
  real(8), intent(out)   :: omegadot(ns)  ! source terms, kg/(m^3 s)
end subroutine

subroutine <mech>_jac(roi, temp, dwdr, dwdT)
  real(8), intent(in)  :: roi(ns), temp
  real(8), intent(out) :: dwdr(ns, ns)    ! d omegadot_i / d roi_j, 1/s
  real(8), intent(out) :: dwdT(ns)        ! d omegadot_i / d temp, kg/(m^3 s K)
end subroutine
```

The stoichiometry, the orders and the third bodies are written into the source. The rate constants are not: the routine reads
them from the tables, with FLINT's own functions. So you can change the values of a rate by loading other tables, but not
the reactions.

The Jacobian is exact for every type of reaction. With more than 200 reactions it is split into several subroutines,
otherwise compilers take too long.

Species loaded after those of the mechanism are inert, and their source terms are zero.

## After a change

The test `chemistry/yaml2flint` compares the generated routine, its Jacobian and the general procedure with Cantera. Its
files come from the script itself, so write them again after you change it:

```bash
python3 test/chemistry/yaml2flint/make_yaml2flint.py
```

## History

The first version, `YTF.py`, was written by [Marco Fabiani](https://github.com/marcofabiani).
[Marco Grossi](https://github.com/MarcoGrossi92) reworked it for FLINT. Its aim is close to that of
[KinetiX](https://github.com/bogdandanciu/KinetiX).
