# Input files

FLINT doesn't compute properties and rates from polynomials and Arrhenius parameters while it runs. It reads them from
tables with one row per kelvin, which is faster. All the tables of a mechanism are in one folder, usually called `INPUT`.

You rarely write these files by hand:

- For a mechanism of the [database](../database.md), copy its folder.
- For your own mechanism, [convert its YAML file](yaml.md) with `yaml2flint`.

The folder of an ideal-gas mechanism contains:

| File | Content | When you need it |
|---|---|---|
| `phase.txt` | Names and molecular weights of the species | Always |
| `thermo.dat` | Specific heat, enthalpy and entropy | Always |
| `composition.txt` | Elements in each species | For equilibrium |
| `transport.dat` | Viscosity and thermal conductivity | For viscous flows |
| `diffusion.dat` | Binary diffusion coefficients | For multicomponent diffusion |
| `chemistry-info.txt` | Name of the mechanism, species and reactions | For finite-rate chemistry |
| `chemistry-*.dat` | Rate constants, one file per type of reaction | For finite-rate chemistry |

A real fluid needs only `phase.txt`, `thermo.dat` and, if you want viscosity and conductivity, `transport.dat`.

[Native format](native.md) describes each file in detail.
