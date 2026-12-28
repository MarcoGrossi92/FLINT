# Native format

You need this page if you write input files with your own tools, or if you want to know what is inside the ones you have. If
you only want to run a Cantera mechanism, [yaml2flint](yaml.md) writes all these files for you.

FLINT reads tables, not polynomials or Arrhenius parameters. A folder with the files of one mechanism is all it needs.

## The files

For an ideal-gas mixture:

| File | Content | When you need it |
|---|---|---|
| [`phase.txt`](#phasetxt) | species and molecular weights | always |
| [`thermo.dat`](#thermodat) | specific heat, enthalpy and entropy of each species | always |
| [`composition.txt`](#compositiontxt) | atoms in each species | equilibrium |
| [`transport.dat`](#transportdat) | viscosity and conductivity of each species | viscous flow |
| [`diffusion.dat`](#diffusiondat) | binary diffusion coefficients | species diffusion with `co_DS` |
| [`chemistry-info.txt`](#chemistry-infotxt) | reactions: type, stoichiometry, third bodies, orders | kinetics |
| [`chemistry-Arrhenius.dat`](#chemistry-arrheniusdat) | rate constants that depend on temperature only | kinetics |
| [`chemistry-Troe.dat`, `-Lindemann.dat`, `-SRI.dat`](#falloff-tables) | falloff reactions | if the mechanism has them |
| [`chemistry-Plog.dat`](#chemistry-plogdat) | PLOG reactions | if the mechanism has them |
| [`chemistry-Chebyshev.dat`](#chemistry-chebyshevdat) | Chebyshev reactions | if the mechanism has them |

A real fluid has [three files of its own](#real-fluid-files), and pyrolysis gases have [one](#pyrolysisdat).

The `.txt` files and the PLOG, Chebyshev and pyrolysis tables are plain text. The other tables are Tecplot files: either
ASCII (`.dat`) or binary (`.szplt`), which needs FLINT built with TecIO. The database has examples of all the common ones. A
good one to open is `database/WD`, the smallest.

Units are SI with the kilomole: K, Pa, J/kg, kg/kmol, and kmol, m³ and s for the rate constants.

## The temperature grid

This rule holds for every table with a temperature axis. **There is one row per kelvin**, and row `T` holds the value at `T`
kelvin. A table may start at any temperature, but it can't skip or repeat a row, and each temperature must be an integer to
within 1e-8 K.

The tables of a folder must also fit together:

- `transport.dat` and `diffusion.dat` end at the last temperature of `thermo.dat`, and start at its first one or below.
- All the rate tables have the same first and last temperature, and cover at least the range of `thermo.dat`.

FLINT checks all this when it loads the files. If a table breaks the rule, the loader prints an `[ERROR]` line and returns
[an error code](../api.md#loading-data).

The easiest way to respect these rules is to write every table on the same range.

## phase.txt

A header line, then one line per species with its name and molecular weight in kg/kmol:

```text
ideal-gas phase
CH4 16.043000
O2 31.998000
CO2 44.009000
H2O 18.015000
CO 28.010000
```

The order of the species here is the order everywhere else: in the other files, and in the arrays of your program.

## composition.txt

The number of elements, their names, and then one row per species with the number of atoms of each element. This is the file
of the five species above:

```text
3
C
H
O

composition
1 4 0
0 0 2
1 0 2
0 2 1
1 0 1
```

Without this file everything works except the equilibrium solver.

## thermo.dat

One zone per species, in the order of `phase.txt`:

```text
TITLE = "Mass Thermodynamic Properties"
VARIABLES = "Temperature", "Cp", "Enthalpy", "Entropy", "dCp"
ZONE T="H2"
I=15000, F=POINT
1.0 13654.381351 -4093931.342254 -13115.572143 0.000000
2.0 13654.381351 -4080276.960903 -3651.076207 0.000000
...
```

| Column | Content | Unit |
|---|---|---|
| `Temperature` | | K |
| `Cp` | specific heat at constant pressure | J/(kg·K) |
| `Enthalpy` | specific enthalpy, with the enthalpy of formation | J/kg |
| `Entropy` | specific entropy at 1 atm | J/(kg·K) |
| `dCp` | derivative of `Cp` with respect to temperature | J/(kg·K²) |

FLINT reads the zones by position, not by title. If there are fewer zones than species, it refuses the file and tells you
which species are missing.

The polynomials of a species are valid on a limited range, for example 200–3500 K or 200–6000 K. Outside it, yaml2flint holds the
specific heat at its last value and continues the enthalpy and the entropy to match.

## transport.dat

The same layout as `thermo.dat`, with two properties:

```text
TITLE = "Transport Properties"
VARIABLES = "Temperature", "Viscosity", "Conductivity"
```

The viscosity is in Pa·s and the thermal conductivity in W/(m·K).

## diffusion.dat

One zone per pair of species, with the binary diffusion coefficient in m²/s:

```text
TITLE = "Binary Diffusion Coefficients (Pref=101325.000000 Pa)"
VARIABLES = "Temperature", "Dij"
ZONE T="H2-H"
I=15000, F=POINT
...
```

The pairs follow the order of `phase.txt`: (1,2), (1,3), …, (1,n), (2,3), and so on, for n(n−1)/2 zones in all.

`Pref` in the title is the pressure of the coefficients. FLINT scales them to the local pressure, as they go like 1/p.
Without `Pref` it assumes 101325 Pa.

## chemistry-info.txt

This file lists the reactions. It has a header and three blocks:

```text
CORIA-CNRS
N.ro species = 17
N.ro reactions = 44

General loop info. They are not used if the mechanism is explicitly defined

Reaction type
1 Arrhenius
...
5 three-body-Arrhenius
6 Arrhenius
7 falloff-Troe
...

Reaction definition
1 H2 1.0 0.0 0.0
1 H 0.0 1.0 0.0
...

Reaction orders
0
```

The first line is the mechanism name, which `read_chemistry` returns to your program. If FLINT has a
[compiled routine](../chemistry_routines.md) with that name, `Assign_Mechanism` selects it.

### Reaction type

One line per reaction, with its number and one of these types:

| Type | Its rate constant is in |
|---|---|
| `Arrhenius`, `three-body-Arrhenius` | `chemistry-Arrhenius.dat` |
| `falloff-Troe` | `chemistry-Troe.dat` |
| `falloff-Lindemann` | `chemistry-Lindemann.dat` |
| `falloff-SRI` | `chemistry-SRI.dat` |
| `pressure-dependent-Arrhenius` | `chemistry-Plog.dat` |
| `pressure-dependent-Chebyshev` | `chemistry-Chebyshev.dat` |

The last two may have the prefix `three-body-`, for a rate multiplied by the third-body concentration. FLINT takes any other
type as one that depends on temperature only, and looks for it in `chemistry-Arrhenius.dat`.

### Reaction definition

Each reaction has one line per species, in the order of `phase.txt`, and a last line for the third body `M`. The columns are
the reaction number, the species, its coefficient as a reactant, its coefficient as a product, and its third-body efficiency.

These are some of the 18 lines of reaction 5 of CORIA-CNRS, CO + O + M ⇌ CO2 + M:

```text
5 H2 0.0 0.0 2.0
5 O 1.0 0.0 1.0
5 CO 1.0 0.0 1.5
5 CO2 0.0 1.0 3.5
5 M 1.0 1.0 0.0
```

Here CO and O are reactants, CO2 is the product, and H2 only acts as a third body, with an efficiency of 2. The line of `M`
has `1.0 1.0` for a reaction with a third body and `0.0 0.0` for one without. Coefficients can be fractional.

Put the name of a species in quotes if it contains a comma, a semicolon, a slash or an asterisk.

### Reaction orders

By default, the exponent of a concentration is its stoichiometric coefficient. If the mechanism gives other orders, list them
in this block: first how many there are, then one line each with the reaction, the species and the order. For the
Jones-Lindstedt mechanism with Frassoldati's orders, `CH4 + 0.5 O2 => CO + 2 H2` becomes:

```text
Reaction orders
2
1 CH4 0.5
1 O2 1.3
```

If there are none, write the block with a zero. You can leave the block out, but then FLINT can't know whether the orders
were forgotten, and prints a warning when you use the general procedure.

A few details:

- The orders apply to the forward rate. The reverse rate always uses the coefficients of the products.
- An order of zero is allowed, and removes that concentration from the rate.
- With a negative order, the rate is zero where that concentration is zero, as in Cantera.
- Only the general procedure reads this block. A compiled routine has its orders in the source.

## chemistry-Arrhenius.dat

One zone per reaction, with the forward and the backward rate constant:

```text
TITLE = "Arrhenius data"
VARIABLES = "Temperature", "kf", "kb"
ZONE T="Reaction 1"
I=15000, F=POINT
...
```

Only the reactions of Arrhenius type go in this file, in the same order as in `chemistry-info.txt`. FLINT counts the zones
and doesn't read their titles, so the order matters. The same is true for the falloff tables.

`kb` is zero for an irreversible reaction. If the mechanism has no Arrhenius-type reactions, you don't need the file.

## Falloff tables

There is one file per type, with one zone per reaction of that type:

| File | Columns after the temperature |
|---|---|
| `chemistry-Troe.dat` | `k_inf`, `k_0`, `k_c`, `F_cent` |
| `chemistry-Lindemann.dat` | `k_inf`, `k_0`, `k_c` |
| `chemistry-SRI.dat` | `k_inf`, `k_0`, `k_c`, `G`, `D` |

`k_inf` and `k_0` are the rate constants at the high- and low-pressure limits. `F_cent`, `G` and `D` give the broadening of
the falloff curve; the [theory guide](../../theory/kinetics.md#falloff-reactions) has the formulas.

`k_c` is the equilibrium constant in concentration units, so that the reverse rate constant is `kf / k_c`. **Write 0 for an
irreversible reaction.** Any other value there gives it a reverse rate.

FLINT refuses negative rate constants and values that aren't finite. It accepts `F_cent` ≤ 0, which some published Troe
parameters give at high temperature, and treats it as Cantera does.

## chemistry-Plog.dat

Plain text, because each reaction can have its own number of pressures:

```text
format 1
reactions 1
reaction 1
pressures 3
1.0E+04 1.0E+05 1.0E+06
temperatures 300 5000
data
300.0 <k_c> <k at p1> <k at p2> <k at p3>
301.0 ...
end reaction
```

- `reactions` is the number of PLOG reactions, and must agree with `chemistry-info.txt`. They are numbered from 1, in the
  order in which they appear there.
- The pressures are in Pa, in ascending order. They can run over several lines.
- Each row of data is on one line: the temperature, `k_c` with the same meaning as in the falloff tables, and the rate
  constant at each pressure.
- If the mechanism gives several expressions at the same pressure, write their sum. A negative sum is refused.
- Blank lines are skipped, and `#` starts a comment. Separate the numbers with blanks or tabs, not commas.

## chemistry-Chebyshev.dat

The same rules as for PLOG, with another line for the pressures and other columns:

```text
format 1
reactions 1
reaction 1
pressures <p_min> <p_max> <np>
temperatures 300 5000
data
300.0 <k_c> <c_1> ... <c_np>
301.0 ...
end reaction
```

`p_min` and `p_max` (Pa) are the pressure range of the fit, and `np` the number of polynomials in pressure. The columns
$c_j$ already contain the sum over the polynomials in temperature:

$$
c_j(T) = \sum_i a_{ij}\,T_{i-1}(\tilde T), \qquad \log_{10} k_f = \sum_j c_j(T)\,T_{j-1}(\tilde p)
$$

See [Chebyshev reactions](../../theory/kinetics.md#chebyshev-reactions) for the notation.

## pyrolysis.dat

This file holds the composition of the gas that a pyrolysing material blows through its char, on a grid of pressures and
temperatures. Only a program that calls [`read_pyrolysis_tables`](../api.md#pyrolysis-gas-tables) reads it. It can hold several
materials, each with a table of its own:

```text
format 1
tables 1
table <name>
treatment <gas-only | strip | condensed>
elements <number> <element> <mass fraction> ...
condensed <0 | 1>
species <number>
<name of each species, one per line>
pressures <np>
<p_1> ... <p_np>
temperatures <nT>
<T_1> ... <T_nT>
data
<y_1> ... <y_n> [X_C]
...
end table
```

| Line | Meaning |
|---|---|
| `treatment` | how condensed carbon was treated: `gas-only`, not allowed; `strip`, allowed and then removed; `condensed`, allowed and kept as the last value of each row, `X_C` |
| `elements` | the elements of the material, with mass fractions that sum to 1 (for information) |
| `condensed` | 1 for the treatment `condensed`, 0 for the others |
| `pressures` | in Pa, ascending; a single value means no dependence on pressure |
| `temperatures` | in K, ascending, at least two |
| `data` | one row per state, first all the temperatures of the first pressure, then those of the second, and so on |

The values of a row are mass fractions: none is negative, and they sum to 1 to within 1e-8. The temperatures don't have to be
1 K apart here. The species can be in any order, because FLINT finds them by name. Names of tables can't repeat. Blank lines
and `#` comments are allowed.

## Real-fluid files

A real fluid is a single species, with properties on a grid of pressure and specific enthalpy. It has no chemistry. The folder
has two or three files:

```text
phase.txt        the species
thermo.dat       thermodynamic properties
transport.dat    viscosity and conductivity (optional)
```

`phase.txt` has another header, and no molecular weight:

```text
real-gas phase
CO2
```

`thermo.dat` (or `.szplt`) is a Tecplot file with one structured block. The first index of the grid is the pressure in Pa and
the second the enthalpy in J/kg, both with a constant step and at least two values. The variables are, in this order:

| | Variable | Unit |
|---|---|---|
| 1 | density | kg/m³ |
| 2 | temperature | K |
| 3 | $(\partial\rho/\partial T)_p$ | kg/(m³·K) |
| 4 | $(\partial\rho/\partial h)_p$ | kg²/(m³·J) |
| 5 | $c_p = (\partial h/\partial T)_p$ | J/(kg·K) |
| 6 | specific entropy | J/(kg·K) |
| 7 | $(\partial\rho/\partial p)_h$ | kg/(m³·Pa) |
| 8 | speed of sound | m/s |

`transport.dat` has the viscosity (Pa·s) and the thermal conductivity (W/(m·K)) on the same grid.

`test/thermo/INPUT` in the repository is a complete example.
