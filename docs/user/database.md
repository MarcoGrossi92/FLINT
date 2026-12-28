# Available mechanisms

FLINT has compiled routines for 23 public mechanisms, from one-step hydrogen schemes to a detailed hydrocarbon mechanism with
57 species. If yours is not here, you can [convert it from a YAML file](input/yaml.md).

## Which one to choose

| You want to simulate | Start with |
|---|---|
| Methane in a rocket engine | `ZK` or `CORIA-CNRS`, or `JLR-Nasuti` if you need something faster |
| Methane flames near atmospheric pressure | `Smooke` |
| Methane at the lowest cost | `WD` |
| Hydrogen in air | `Gerlinger-9` or `ONERA-7`, or `Frolov` or `Nassini` for a global scheme |
| The plume of a solid rocket motor | `Troyes`, `Ecker` or `Cross` |
| Chlorine chemistry | `Pelucchi` |
| A hybrid rocket | `CoronettiC4H6` for HTPB, `Singh-WC32` for paraffin wax |
| Hydrocarbons in detail | `SanDiego` |

Before you rely on a global scheme, compare it with a larger mechanism in your conditions. Global schemes are fitted to a
few quantities, and without radicals they overestimate the temperature of hot flames.

## How to use one

The first line of `chemistry-info.txt` is the name of the mechanism. If it matches a name in the tables below, FLINT uses
the compiled routine. With any other name it uses the general procedure.

The repository contains ready-to-use tables for the mechanisms marked with a folder. For the others you need to prepare the
tables from a Cantera file with [`yaml2flint`](input/yaml.md), keeping the name in the table. FLINT checks that your species
and reactions match the routine.

The column "Jacobian" tells you which routines have an analytical Jacobian, which makes implicit solvers faster.

## Hydrogen

| Name | Species | Reactions | Jacobian | Tables | Reference |
|---|---|---|---|---|---|
| `Frolov` | 3 | 1 | | | Frolov, Dubrovskii, Ivanov, *Progress in Propulsion Physics* 4 (2013) 467-488, [doi](https://doi.org/10.1051/eucass/201304467), Eq. (11) |
| `Frolov_nopressure` | 4 | 1 | yes | | Variant of `Frolov` used in CFD++ |
| `Nassini` | 3 | 2 | | | Nassini, Andreini, Bohon, *Combust. Flame* 258 (2023) 113050, [doi](https://doi.org/10.1016/j.combustflame.2023.113050); Nassini, PhD thesis, University of Florence |
| `ONERA-7` | 7 | 14 | yes | | Davidenko, Gökalp, Dufour, Magre, AIAA 2006-7913, [doi](https://doi.org/10.2514/6.2006-7913), Table A.1 |
| `Gerlinger-9` | 9 | 19 | yes | `Gerlinger/` | Gerlinger, Möbus, Brüggemann, *J. Comput. Phys.* 167 (2001) 247-276, [doi](https://doi.org/10.1006/jcph.2000.6671) |

`Frolov`, `Frolov_nopressure` and `Nassini` are global schemes with their own rate laws. `Frolov` doesn't even read the rate
tables, because its rate depends on pressure and is written in the routine. Read
[their equations](chemistry_routines.md#rate-laws-coded-in-the-routines) before you use them.

## Methane

| Name | Species | Reactions | Jacobian | Tables | Reference |
|---|---|---|---|---|---|
| `OSK` | 4 | 1 | | | To be confirmed. One step, with rate [CH₄]^0.7 [O₂]^0.8 |
| `WD` | 5 | 3 | yes | `WD/` | Westbrook, Dryer, *Prog. Energy Combust. Sci.* 10 (1984) 1-57 |
| `WD-Andersen` | 5 | 3 | | | Andersen, Rasmussen, Giselsson, Glarborg, *Energy Fuels* 23 (2009) 1379-1389, [doi](https://doi.org/10.1021/ef8003619) |
| `JLR-Nasuti` | 9 | 7 | | | Jones, Lindstedt, *Combust. Flame* 73 (1988) 233-249; Betti et al., *AIAA J.* 54 (2016) 1693-1703 |
| `Frassoldati` | 9 | 6 | | | To be confirmed. Jones-Lindstedt scheme with other rate parameters |
| `FFCMy-12` | 13 | 38 | | | Xu et al., *Combust. Flame* 263 (2024) 113380, [doi](https://doi.org/10.1016/j.combustflame.2024.113380) |
| `Smooke` | 16 | 35 | yes | `Smooke/` | Smooke (ed.), *Reduced Kinetic Mechanisms and Asymptotic Approximations for Methane-Air Flames*, Springer, 1991 |
| `CORIA-CNRS` | 17 | 44 | yes | `CORIA/` | Monnier, Ribert, *Combust. Flame* 235 (2022) 111735 |
| `ZK` | 25 | 51 | yes | `ZK/` | Zhukov, Kong, *Prog. React. Kinet. Mech.* 43 (2018) 62-78, [doi](https://doi.org/10.3184/146867818X15066862094914) |

- `WD` has a published range of 1 to 30 atm. Its burnt gas has no radicals, so with pure oxygen it gets far too hot: more
  than 6000 K at constant volume.
- `WD-Andersen` replaces the CO₂ step of `WD` with the exact reverse of CO oxidation, so that CO and CO₂ reach their
  equilibrium.
- `Smooke` was made for premixed flames at atmospheric pressure, from 300 to 2500 K.
- `CORIA-CNRS` covers 1 to 100 bar and equivalence ratios from 0.2 to 14.
- `ZK` covers 10 to 300 bar.

### TSR mechanisms

`TSR-CDF-13` (counterflow diffusion flames), `TSR-GP-24` (general purpose, 1 to 40 bar) and `TSR-Rich-31` (rich mixtures) are
skeletal mechanisms for methane and oxygen at high pressure. They were reduced from a detailed mechanism with the Tangential
Stretching Rate method: Liberatori et al., *J. Propul. Power* 40 (2024) 303-319,
[doi](https://doi.org/10.2514/1.B39283).

They are not public. You can ask the DIMA-THRUST group for access to the repository, which is the submodule
`database/external/TSR-Family`. Without it, FLINT doesn't have their routines.

## Other hydrocarbons and hybrid rockets

| Name | Fuel | Species | Reactions | Reference |
|---|---|---|---|---|
| `Singh` | Ethylene | 9 | 10 | Singh, Jachimowski, *AIAA J.* 32 (1994) 213-216, [doi](https://doi.org/10.2514/3.11972) |
| `Singh-WC32` | Paraffin wax, as C₃₂H₆₆ | 10 | 11 | Migliorino, Bianchi, Nasuti, *J. Propul. Power* 36 (2020) 806-819, [doi](https://doi.org/10.2514/1.B37914) |
| `CoronettiC4H6` | HTPB, as C₄H₆ | 9 | 6 | Coronetti, Sirignano, *J. Propul. Power* 29 (2013) 371-384, [doi](https://doi.org/10.2514/1.B34760) |
| `CKJLR-10sp` | C₁₂H₂₄ | 10 | 8 | To be confirmed |
| `SanDiego` | Hydrocarbons | 57 | 268 | San Diego Mechanism, University of California at San Diego, version of 2016-12-14 |

None of these has tables in the repository or an analytical Jacobian. `Singh-WC32` is the scheme of `Singh` plus the
cracking of the wax.

## Solid rocket motors and chlorine

| Name | Species | Reactions | Jacobian | Tables | Reference |
|---|---|---|---|---|---|
| `Troyes` | 12 | 17 | yes | `Troyes/` | Troyes et al., AIAA 2006-4414, [doi](https://doi.org/10.2514/6.2006-4414) |
| `Ecker` | 14 | 28 | yes | `Ecker/` | Ecker, Karl, Hannemann, EUCASS 2019 |
| `Cross` | 19 | 33 | yes | `Cross/` | To be confirmed |
| `Pelucchi` | 25 | 103 | yes | `Pelucchi/` | Pelucchi et al., *Combust. Flame* 162 (2015) 2693-2704, [doi](https://doi.org/10.1016/j.combustflame.2015.04.002) |

The tables of `Troyes` are in binary Tecplot format, so FLINT needs TecIO to read them.

## What the folders contain

Each folder in `database/` has the Cantera file of the mechanism and the tables that FLINT reads.

## Mechanisms you can't publish {#external-mechanisms}

If a mechanism must stay private, put it in `database/external/`. Git ignores this folder, but FLINT compiles what it finds
there and uses it like its own mechanisms. `yaml2flint` already writes new routines in this place, so you often don't have to
do anything.

Mechanisms are grouped in families, one folder each:

```text
database/external/<family>/
  <mechanism>/                     the tables and the Cantera file
  FLINT/src/*.f90                  the routines
  FLINT/mechanism_contract.json    what each routine expects
```

An external mechanism can't have the name of one of FLINT's own. To keep the families somewhere else, configure with
`-DFLINT_EXTERNAL_DIR=<path>`. More details are in `database/external/README.md`.
