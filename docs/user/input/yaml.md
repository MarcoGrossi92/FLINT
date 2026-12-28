# From a YAML mechanism

If you have a mechanism in Cantera's YAML format, the script `yaml2flint` writes everything FLINT needs: the input tables, a
compiled routine and, if you want, its analytical Jacobian.

If your mechanism is in CHEMKIN format, first convert it to YAML with Cantera's `ck2yaml`. The YAML format itself is described
in [Cantera's documentation](https://cantera.org/stable/yaml/index.html).

## Convert it

The script needs Python 3.8 or newer, with `numpy` and `cantera` 3.0 or newer:

```bash
conda install -c conda-forge cantera
```

FLINT itself doesn't have to be built with Cantera. From the root of FLINT:

```bash
python3 utils/yaml2flint.py mech.yaml --jacobian -o INPUT
cmake --build build
```

The first command writes the tables in `INPUT/` and the routine in `database/external/generated/`. The second compiles the
routine. Then use the mechanism as any other:

```fortran
err = read_idealgas_thermo('INPUT')
err = read_chemistry('INPUT', mech_name)
call Assign_Mechanism(mech_name)
```

If you only want to try the mechanism, add `--no-routine`. You don't need to rebuild FLINT, and it runs the general
procedure.

## Options

| Option | Effect |
|---|---|
| `-o DIR` | Folder of the tables. The default is `INPUT` |
| `--force` | Replace the FLINT files already in that folder |
| `--name NAME` | Name of the mechanism. The default is the name of the phase, or of the file if the phase is called `gas` |
| `--phase NAME` | Phase to convert, if the file has more than one |
| `--Tmin K`, `--Tmax K` | Temperature range of the tables. The default is 1 to 5000 K |
| `--jacobian` | Write the analytical Jacobian too |
| `--no-transport` | Don't write `transport.dat` |
| `--diffusion` | Write `diffusion.dat` too |
| `--no-routine` | Write only the tables |
| `--no-input` | Write only the routine |

If you want the Fortran source for yourself, `--source FILE` writes it to a file and `--routine-name NAME` sets the name of
the subroutine. To put the routine in another external family, use `--family NAME` and `--external-dir DIR`.

## Things to check

**The maximum temperature.** FLINT can't go above `--Tmax`. A global scheme with pure oxygen can exceed 5000 K, so raise the
limit if you use one.

**The name.** If your mechanism has the name of one that FLINT already has, such as `WD`, FLINT keeps its own routine and
the script writes only the tables. To use your version, choose another name with `--name`.

**The range of the polynomials.** Outside the range of a species' polynomials, the script keeps the specific heat constant
and computes enthalpy and entropy from it. Transport properties continue with a power law.

## Supported reactions

Elementary, three-body, falloff (Lindemann, Troe, SRI and Tsang), PLOG, Chebyshev and Blowers-Masel reactions all work.
Reactions can be irreversible or duplicated, and can have explicit orders, non-integer coefficients and any third-body
efficiency.

The script stops and lists the reactions it can't convert if the mechanism contains:

- chemically activated, `linear-Burke`, plasma or surface reactions
- phases that are not ideal gases
- falloff or PLOG reactions with a negative rate constant

If you want to know what the script writes and how, see [How yaml2flint works](../../development/chemistry_generation.md).
