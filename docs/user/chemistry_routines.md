# Compiled routines

FLINT can compute the source terms of a mechanism in two ways. The general procedure reads the reactions from the input
files and works for any mechanism. A compiled routine is Fortran code written for one mechanism. It gives the same result
faster.

You choose with `Assign_Mechanism(name)`. If FLINT has a routine with that name it uses it, otherwise it uses the general
procedure. To get a routine for your own mechanism, see [From a YAML mechanism](input/yaml.md).

## Which option to use

- **Use the compiled routine whenever there is one.** In our tests it was faster than the general procedure in every case.
  The general procedure is good for trying out a mechanism.
- **Turn on the analytical Jacobian if the mechanism has 14 species or more** and your ODE solver can use it. With 14 to 25
  species it saves 11-34% of the time, with 53 species about half. With fewer species the gain is a few percent at most.
- **Turn on the smooth rate tables only for hot oxygen-methane mixtures at tight tolerances**, around 1e-7. In other cases
  they cost time.

These savings are for a relative tolerance of 1e-5 and a flow solver that restarts the integrator at every step. The
[timings](../verification/performance.md) have the numbers for each mechanism.

## Analytical Jacobian availability

These routines have an analytical Jacobian: `WD`, `Smooke`, `CORIA-CNRS`, `ZK`, `Troyes`, `Ecker`, `Cross`, `Pelucchi`,
`Gerlinger-9`, `ONERA-7` and `Frolov_nopressure`. So do the routines you write with `yaml2flint --jacobian`.

To use it, call this after `Assign_Mechanism` and pass `IJAC_chem` to the solver:

```fortran
call set_analytical_jacobian(.true.)
```

If the mechanism has no Jacobian, FLINT prints a message and the solver uses finite differences, so it is safe to call it
always.

The solvers that use the Jacobian are `H-radau5`, `H-rodas`, `H-sdirk4` and, in the versions of OSLO after 1.1.2, `cvode`.
The others ignore it.

## Interpolation of the rate tables

The rate tables have one row per kelvin, and FLINT interpolates linearly between rows. The slope of a rate therefore
changes suddenly at every kelvin. With a tight tolerance, an implicit solver takes shorter steps to follow these changes.

You can ask for a smooth interpolation instead:

```fortran
use FLINT_Lib_Chemistry_data, only: smooth_rate_tables

smooth_rate_tables = .true.
```

The solver then takes fewer steps, but each evaluation costs more. It pays off for `ZK`, `CORIA-CNRS` and `WD` at a relative
tolerance of 1e-7: see the [timings](../verification/performance.md#smooth-tables). You can switch it on and off at any time.

If your Jacobian was written by an older version of the generator, write it again before you use this option. Otherwise it
doesn't match the interpolated rates.

## What FLINT checks {#mechanism-contract-check}

A compiled routine expects its species in a certain order and a certain number of reactions. `Assign_Mechanism` compares
them with the data you loaded. If they don't match, FLINT prints both lists and stops, because the results would be wrong.

- The species of the routine must come first, in the right order. You can add other species after them, for example an
  inert gas or a tracer. They don't react, and they don't count as third bodies.
- The species are compared by their elements, and in generated routines also by name.
- The number of reactions of each type must be the same.

Load the data before you call `Assign_Mechanism`. If you call it first, FLINT prints a warning and does the check at the
first call of `chemistry_source`.

[The mechanism contract](../development/mechanism_contract.md) has the exact rules, and describes the file that a program
writing FLINT tables can check against.

## If there is no routine

If FLINT doesn't find a routine, it prints a warning and uses the general procedure:

```text
[WARNING] Explicit procedure for <name> not found, defaulting to the general procedure
```

A misspelled name is a common cause. In production you may prefer to stop: set `FLINT_strict_mechanism = .true.` (module
`FLINT_Lib_Chemistry_wdot`) before `Assign_Mechanism`, or run your program with the environment variable
`FLINT_STRICT_MECHANISM=1`.

The general procedure follows the law of mass action with the coefficients of the reactions, as Cantera does. If the
mechanism has explicit reaction orders, they must be in the [`Reaction orders`](input/native.md#reaction-orders) block of
`chemistry-info.txt`. Files written by old tools don't have this block. FLINT then uses the coefficients as orders and prints
a warning, so write those tables again.

## Limits and special cases

**Temperature range.** Outside the range of the tables, `rhs_native` sets all its results to -1 and `jac_native` returns a
zero Jacobian. The solver then rejects the step.

**Negative densities.** During an integration, trace species can become slightly negative. By default FLINT passes these
values on to the rates, as Cantera does. Setting them to zero would create a kink that slows down implicit solvers. If you
want the old behaviour, set `clip_negative_concentrations = .true.` in the module `FLINT_Lib_Chemistry_rhs`.

**Negative reaction orders.** If a species with a negative order has zero concentration, the rate of that step is zero, as
in Cantera.

## Rate laws coded in the routines

Most routines follow the reactions of their Cantera file. The hand-written ones below have their own rate laws. If you run
the same mechanism with the general procedure or with Cantera, the results differ unless you give the same orders.

`kf` and `kb` are the forward and backward columns of the rate table of each reaction. Concentrations are in kmol/m³.

### Coronetti (`CoronettiC4H6`)

| Step | Rate |
|---|---|
| 1. C4H6 + 2 O2 → 4 CO + 3 H2 | kf₁ [C4H6]^0.5 [O2]^1.25 |
| 2. C4H6 + 4 H2O → 4 CO + 7 H2 | kf₂ [C4H6] [H2O] |
| 3. CO + H2O ⇌ CO2 + H2 | mass action |
| 4. H2 + ½ O2 ⇌ H2O | kf₄ [H2]^0.25 [O2]^1.5 − kb₄ [H2O] [O2] [H2]^−0.75 |
| 5. O2 ⇌ 2 O | mass action |
| 6. H2O ⇌ OH + H | mass action |

In steps 1 and 4, a term is zero when one of its species is below 1e-10. Step 4 still goes to the right equilibrium, because
the orders of its two terms differ by the stoichiometric coefficients.

### Jones-Lindstedt (`JLR-Nasuti` and `Frassoldati`)

| Step | Rate |
|---|---|
| 1. CH4 + ½ O2 → CO + 2 H2 | kf₁ [CH4]^0.5 [O2]^1.25 |
| 2. CH4 + H2O → CO + 3 H2 | kf₂ [CH4] [H2O] |
| 3. CO + H2O ⇌ CO2 + H2 | mass action |
| 4. H2 + ½ O2 ⇌ H2O | kf₄ [H2]^0.25 [O2]^1.5 − kb₄ [H2O] [O2] [H2]^−0.75 |
| 5. O2 ⇌ 2 O | mass action |
| 6. H2O ⇌ H + OH | mass action |
| 7. OH + H2 ⇌ H + H2O | mass action, only in `JLR-Nasuti` |

Below 1e-10, the fractional powers of the fuel and of H2 are replaced with a straight line to zero, and the [H2]^−0.75 of the
reverse term stays at its value at 1e-10. The rates have no jump there, so a trace species doesn't stall the ODE solver.

`Frassoldati` has other orders: [O2]^1.3 in step 1, and kf₄ [H2]^0.3 [O2]^1.55 in step 4. With these, step 4 doesn't go exactly
to the equilibrium given by kf₄/kb₄.

### Hydrogen schemes

| Name | Reaction | Rate |
|---|---|---|
| `Frolov` | 2 H2 + O2 → 2 H2O | 0.5 · 8e11 · (p/101325)^−1.15 · [H2]² [O2] · exp(−10000/T) |
| `Frolov_nopressure` | 2 H2 + O2 ⇌ 2 H2O | kf [H2]² [O2] − kb [H2O]² |
| `Nassini`, step 1 | H2 + ½ O2 → H2O | kf₁ [H2] [O2] |
| `Nassini`, step 2 | H2O → H2 + ½ O2 | kf₂ [H2O] |

`Frolov` doesn't read the rate tables. Its input folder provides only the species and their properties. At 1 atm,
`Frolov_nopressure` is twice as fast as `Frolov`, because its forward constant is not halved.

`ONERA-7` has 14 one-way reactions: each of the 7 steps of the paper is split into forward and backward. A file with the 7
steps written as reversible reactions doesn't match the routine.

### Westbrook-Dryer with Andersen's CO₂ step (`WD-Andersen`)

Steps 1 and 2 are those of `WD`. The rate of the third step, CO2 → CO + ½ O2, is kf₃ [CO2] [H2O]^0.5 [O2]^−0.25.
