# Timings

How long does a constant-volume reactor take, and what can you gain from each option of FLINT? We timed nine mechanisms of the
database and GRI-Mech 3.0 in six ways:

| In the tables | How it is computed |
|---|---|
| Cantera | Cantera's own reactor in C++ |
| FLINT-Cantera | FLINT's integrator, with the source terms from Cantera |
| FLINT-general | FLINT's integrator, with the general procedure |
| FLINT-explicit | FLINT's integrator, with the compiled routine of the mechanism |
| + Jacobian | FLINT-explicit, with the analytical Jacobian of the routine |
| + Jacobian, smooth tables | the same, with `smooth_rate_tables` |

[Compiled routines](../user/chemistry_routines.md) explains these options. The runs with 100 calls restart the integrator 100
times, as a flow solver does, so they are the ones to look at if you write one. The machines and the uncertainty are in
[How the times were measured](measurement.md).

## The compiled routine

With 100 calls, the compiled routine takes 29–55% of the time of Cantera's reactor at a relative tolerance of 1e-5, and 31–72%
at 1e-7. The general procedure is slower than the compiled routine in every case.

## The analytical Jacobian

Computing the Jacobian costs as much as 3–6 evaluations of the source terms, whatever the number of species. Finite differences
cost one evaluation for each unknown. The number of steps stays the same, so the saving grows with the mechanism. These are
means of the three machines, with 100 calls:

| Species | Saving at 1e-5 | Saving at 1e-7 |
|---|---|---|
| 5-12 | 4-7% | 2-4% |
| 14-19 | 11-24% | 7-17% |
| 25 | 32-34% | 23-24% |
| 53 (GRI-3.0) | 51% | 43% |

The saving also depends on how expensive the source terms are. CORIA (17 species) gains 17–24% but Cross (19 species) only 7–11%,
because its source terms cost about half as much.

In one call the gain is smaller, since CVODE keeps the same Jacobian for many steps: 31–34% for GRI-3.0 and 3–13% from 14 to 25
species. Up to 12 species it goes from a loss of 4% to a gain of 5%.

## Smooth tables

The rate tables are interpolated linearly, so the slope of a rate jumps at every kelvin. At 1e-7 CVODE notices, and takes more
steps. The hot oxygen-methane mechanisms suffer most. These are the steps of one run without the analytical Jacobian (Xeon Gold 6248R,
GCC 9.3):

| Case | Cantera | FLINT, linear | FLINT, smooth |
|---|---|---|---|
| ZK | 1147 | 3561 | 1244 |
| CORIA | 891 | 1652 | 920 |

[Smooth tables](../user/chemistry_routines.md#interpolation-of-the-rate-tables) remove the extra steps, but each evaluation costs
more. This is how the time changes at 1e-7, with the analytical Jacobian, as a mean of the three machines:

| Case | 100 calls | 1 call |
|---|---|---|
| ZK | -30% | -47% |
| CORIA | -6% | -21% |
| WD | -3% | -19% |
| the other seven | +3% to +29% | +9% to +37% |

At 1e-5, leave them off. On the Xeon 6248R and the EPYC (6 rounds) they made every mechanism slower, by 6–31% with 100 calls and
7–36% in one call, except WD, which changed by −5% to +1%.

## All the times

The Cantera column is the CPU time of one run in milliseconds. The others are times divided by Cantera's, so smaller is
faster. Each entry is the range over the three machines. The values of each machine are in `docs/verification/timings.csv`.

### Relative tolerance 1e-5, 100 calls

| Case (species) | Cantera [ms] | FLINT-Cantera | FLINT-general | FLINT-explicit | + Jacobian | Jacobian / explicit |
|---|---|---|---|---|---|---|
| WD (5) | 3.1-4.6 | 0.50-0.59 | - | 0.32-0.40 | 0.31-0.37 | 0.93-0.97 |
| Gerlinger (9) | 4.6-6.6 | 0.58-0.67 | 0.40-0.43 | 0.29-0.32 | 0.28-0.30 | 0.94-0.99 |
| Troyes (12) | 4.8-7.1 | 0.58-0.67 | 0.41-0.43 | 0.30-0.33 | 0.28-0.31 | 0.92-0.94 |
| Ecker (14) | 5.7-8.6 | 0.66-0.74 | 0.50-0.53 | 0.35-0.39 | 0.30-0.34 | 0.85-0.88 |
| Smooke (16) | 9.1-13.2 | 0.67-0.76 | 0.52-0.56 | 0.38-0.42 | 0.34-0.37 | 0.88-0.90 |
| CORIA (17) | 8.7-14.8 | 0.72-0.81 | 0.56-0.58 | 0.36-0.39 | 0.28-0.31 | 0.74-0.78 |
| Cross (19) | 6.9-10.5 | 0.66-0.72 | 0.49-0.50 | 0.32-0.34 | 0.28-0.31 | 0.87-0.90 |
| Pelucchi (25) | 12.3-20.8 | 0.83-0.92 | 0.69-0.72 | 0.38-0.42 | 0.24-0.28 | 0.64-0.67 |
| ZK (25) | 12.4-21.5 | 0.78-0.86 | 0.60-0.64 | 0.41-0.44 | 0.27-0.31 | 0.66-0.69 |
| GRI-3.0 (53) | 65.1-120.7 | 0.98-1.05 | 0.86-0.96 | 0.52-0.55 | 0.24-0.28 | 0.47-0.51 |

### Relative tolerance 1e-7, 100 calls

| Case (species) | Cantera [ms] | FLINT-Cantera | FLINT-general | FLINT-explicit | + Jacobian | Jacobian / explicit | + Jacobian, smooth tables |
|---|---|---|---|---|---|---|---|
| WD (5) | 3.9-5.8 | 0.51-0.58 | - | 0.33-0.41 | 0.32-0.38 | 0.94-0.97 | 0.31-0.38 |
| Gerlinger (9) | 6.0-9.2 | 0.58-0.66 | 0.43-0.46 | 0.31-0.34 | 0.30-0.33 | 0.96-1.01 | 0.31-0.35 |
| Troyes (12) | 7.1-10.5 | 0.59-0.67 | 0.42-0.44 | 0.32-0.34 | 0.30-0.33 | 0.96-0.97 | 0.34-0.37 |
| Ecker (14) | 8.3-12.7 | 0.67-0.75 | 0.49-0.53 | 0.36-0.41 | 0.33-0.37 | 0.90-0.92 | 0.35-0.39 |
| Smooke (16) | 12.5-17.2 | 0.67-0.75 | 0.53-0.56 | 0.40-0.43 | 0.36-0.39 | 0.90-0.91 | 0.39-0.43 |
| CORIA (17) | 10.9-18.0 | 0.72-0.80 | 0.66-0.68 | 0.44-0.47 | 0.36-0.40 | 0.81-0.85 | 0.34-0.38 |
| Cross (19) | 10.2-15.9 | 0.68-0.74 | 0.50-0.51 | 0.34-0.36 | 0.31-0.34 | 0.91-0.95 | 0.35-0.40 |
| Pelucchi (25) | 17.1-28.9 | 0.82-0.90 | 0.66-0.70 | 0.38-0.42 | 0.28-0.33 | 0.74-0.78 | 0.36-0.42 |
| ZK (25) | 15.1-25.8 | 0.79-0.88 | 0.95-1.00 | 0.66-0.72 | 0.51-0.56 | 0.76-0.78 | 0.35-0.41 |
| GRI-3.0 (53) | 77.9-152.8 | 0.97-1.04 | 0.86-0.96 | 0.52-0.56 | 0.28-0.33 | 0.55-0.59 | 0.34-0.41 |

### Relative tolerance 1e-5, 1 call

| Case (species) | Cantera [ms] | FLINT-Cantera | FLINT-general | FLINT-explicit | + Jacobian | Jacobian / explicit |
|---|---|---|---|---|---|---|
| WD (5) | 0.8-1.2 | 0.43-0.51 | - | 0.28-0.34 | 0.27-0.33 | 0.97-0.98 |
| Gerlinger (9) | 1.4-2.2 | 0.59-0.64 | 0.38-0.42 | 0.26-0.29 | 0.28-0.30 | 1.00-1.08 |
| Troyes (12) | 0.9-1.3 | 0.63-0.69 | 0.40-0.42 | 0.31-0.33 | 0.29-0.31 | 0.94-0.96 |
| Ecker (14) | 1.0-1.5 | 0.65-0.72 | 0.44-0.46 | 0.32-0.37 | 0.28-0.32 | 0.86-0.91 |
| Smooke (16) | 4.5-6.5 | 0.64-0.72 | 0.47-0.51 | 0.35-0.39 | 0.34-0.36 | 0.92-0.95 |
| CORIA (17) | 3.1-5.2 | 0.67-0.75 | 0.50-0.52 | 0.34-0.36 | 0.31-0.34 | 0.89-0.93 |
| Pelucchi (25) | 3.1-5.2 | 0.85-0.95 | 0.62-0.66 | 0.34-0.38 | 0.29-0.35 | 0.87-0.92 |
| ZK (25) | 4.8-8.7 | 0.81-0.89 | 0.60-0.66 | 0.42-0.44 | 0.36-0.39 | 0.85-0.89 |
| GRI-3.0 (53) | 20.1-37.8 | 0.94-1.02 | 0.74-0.91 | 0.44-0.50 | 0.28-0.34 | 0.64-0.69 |

### Relative tolerance 1e-7, 1 call

| Case (species) | Cantera [ms] | FLINT-Cantera | FLINT-general | FLINT-explicit | + Jacobian | Jacobian / explicit | + Jacobian, smooth tables |
|---|---|---|---|---|---|---|---|
| WD (5) | 1.2-1.6 | 0.46-0.55 | - | 0.35-0.43 | 0.35-0.44 | 1.00-1.02 | 0.29-0.35 |
| Gerlinger (9) | 2.2-3.4 | 0.55-0.65 | 0.38-0.41 | 0.29-0.32 | 0.29-0.31 | 0.97-1.02 | 0.31-0.35 |
| Troyes (12) | 1.4-2.1 | 0.61-0.71 | 0.41-0.44 | 0.31-0.34 | 0.31-0.34 | 1.01-1.03 | 0.35-0.39 |
| Ecker (14) | 1.5-2.3 | 0.65-0.73 | 0.45-0.49 | 0.32-0.37 | 0.30-0.32 | 0.85-0.92 | 0.35-0.39 |
| Smooke (16) | 6.9-9.7 | 0.66-0.73 | 0.50-0.53 | 0.37-0.40 | 0.36-0.38 | 0.92-0.96 | 0.39-0.43 |
| CORIA (17) | 4.4-7.6 | 0.70-0.76 | 0.79-0.82 | 0.52-0.57 | 0.47-0.54 | 0.90-0.94 | 0.37-0.44 |
| Cross (19) | 2.2-3.6 | 1.00-1.05 | 0.61-0.65 | 0.40-0.45 | 0.39-0.45 | 0.95-1.00 | 0.48-0.58 |
| Pelucchi (25) | 4.7-8.5 | 0.79-0.86 | 0.55-0.62 | 0.32-0.38 | 0.27-0.34 | 0.84-0.89 | 0.38-0.47 |
| ZK (25) | 7.3-12.8 | 0.79-0.87 | 1.28-1.38 | 0.90-0.96 | 0.78-0.87 | 0.86-0.91 | 0.41-0.47 |
| GRI-3.0 (53) | 26.0-51.8 | 0.92-0.98 | 0.75-0.95 | 0.47-0.55 | 0.31-0.39 | 0.67-0.70 | 0.39-0.51 |
