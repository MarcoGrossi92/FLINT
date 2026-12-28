# Accuracy and performance

Does FLINT give the same results as [Cantera](https://cantera.org), and how long does it take? This page has the short answers.
The next ones have the curves, all the times, and how they were measured.

## Accuracy

We ignite thirteen mechanisms in a reactor of constant volume, and compute the equilibrium of four of them. The table gives the
relative difference from Cantera. FLINT can compute the source terms with a compiled routine, with or without its analytical
Jacobian, or with the general procedure; the number is the worst of the three.

| Mechanism (species) | Ignition time | Final temperature | Equilibrium temperature |
|---|---|---|---|
| Westbrook-Dryer (5) | 1.5e-6 | 8.2e-5 | 7.8e-8 |
| Gerlinger (9) | 1.2e-3 | 3.0e-7 | |
| Troyes (12) | 6.0e-5 | 5.0e-8 | |
| TSR-CDF-13 (13) | 2.1e-6 | 4.8e-5 | |
| Ecker (14) | 6.1e-5 | 6.9e-8 | 1.6e-9 |
| Smooke (16) | 6.5e-6 | 6.9e-7 | |
| CORIA-CNRS (17) | 2.3e-5 | 8.2e-8 | |
| Cross (19) | 5.6e-5 | 1.3e-7 | |
| TSR-GP-24 (24) | 9.8e-7 | 4.8e-5 | 1.8e-4 |
| Pelucchi (25) | 6.0e-5 | 2.4e-6 | |
| Zhukov-Kong (25) | 3.9e-5 | 6.3e-8 | 8.0e-8 |
| TSR-Rich-31 (31) | 4.3e-7 | 4.8e-5 | |
| GRI-Mech 3.0 (53) | 4.5e-5 | 1.6e-8 | |

The ignition time is the time at which the temperature has made half of its rise. The equilibrium column is the worst of 1000 states, and is
blank where we didn't run them.

We know where the largest differences come from:

- **The ignition time of Gerlinger.** FLINT's integrator gives the same difference when Cantera computes the source terms, so it
  doesn't come from FLINT's kinetics.
- **The equilibrium temperature of TSR-GP-24.** It appears only above 3500 K, where the property fits of the mechanism end,
  as [Equilibrium](equilibrium.md) explains.

We also computed a [rocket nozzle](equilibrium.md#a-rocket-nozzle) in chemical equilibrium, without a CFD code. It agrees with
Cantera to within 5e-5.

You can check these numbers without Cantera: [the test suite](../development/testing.md) compares the same cases with stored
references.

## Performance

The figure shows the CPU time of the same reactor for ten mechanisms. Points to the left of 1 are faster than Cantera.

<figure>
  --8<-- "docs/verification/images/barplot.svg"
  <figcaption>CPU time divided by that of Cantera's reactor, on a logarithmic scale. The run is split into 100 calls of the
  integrator, as in a flow solver. "Explicit" is the compiled routine; the number of species is in brackets.</figcaption>
</figure>

The compiled routine is always faster than the general procedure. It takes 29–55% of Cantera's time at a relative tolerance of
1e-5, and 31–72% at 1e-7.

The analytical Jacobian helps more as the mechanism grows. At 1e-5 it saves 4–7% up to 12 species, 11–34% between 14 and 25,
and half of the time for the 53 species of GRI-Mech 3.0.

Smooth rate tables are worth it only at tight tolerances, and for few mechanisms. At 1e-7 they save 30% for ZK, 6% for CORIA
and 3% for WD, and slow down the other seven.

If you just want to know what to use in your solver, go to
[Which option to use](../user/chemistry_routines.md#which-option-to-use). All the numbers are in [Timings](performance.md), and
the machines, flags and uncertainty in [How the times were measured](measurement.md).
