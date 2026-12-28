# Acknowledgements

FLINT uses, or is checked against, these projects:

| Project | What FLINT owes to it |
|---|---|
| [CEA](https://github.com/nasa/cea) | NASA's reference code for chemical equilibrium. FLINT's equilibrium solver comes from it. |
| [Cantera](https://github.com/Cantera/cantera) | The reference for all of FLINT's results. FLINT reads its mechanism files, and can also call it. |
| [ORION](https://github.com/MarcoGrossi92/ORION) | Reads the tables. |
| [OSLO](https://github.com/MarcoGrossi92/OSLO) | The ODE solvers of the reactor tests. |
| [SUNDIALS](https://github.com/LLNL/sundials) | The CVODE integrator, optional, through OSLO and Cantera. |
| [Zensical](https://zensical.org) | Builds this website. |

The first version of the script that generates the compiled routines was written by
[Marco Fabiani](https://github.com/marcofabiani).

The people who have contributed to FLINT are in
[AUTHORS.md](https://github.com/MarcoGrossi92/FLINT/blob/main/AUTHORS.md) and in the
[history on GitHub](https://github.com/MarcoGrossi92/FLINT/graphs/contributors). FLINT has also benefited from academic
research environments, and from CFD datasets used for validation.

The licenses of these projects are listed in [License](license.md#the-libraries-that-flint-uses).
