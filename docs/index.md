---
title: Thermochemistry for Fortran flow solvers
hide:
  - navigation
  - toc
---

<!-- The figures: docs/javascripts/home.js, docs/stylesheets/home.css; their numbers: utils/homepage/update_data.py -->

<div class="fl fl-hero" markdown>
<div class="fl-hero__text" markdown>

<div class="fl-hero__title" markdown>
![](flint-logo-icon-banner.png){ .fl-hero__logo width="112" height="167" }

# FLINT

<p class="fl-hero__name">Fortran Library for INtegrated Thermochemistry</p>
</div>

One Fortran interface between a flow solver and its thermochemistry: gas properties, finite-rate kinetics and chemical
equilibrium.

<p class="fl-actions" markdown>
[Get started](getting-started/quick-start.md){ .fl-button .fl-button--main }
[Compare with Cantera](verification/index.md){ .fl-button }
</p>

</div>
<figure class="fl-figure fl-hero__figure">
<div class="fl-plot" data-figure="ignition" role="img" aria-label="Ignition of methane in air: temperature and mass fractions of methane, oxygen and water in time. The lines of FLINT pass through the points of Cantera."></div>
<figcaption><span>Methane ignites in air at 1400 K, 1 bar and constant volume, with the 53 species of GRI-Mech 3.0.
Lines: FLINT. Circles: Cantera.</span><button type="button" class="fl-play" hidden>Pause</button></figcaption>
</figure>
</div>

<div class="fl fl-section" markdown>

## What it computes

<div class="fl-plates" markdown>
<div class="fl-plate" markdown>

### Gas properties

Specific heats, enthalpy, entropy, speed of sound, viscosity and conductivity of a mixture, from tables with one row per
kelvin.

$$
c_p = \sum_s Y_s\,c_{p,s}(T)
$$

<figure class="fl-figure">
<div class="fl-plot" data-figure="properties" role="img" aria-label="Specific heat of methane, water, carbon dioxide and oxygen from 300 to 3500 K"></div>
<figcaption>Specific heat of four species of the ZK mechanism.</figcaption>
</figure>

[Properties in the theory guide](theory/thermo.md)

</div>
<div class="fl-plate" markdown>

### Finite-rate kinetics

Elementary, three-body, falloff, pressure-dependent and Chebyshev reactions. Any mechanism runs from its tables, or
through a compiled routine with its analytical Jacobian.

$$
k_f = A\,T^{\,b}\,e^{-E_a/(R_u T)}
$$

<figure class="fl-figure">
<div class="fl-plot" data-figure="rates" role="img" aria-label="Rate constants of four reactions of the ZK mechanism against the inverse of temperature"></div>
<figcaption>Four reactions of the ZK mechanism.</figcaption>
</figure>

[Kinetics in the theory guide](theory/kinetics.md)

</div>
<div class="fl-plate" markdown>

### Chemical equilibrium

The burnt state at constant internal energy and volume, with the algorithm of NASA CEA.

$$
\max_{\mathbf{n},\,T}\; S(\mathbf{n},T)\quad\text{at constant}\;U,\,V
$$

<figure class="fl-figure">
<div class="fl-plot" data-figure="equilibrium" role="img" aria-label="Equilibrium temperature of methane and oxygen against the mixture ratio: the line of FLINT passes through the points of Cantera"></div>
<figcaption>Methane and oxygen burnt at constant volume, from 1000 K and 3.25 kg/m³.</figcaption>
</figure>

[Equilibrium in the theory guide](theory/equilibrium.md)

</div>
</div>
</div>

<div class="fl fl-section fl-split" markdown>
<div class="fl-split__text" markdown>

## From a Cantera file to your solver

`yaml2flint` turns a Cantera mechanism into tables, a compiled source-term routine and its analytical Jacobian.

**Convert** the mechanism, then compile and install its routines.

```bash
python3 utils/yaml2flint.py mech.yaml --jacobian -o INPUT
cmake --build build
cmake --install build
```

**Link** the solver to the installed library.

```cmake
find_package(FLINT CONFIG REQUIRED)
target_link_libraries(solver PRIVATE FLINT::FLINT)
```

**Call** it: once to load, then at every step.

```fortran
err = read_idealgas_thermo('INPUT')
err = read_chemistry('INPUT', mech_name)
call Assign_Mechanism(mech_name)

call chemistry_source(rhoi, T, wdot)
call chemistry_jacobian(rhoi, T, dwdr, dwdT)
```

FLINT checks that the tables and the compiled routine describe the same mechanism, and stops if they don't.

[Generate a mechanism](user/input/yaml.md) · [Use FLINT in a CMake project](user/cmake.md)

</div>
<figure class="fl-figure fl-split__figure">
<div class="fl-plot" data-figure="jacobian" role="img" aria-label="Matrix of the derivatives of the 25 source terms of the ZK mechanism with respect to the 25 partial densities"></div>
<figcaption>The Jacobian that a stiff solver needs: methane and oxygen halfway through ignition, ZK mechanism, 25 species.
Each row is a source term, each column a species that changes it.</figcaption>
</figure>
</div>

<div class="fl fl-section fl-split fl-split--reverse" markdown>
<div class="fl-split__text" markdown>

## Checked against Cantera

Ten mechanisms, from global schemes to GRI-Mech 3.0, ignite in the same constant-volume reactor with FLINT and with
Cantera. The final temperatures agree within 10<sup>−4</sup> and the ignition times within 1.2 × 10<sup>−3</sup>, both relative.

With 100 calls of the integrator, as in a flow solver, and a relative tolerance of 10<sup>−5</sup>:

| Source terms | Time / Cantera's reactor |
|---|---|
| General procedure, from the tables | 40–96% |
| Compiled routine | 29–55% |
| Compiled routine and Jacobian | 24–37% |

[Accuracy of each mechanism](verification/index.md#accuracy) · [All the times](verification/performance.md) ·
[How they were measured](verification/measurement.md)

</div>
<figure class="fl-figure fl-split__figure">
<div class="fl-plot" data-figure="cost" role="img" aria-label="CPU time of FLINT divided by that of Cantera's reactor for ten mechanisms"></div>
<figcaption>CPU time of the reactor: mean and range of three processors, each with its own build. The number of species is in
brackets. WD runs only with its compiled routine.</figcaption>
</figure>
</div>

<div class="fl fl-section" markdown>

## Where to go next

<div class="fl-index" markdown>

- [Installation](getting-started/installation.md)
  Build FLINT with its script or with CMake, and check it with the test suite.
- [Quick start](getting-started/quick-start.md)
  A first program: load a mechanism, compute properties and source terms.
- [Using the library](user/using.md)
  How to call each part of FLINT from a solver.
- [API reference](user/api.md)
  Every procedure, with its arguments and return codes.
- [Available mechanisms](user/database.md)
  What comes with FLINT, and how to add your own.
- [Contributing](development/contributing.md)
  How to report a problem or send a change.

</div>
</div>

<div class="fl fl-section fl-cite" markdown>

## Cite FLINT

```bibtex
@software{flint,
  author    = {Grossi, Marco},
  title     = {FLINT},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.22272202},
  url       = {https://github.com/MarcoGrossi92/FLINT}
}
```

</div>
