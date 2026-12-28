# Ignition

A mixture of fuel and oxidizer ignites in an adiabatic reactor of constant volume. Each figure shows the temperature in time for
one mechanism, computed in up to five ways. If you see a single line, they agree. The differences as numbers are in the
[overview](index.md#accuracy).

| In the legend | How it is computed |
|---|---|
| Cantera | Cantera's own reactor in C++, with very tight tolerances (1e-10 relative, 1e-15 absolute) |
| FLINT Cantera | FLINT's integrator, with the source terms from Cantera |
| FLINT Explicit | FLINT's integrator, with the compiled routine of the mechanism |
| FLINT Explicit + Jacobian | the same, with the analytical Jacobian of the routine |
| FLINT General | FLINT's integrator, with the general procedure |

FLINT's integrator is CVODE, with a relative tolerance of 1e-7 and an absolute one of 1e-12. The initial states are in
`test/batch/cases.txt`. Temperatures are in kelvin and times in seconds.

<div class="grid">

<figure>
  --8<-- "docs/verification/images/WD.svg"
  <figcaption>Westbrook-Dryer (without the general procedure, because its input files don't have the reaction orders)</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/Troyes.svg"
  <figcaption>Troyes</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/Ecker.svg"
  <figcaption>Ecker</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/Cross.svg"
  <figcaption>Cross</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/Pelucchi.svg"
  <figcaption>Pelucchi</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/TSR-CDF-13.svg"
  <figcaption>TSR-CDF-13</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/TSR-GP-24.svg"
  <figcaption>TSR-GP-24</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/TSR-Rich-31.svg"
  <figcaption>TSR-Rich-31</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/Smooke.svg"
  <figcaption>Smooke</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/CORIA.svg"
  <figcaption>CORIA-CNRS</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/ZK.svg"
  <figcaption>Zhukov-Kong</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/Gerlinger.svg"
  <figcaption>Gerlinger</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/GRI-3.0.svg"
  <figcaption>GRI-Mech 3.0, with tables and routine made by yaml2flint</figcaption>
</figure>

</div>

To draw these figures yourself, see [Testing](../development/testing.md#redrawing-the-figures).
