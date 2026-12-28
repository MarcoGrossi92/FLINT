# Equilibrium

## Four mechanisms

Here FLINT and Cantera compute the equilibrium of the same gas at constant internal energy and volume. There are 1000 states
for each of four mechanisms:

- Westbrook-Dryer, Zhukov-Kong and TSR-GP-24: oxygen and methane at 1000 K and 3.25 kg/m³, with O2/CH4 ratios from 0.01 to 100
- Ecker: one mixture at 3000 K, with pressures from 1e-5 to 100 bar

The temperatures agree to within 1e-7 for Westbrook-Dryer, Zhukov-Kong and Ecker. For Zhukov-Kong we also compared the
composition at 100 ratios, and every mass fraction agrees to within 1e-7.

For TSR-GP-24 the difference is as small up to 3500 K, where the property fits of this mechanism end, and grows to 1.8e-4
above. There FLINT's tables keep the specific heat constant, while Cantera goes on with the polynomials.

<div class="grid">

<figure>
  --8<-- "docs/verification/images/WD-eq.svg"
  <figcaption>Westbrook-Dryer</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/ZK-eq.svg"
  <figcaption>Zhukov-Kong</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/TSR-GP-24-eq.svg"
  <figcaption>TSR-GP-24</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/Ecker-eq.svg"
  <figcaption>Ecker (pressure sweep, 3000 K)</figcaption>
</figure>

</div>

## A rocket nozzle

A rocket nozzle is a good test because the equilibrium changes all along it. The gas of the chamber, methane and oxygen burnt
at 110 bar and 3981 K, expands until its density is 500 times lower. FLINT follows it in 6000 small steps. In each one the gas
expands without reacting, then `CEA_solve` brings it to equilibrium at the energy and volume it has reached. Cantera computes
the equilibrium directly, at the entropy of the chamber.

The two agree to within 5e-5 on pressure, temperature, velocity, speed of sound and area ratio, at 24 points along the nozzle.
The entropy never moves by more than 1e-5 from that of the chamber. The difference comes from the size of the steps, and
halves if you double their number. In the frozen flow, where the gas doesn't react, the agreement is within 2e-7.

<div class="grid">

<figure>
  --8<-- "docs/verification/images/nozzle-temperature.svg"
  <figcaption>Temperature after the throat</figcaption>
</figure>

<figure>
  --8<-- "docs/verification/images/nozzle-impulse.svg"
  <figcaption>Specific impulse in vacuum</figcaption>
</figure>

</div>

As the gas cools, its radicals recombine and give back heat. This is why the gas in equilibrium stays much hotter than the
frozen one, and gives more thrust. A real nozzle lies between the two.

The program is in the [examples](../user/examples.md#a-rocket-nozzle).

To draw these figures yourself, see [Testing](../development/testing.md#redrawing-the-figures).
