# Gas properties and transport

FLINT has two models of the fluid:

- **Ideal gas**: a mixture of $N_s$ species, each with properties that depend on temperature only.
- **Real fluid**: a single species with properties that depend on pressure and enthalpy. Use it where the ideal-gas law
  fails, such as near the critical point.

Both read their properties from tables.

## Interpolation

### Ideal gas

The tables have a row at every kelvin. Between two rows, a property $f$ is interpolated linearly:

$$
f(T) = f(T_i) + \big(f(T_{i+1}) - f(T_i)\big)\,(T - T_i), \qquad T_i \le T < T_i + 1
$$

Outside the table a property keeps its value at the end of the range. It isn't extrapolated, so the enthalpy stops growing
there, and an energy beyond the table has no temperature. Make the tables wide enough for the hottest state you expect.

(At the top, the value used is that of the row before the last.)

### Real fluid

The tables are on a uniform grid of pressure and enthalpy, with steps $\Delta p$ and $\Delta h$. In each cell a property is
interpolated bilinearly:

$$
f(p,h) = f_{i,j} + \frac{f_{i+1,j} - f_{i,j}}{\Delta p}\,\delta p + \frac{f_{i,j+1} - f_{i,j}}{\Delta h}\,\delta h
+ \frac{f_{i,j} + f_{i+1,j+1} - f_{i+1,j} - f_{i,j+1}}{\Delta p\,\Delta h}\,\delta p\,\delta h
$$

where $\delta p$ and $\delta h$ are the distances from the corner $(i,j)$ of the cell. To get the enthalpy from pressure and
temperature, FLINT builds a second table by inverting the first, and interpolates it in the same way.

## Ideal-gas mixtures

The state of a mixture is given by the partial densities $\rho_s$. They give the density, the mass fractions and the mole
fractions:

$$
\rho = \sum_s \rho_s, \qquad Y_s = \frac{\rho_s}{\rho}, \qquad X_s = \frac{Y_s/M_s}{\sum_j Y_j/M_j}
$$

where $M_s$ is the molecular weight. The mixture follows the ideal-gas law

$$
p = \rho R T, \qquad R = \sum_s Y_s \frac{R_u}{M_s}
$$

with $R_u = 8314.46261815324$ J/(kmol·K).

The other properties are averages weighted by mass [1,2]:

| Property | Formula |
|---|---|
| Specific heat at constant pressure | $c_p = \sum_s Y_s\,c_{p,s}(T)$ |
| Specific heat at constant volume | $c_v = c_p - R$ |
| Ratio of specific heats | $\gamma = c_p / c_v$ |
| Speed of sound (frozen composition) | $a = \sqrt{\gamma R T}$ |
| Enthalpy | $h = \sum_s Y_s\,h_s(T)$ |
| Internal energy | $e = h - R\,T$ |
| Total enthalpy and energy | $h_0 = h + \tfrac12 \lvert\mathbf{u}\rvert^2, \quad e_0 = e + \tfrac12 \lvert\mathbf{u}\rvert^2$ |

The enthalpies $h_s$ include the enthalpy of formation, so there is no heat-release term to add to the energy equation.

## Temperature from energy

A flow solver advances the partial densities, the momentum and the total energy, and then needs the temperature. FLINT finds
the one that gives the known internal energy $e$:

$$
\sum_s Y_s h_s(T) - R\,T = e
$$

Since the enthalpies are interpolated linearly, the left side is a straight line between two rows of the table. FLINT looks
for the row interval that contains $e$, starting from the temperature you pass as a guess, and solves the line exactly. There
is no tolerance to choose, and converting back gives the same energy to round-off.

The slope of that line is not exactly the interpolated $c_v$. This matters if you write a Newton iteration of your own with
FLINT's $c_p$: it converges a little more slowly, because the derivative isn't exact.

## Viscosity and conductivity

The mixture values come from those of the species with Wilke's rule [3,4]:

$$
\mu = \sum_i \frac{X_i\,\mu_i}{\sum_j X_j\,\phi_{ij}}, \qquad
k = \sum_i \frac{X_i\,k_i}{\sum_j X_j\,\phi_{ij}}
$$

$$
\phi_{ij} = \frac{\left[1 + (\mu_i/\mu_j)^{1/2}\,(M_j/M_i)^{1/4}\right]^2}{\sqrt{8\,(1 + M_i/M_j)}}
$$

The conductivity uses the same $\phi_{ij}$ as the viscosity. Cantera has another rule for the conductivity of a mixture, so
the two differ there even when the values of the species are the same.

## Species diffusion

For Fick's law, $\mathbf{j}_s = -\rho D_s \nabla Y_s$, FLINT gives a mixture-averaged coefficient for each species, from the
binary coefficients $\mathcal{D}_{sj}$ of [`diffusion.dat`](../user/input/native.md#diffusiondat) [2,5]:

$$
D_s = \frac{1 - X_s}{\sum_{j \ne s} X_j / \mathcal{D}_{sj}}
$$

The table is at one reference pressure. As the binary coefficients go like $1/p$, FLINT multiplies the result by
$p_\text{ref}/p$.

Three things to know when you use it:

- The numerator is $1 - X_s$. Cantera's `mix_diff_coeffs` has $1 - Y_s$ instead, so the two differ.
- In a nearly pure gas the formula becomes 0/0. There FLINT returns the mean of the binary coefficients of that species. The
  gradient is almost zero anyway.
- The fluxes don't sum to zero by themselves. Your solver has to add the usual correction.

If you prefer a constant Schmidt number, compute $D = \mu/(\rho\,Sc)$ in your solver from FLINT's viscosity.

## Real fluids

A real fluid has no equation of state in FLINT: density, temperature, specific heat, entropy, speed of sound, viscosity and
conductivity all come from tables of $(p, h)$. The tables also hold the derivatives of the density that a compressible solver
needs. [The API reference](../user/api.md#real-fluid-tables) lists them all.

The model handles one species. Mixtures of real fluids are not available.

## References

[1] Poinsot, T., and Veynante, D. *Theoretical and Numerical Combustion*, 3rd edition, 2012.

[2] Kee, R. J., Coltrin, M. E., and Glarborg, P. *Chemically Reacting Flow: Theory and Practice*. John Wiley & Sons, 2003.

[3] Wilke, C. R. "A Viscosity Equation for Gas Mixtures." *The Journal of Chemical Physics*, vol. 18, no. 4, 1950,
pp. 517-519. [doi:10.1063/1.1747673](https://doi.org/10.1063/1.1747673)

[4] Bird, R. B., Stewart, W. E., and Lightfoot, E. N. *Transport Phenomena*, 2nd edition. John Wiley & Sons, 2002.

[5] Hirschfelder, J. O., Curtiss, C. F., and Bird, R. B. *Molecular Theory of Gases and Liquids*. John Wiley & Sons, 1954.
