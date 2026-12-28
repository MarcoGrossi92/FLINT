# Finite-rate kinetics

FLINT computes how fast each species is produced, from the temperature and the partial densities. This page gives the rate of
each type of reaction it supports.

FLINT doesn't evaluate the rate constants at run time: they are in tables with a row at every kelvin, which
[yaml2flint](../user/input/yaml.md) writes from the mechanism.

## Source terms

A mechanism is a list of reactions

$$
\sum_i \nu'_{ir}\, \mathcal{X}_i \rightleftharpoons \sum_i \nu''_{ir}\, \mathcal{X}_i
$$

where $\nu'_{ir}$ and $\nu''_{ir}$ are the coefficients of species $i$ as a reactant and as a product. The source term of a
species, in kg/(m³·s), is

$$
\dot\omega_i = M_i \sum_r \left(\nu''_{ir} - \nu'_{ir}\right) q_r
$$

where $M_i$ is the molecular weight and $q_r$ the rate of the reaction, in kmol/(m³·s):

$$
q_r = k_{f,r} \prod_i c_i^{\nu'_{ir}} - k_{b,r} \prod_i c_i^{\nu''_{ir}}, \qquad c_i = \frac{\rho_i}{M_i}
$$

Global mechanisms often give their own exponents for the forward rate. These
[reaction orders](../user/input/native.md#reaction-orders) then replace $\nu'_{ir}$ in the first product.

## Arrhenius reactions

The forward rate constant depends on temperature only:

$$
k_f = A\,T^{\,b} \exp\!\left(-\frac{E_a}{R_u T}\right)
$$

For a reversible reaction, the backward constant follows from the equilibrium constant $K_c$, which comes from the
thermodynamic properties of the species:

$$
k_b = \frac{k_f}{K_c}
$$

An irreversible reaction has $k_b = 0$.

## Three-body reactions

Some reactions need a collision with a third molecule, any one, written M: for example H + H + M ⇌ H2 + M. Their rate is
multiplied by the concentration

$$
[M] = \sum_j \alpha_j\,c_j
$$

where $\alpha_j$ is the efficiency of species $j$, often 1 and larger for molecules such as H2O.

## Falloff reactions

At low pressure these reactions behave like three-body ones. At high pressure collisions are so frequent that the rate no
longer depends on them. The rate constant joins the two limits, $k_0$ and $k_\infty$ [1,2]:

$$
k = k_\infty\,\frac{P_r}{1 + P_r}\,F, \qquad P_r = \frac{k_0\,[M]}{k_\infty}
$$

The types differ in the factor $F$, which makes the transition broader.

### Lindemann

$$
F = 1
$$

### Troe

The Troe form [3,4] computes $F$ from a function of temperature, $F_\text{cent}$:

$$
\log_{10} F = \frac{\log_{10} F_\text{cent}}{1 + \left[\dfrac{\log_{10} P_r + c}{n - 0.14\,(\log_{10} P_r + c)}\right]^2}
$$

$$
c = -0.4 - 0.67 \log_{10} F_\text{cent}, \qquad n = 0.75 - 1.27 \log_{10} F_\text{cent}
$$

$$
F_\text{cent} = (1-a)\,e^{-T/T^{***}} + a\,e^{-T/T^{*}} + e^{-T^{**}/T}
$$

The last term is absent when the mechanism gives only three parameters. Tsang's form is the same with another
$F_\text{cent}(T)$, so FLINT treats it as Troe.

### SRI

$$
F = d\,T^{\,e} \left[a\,e^{-b/T} + e^{-T/c}\right]^{X}, \qquad X = \frac{1}{1 + (\log_{10} P_r)^2}
$$

With three parameters, $d = 1$ and $e = 0$.

## PLOG reactions

The mechanism gives an Arrhenius expression at each of several pressures. FLINT gets the pressure from the state,
$p = R_u T \sum_i c_i$, and interpolates $\ln k_f$ linearly in $\ln p$ between the two nearest ones:

$$
\ln k_f(T, p) = \ln k_1 + \frac{\ln p - \ln p_1}{\ln p_2 - \ln p_1}\,(\ln k_2 - \ln k_1), \qquad p_1 \le p \le p_2
$$

Below the lowest pressure and above the highest, the rate is that of the nearest one. If a mechanism gives several
expressions at the same pressure, they are summed.

## Chebyshev reactions

The rate is a polynomial fit on a range of temperature and pressure:

$$
\log_{10} k_f(T, p) = \sum_i \sum_j a_{ij}\, T_{i-1}(\tilde T)\, T_{j-1}(\tilde p)
$$

where $T_n$ are the Chebyshev polynomials, and the reduced temperature and pressure go from −1 to 1 on the range of the fit:

$$
\tilde T = \frac{2T^{-1} - T_\text{min}^{-1} - T_\text{max}^{-1}}{T_\text{max}^{-1} - T_\text{min}^{-1}}, \qquad
\tilde p = \frac{2\log p - \log p_\text{min} - \log p_\text{max}}{\log p_\text{max} - \log p_\text{min}}
$$

**FLINT and Cantera differ outside the fit.** The polynomials soon give meaningless values there. Cantera evaluates them all the
same. FLINT keeps the pressure at the limit of the fit, and continues $\ln k_f$ in temperature as a straight line in $1/T$,
like an Arrhenius law. Inside the fit the two agree.

## References

[1] Kee, R. J., Coltrin, M. E., and Glarborg, P. *Chemically Reacting Flow: Theory and Practice*. John Wiley & Sons, 2003.

[2] Lindemann, F. A., et al. "Discussion on 'The Radiation Theory of Chemical Action'." *Transactions of the Faraday
Society*, vol. 17, 1922, pp. 598-606.

[3] Troe, J. "Predictive Possibilities of Unimolecular Rate Theory." *The Journal of Physical Chemistry*, vol. 83, no. 1,
1979, pp. 114-126.

[4] Gilbert, R. G., Luther, K., and Troe, J. "Theory of Thermal Unimolecular Reactions in the Fall-off Range. II. Weak
Collision Rate Constants." *Berichte der Bunsengesellschaft für Physikalische Chemie*, vol. 87, 1983, pp. 169-177.
