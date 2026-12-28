# Chemical equilibrium

FLINT finds the composition and the temperature that a gas reaches if it reacts to the end in a closed, insulated box: its
internal energy and its volume don't change. This is often called a UV problem. The solver is taken from NASA's CEA [1,2].

## The problem

Among all the compositions with the same atoms, the same energy and the same volume, equilibrium is the one with the largest
entropy

$$
S = \sum_j n_j \left[s_j^\circ(T) - R_u \ln\frac{x_j\,p}{p^\circ}\right]
$$

where $n_j$ are the moles of the species, $x_j$ their mole fractions, $s_j^\circ$ their standard entropies and $p^\circ$ the
standard pressure. Three conditions must hold:

$$
\begin{aligned}
\sum_j a_{ij}\,n_j &= b_i \quad\text{for each element } i \\
\sum_j n_j\,\big[h_j^\circ(T) - R_u T\big] &= U \\
R_u T \sum_j n_j &= p\,V
\end{aligned}
$$

where $a_{ij}$ is the number of atoms of element $i$ in species $j$, and $b_i$, $U$ and $V$ are given by the initial state.

At the maximum, the chemical potential of each species is a sum of contributions from its atoms:

$$
\frac{\mu_j}{R_u T} = \sum_i \pi_i\,a_{ij}, \qquad
\frac{\mu_j}{R_u T} = \frac{h_j^\circ}{R_u T} - \frac{s_j^\circ}{R_u} + \ln\frac{x_j\,p}{p^\circ}
$$

There is one unknown $\pi_i$ per element. As there are far fewer elements than species, this makes the problem small.

## How it is solved

The solver uses Newton's method on the logarithms of the moles and of the temperature, so that both stay positive. At each
step:

1. It solves a linear system for the $\pi_i$ and the change of $\ln T$. The system has one equation per element and one for the
   energy.
2. It gets the change of each species from

    $$
    \Delta \ln n_j = \sum_i a_{ij}\,\pi_i + \left(\frac{h_j^\circ}{R_u T} - 1\right) \Delta \ln T - \frac{\mu_j}{R_u T}
    $$

3. If the changes are too large, it reduces them all by the same factor.

It stops when no species has more than 5e-6 of the total moles left to gain or lose, $\ln T$ changes by less than 1e-4, and the
elements are conserved. If this takes more than 50 steps, it gives up and
[reports it](../user/api.md#chemical-equilibrium).

The first guess is the initial state itself. A species that isn't there starts from a mole fraction of 1e-12, because the
logarithm of zero doesn't exist.

The temperature can't leave the range of the thermo tables, so a very energetic mixture may have no solution there.

## References

[1] Gordon, S., and McBride, B. J. *Computer Program for Calculation of Complex Chemical Equilibrium Compositions and
Applications. I. Analysis*. NASA Reference Publication 1311, 1994.

[2] McBride, B. J., and Gordon, S. *Computer Program for Calculation of Complex Chemical Equilibrium Compositions and
Applications. II. Users Manual and Program Description*. NASA Reference Publication 1311, 1996.
