# How the times were measured

You need this page if you want to judge the [timings](performance.md), or repeat them.

## One time is the mean of 21 runs

A single run is a poor measure. The number of steps of an implicit solver jumps with a tiny change of the initial state, and
the ratio of two single runs can change by up to 50%. So each time is the mean over 21 initial temperatures, from that of the case to
4% above it.

Each run was done in two ways: in one call of the integrator, and split into 100 calls. In the second, the integrator starts
again at each call, as in a flow solver that alternates transport and chemistry.

## Machines and software

We used one core of three machines: an Intel Xeon Gold 6248R, an Intel Xeon Gold 6342 and an AMD EPYC 9474F.

On each one we compiled SUNDIALS, Cantera 3.2, OSLO, FLINT and the test programs with GCC 13.3 and the same flags,
`-O3 -march=native`. FLINT and Cantera link the same SUNDIALS and use the same dense solver, inside CVODE. The relative tolerance is 1e-7
or 1e-5, and the absolute tolerance 1e-12.

The absolute tolerance matters. At 1e-7, a run in one call steps over the ignition of Gerlinger and Pelucchi, and its time
means nothing.

## Repetitions

We started every program 20 times on each machine. In each of these rounds, the programs of a mechanism ran one after the
other on the same core, in random order. The time of a program is the least of 5 batches, and its ratio to Cantera is the
median over the rounds. So many starts are necessary because some programs are 10–20% slower in about one start out of ten,
even at the same clock.

The machines are shared with other users. A program started only on an idle core, after one second of warm-up. We repeated it
if other programs took more than 1% of the core, or if the clock was more than 3% below the usual one. Of 8400 measurements,
12 stayed disturbed and were left out.

A run counts only if it ends at the temperature of the reference solution, and a time only if all its 21 runs do. Two entries of
the tables are missing:

- WD has no general procedure, because its input files don't have the reaction orders.
- Cross has no times in one call at 1e-5, because there the integrator of Cantera's reactor fails.

## Uncertainty

From the scatter of the 20 rounds, the 95% interval of a ratio is typically ±0.8% on the Xeon 6248R, ±0.6% on the Xeon 6342 and
±0.4% on the EPYC. The worst is ±2.3%.

The clock of the Xeon 6248R moves between 3.5 and 4.0 GHz with the load of the machine. If we count processor cycles instead of
time, its ratios change by 4% at most, and those of the other two by less than 2%.

The machines differ from each other by more than this: 10% as a median and 31% at most. This is not noise. It comes from the
processor and from the code compiled for it, and it's why the tables give the range of the three.

## Compiler flags

By default, FLINT and Cantera are not compiled alike. Cantera uses `-O3`. FLINT adds `-march=native`, `-funroll-loops`,
`-finline-functions`, `-ffast-math` and `-fomit-frame-pointer`. For a fair comparison we gave both the same flags, and then
repeated the runs with 100 calls with the default flags of each. This is how much the ten mechanisms changed:

| Machine | Time of Cantera's reactor | FLINT / Cantera | Median |
|---|---|---|---|
| Xeon Gold 6248R | -1% to +15% | -13% to +14% | -1% |
| Xeon Gold 6342 | +1% to +11% | -12% to +8% | -2% |
| EPYC 9474F | -1% to +10% | -10% to +5% | -1% |

Single ratios move, but on the whole the comparison stays the same.

Cantera also builds its library as position-independent code, which stops the compiler from inlining some functions. With
`-fno-semantic-interposition`, which allows it, Cantera's reactor becomes 0–3% faster on the EPYC.

## If you repeat them

The runs with the analytical Jacobian need an OSLO newer than 1.1.2. Up to that release, its CVODE interface ignores the
Jacobian. We used the development version that follows 1.1.2.

The commands are in [Testing](../development/testing.md#timings).
