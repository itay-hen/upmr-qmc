# Resampling an entire block trajectory in UPMR

The optional update in [trajectory.hpp](../trajectory.hpp) draws a temporary time assignment for a closed PMR word, resamples one or more blocks over the entire imaginary-time circle, then discards the times. The PMR estimators and phase convention are unchanged. The update has no geometry, spin type, preferred covering or target expansion order as input.

From general/ after make, add the following flags to a standard finite-temperature run.

    --path-hb --path-cap 16 --path-steps 32 --path-every 1 --path-slack 1

The defaults with --path-hb are dimension cap 16 (allowed range 2 to 128), one random block with replacement per invocation, every sweep and positive slack 1 in energy units. Slack controls the number of virtual events. A larger value makes the grid finer at greater cost. Open worm configurations pass through unchanged. Keep the ordinary updates for connectivity. No mixing bound is implied.

## Construction and balance

1. The displacement supports and the unions of intersecting pairs of supports are enumerated once. Keep distinct inclusion-maximal candidates within the cap on the product of local dimensions. For each block, group labels by their restriction to the exterior. Use all strings in each compiled amplitude, including their Jordan-Wigner dependencies. A label with empty restriction is internal. A singleton exterior class acting as a scalar independent of the block can be retained without a transfer multiplication.
2. For a closed word of order q, its absolute divided-difference factor is the integral of exp(−Σ Eᵢ tᵢ) over q+1 nonnegative durations summing to β, with the last duration fixed by the sum. Both endpoint entries count. Let h be a minimum-energy index and rᵢ = Eᵢ − Eₕ + a. Choose a positive shift by solving Σ 1/rᵢ = β approximately. Independently draw the nonpivot durations from exponentials with these rates. For a positive residual tₕ accept with probability exp(−a tₕ), otherwise repeat. The accepted density is proportional to exp(−Σ rᵢ tᵢ), giving the desired law since the shift adds a constant to the exponent. Any positive shift suffices for correctness. For q=0 the only duration is β.
3. Fix the exterior trajectory, including jump times and exterior displacements. Write E = Eout + e, where e contains diagonal strings depending on the block. In each exterior interval choose c = max over block states of e + slack. Add an independent Poisson process of virtual events at instantaneous rate c − e along the old path. The survival probability cancels the state-dependent Boltzmann exponential, leaving exp(−∫(Eout + c)dt), fixed given the exterior. Forget which internal events were virtual.
4. At a grid point internal to an interval use a transfer matrix with diagonal c − e and an edge for each internal label of weight |D| at its source. At a boundary include every label with the recorded exterior displacement with its own |D|. Here D is the sum of the strings of the full label, before taking the modulus. Ordered times need no factorial. The conditional density is the product of these edges subject to closure and the sampler's root-sector constraint. Compute the diagonal of the transfer product, sample the root with those weights, propagate from that root again, and sample predecessor edges backwards. Delete virtual events. The exterior state advances even at omitted scalar boundaries.
5. At fixed exterior, grid augmentation followed by conditional redraw has stationary flow between two interiors equal to the integral of the grid marginal times the product of the two conditional probabilities. This is symmetric. The state-independent random mixture of blocks is reversible, as is a fixed power of that mixture. Integrating out conditional times preserves this symmetry on closed words. Extending by identity on open words preserves the worm measure. Composing with other invariant moves preserves stationarity. The retrace restores the full PMR phase. This samples the absolute ensemble and leaves any residual sign problem in the estimator.

### Cost and limits

For dimension d, g retained grid events including boundaries, and K total nonzero transfer edges counted with multiplicity across the grid, transfer and traceback cost O(d K + g d² + d²) arithmetic and O(g d + d²) workspace in addition to the path and matrix cache. Each draw also scans q events, paying the model-dependent state, cache-key and amplitude evaluation costs. Cache misses enumerate d sources and the relevant labels. Cache entries are cleared between draws if more than 256 have accumulated. A single draw can temporarily exceed that count. The expected virtual count at fixed input is the integrated virtual rate. For bounded local energy range Δ it is at most β(Δ + slack).

The timing lift costs O(q+1) per trial after a fixed number of linear bisection passes. Its success probability is the density of the sum of all independent exponentials at β divided by rₕ (integrate out the pivot). For equal energies this is exp(−q−1)(q+1)^q/q!, of order 1/√(q+1). The lift is shared across all path steps. The usual PMR trace and kernel refresh are additional. The rejection and Poisson counts have unbounded tails. Transfers use scaled doubles and the parent 1e−14 amplitude cutoff. Extremely disparate paths can underflow even with normalization. The cap limits local dimension, not the number of possible exterior environments.

### Optional temperature exchange

    --path-replicas 32 --path-hot 6 --path-rounds 4

This requires --path-hb and a hot inverse temperature strictly between 0 and the target β. Use one ladder at a time. With n replicas including the target, initialize the extra slots with empty words and the model root. At each invocation lift the target once, then repeat random block draws (--path-steps per slot) and even/odd neighbor exchanges for the specified number of rounds. Only slot zero returns to PMR. The other slots retain timed paths. For normalized times the density contains β^q exp(−β Ebar), with Ebar the time-averaged diagonal energy. The log exchange ratio for inverse temperatures b and c is

    (q_c − q_b) log(b/c) + (b − c)(Ebar_b − Ebar_c).

Rescale event times to the receiving interval. Each exchange satisfies balance and the ordered schedule preserves the product measure. The trip counter tracks only the initial cold tag moving cold to hot and back. Pair acceptances alone do not establish equilibration.

## Tests

From general/ with a C++17 compiler, Python, NumPy and SciPy, redirect outputs to a scratch location if retaining the recorded data.

    make
    g++ -O2 -std=c++17 trajectory/test.cpp -o testpath
    ./testpath
    export OPENBLAS_NUM_THREADS=1
    WORKERS=3 python trajectory/survey.py >trajectory/survey.csv
    python trajectory/periodic.py >trajectory/periodic.csv
    python trajectory/periodic.py long 2400 1 32 20 64 1 >trajectory/long.csv
    FIRST=11 python trajectory/periodic.py matched 1600 80 0 5 64 1 >trajectory/matched.csv
    export SAVE=trajectory/traces
    FIRST=11 python trajectory/periodic.py replicate 3000 1 32 5 64 1 >trajectory/replicate.csv
    FIRST=21 CHAINS=4 WORKERS=4 python trajectory/periodic.py ladder 300 1 3 3 64 1 >trajectory/ladder.csv
    FIRST=31 python trajectory/periodic.py extended 9000 1 32 30 64 1 >trajectory/extended.csv
    python trajectory/report.py survey.csv periodic.csv long.csv matched.csv replicate.csv ladder.csv extended.csv
    python trajectory/diagnose.py
    python trajectory/budget.py

The two-state test checks the conditional dwell mean and a pair of forward and reverse integrated transition probabilities against the analytical ratio. The second test compares the mean sign of a frustrated two-spin Hamiltonian with Tr exp(−βH) / Tr exp(−βHabs), where Habs has negative absolute off-diagonal elements. Both paths passed, including the ladder. See test.log.

The survey uses six seeds per arm, 2500 warmup and 12000 production sweeps, 40 ordinary attempts per production sweep, fixed worm multiplier 1. One extra draw occurs every five sweeps for Ising, canonical fermions and truncated bosons, every two for the open diamond. The largest discrepancy of any arm mean from exact energy was 1.60 standard errors using the seed scatter. Maximum reported weight-check deviation was 7.05e−15. The table gives mean energy autocorrelation times in recorded closed visits and CPU milliseconds per production sweep. The short-chain estimates are descriptive.

| System | β | τ ordinary | τ hybrid | ms ordinary | ms hybrid |
|---|---:|---:|---:|---:|---:|
| Six Ising spins | 2 | 2.10 | 2.06 | .0454 | .0467 |
| Six fermion sites, N=3 | 3 | 2.17 | 1.64 | .0361 | .0335 |
| Three boson sites, cutoff 2 | 2 | 1.38 | 1.39 | .0171 | .0168 |
| Open diamond, 12 spins | 4 | 10.89 | 3.22 | .0332 | .0438 |
| Open diamond, 12 spins | 16 | 26.22 | 6.32 | .1145 | .1764 |

At β=16 the open diamond energy per original vertex was −0.16996 ± 0.00119 versus −0.16935248 exact. The ratio of τ times cost per closed visit suggests a factor of about 2.7 for energy. There is little evidence for a gain on the Ising or boson examples.

## Periodic diamond transients

The diamond generator is used only by the benchmark. We use 4×4 original vertices (80 spins), J₂ = 1.7, x = 0.16, β = 64, and the shifted energy per original vertex. There are 32 discovered blocks of dimension 16. Even seeds begin with an empty word in the staggered monomer state with lower dimer levels. Odd seeds start in a horizontal columnar state with q=672. Each edge is counted when its root label differs from the lower level 1. Density is the fraction of counted edges. X and Y are alternating horizontal and vertical counts divided by 16, with signs alternating in the corresponding direction. The squared order proxy is X² + Y². These are dressed root-label diagnostics.

There is zero warmup here by design. The CSV files report quarters of recorded closed visits. CPU seconds are for a whole chain, repeated in each row. Mode matched uses 80 conventional attempts per sweep for 1600 sweeps. Mode replicate uses one conventional attempt and 32 block draws for 3000 sweeps. Seeds 11–16 are shared by the two modes. For a rough fixed-cost comparison, budget.py uses the baseline chain's full CPU time and the hybrid chain's mean CPU time per sweep to truncate the latter, retaining its final quarter within that budget. This assumes a uniform hybrid cost over time. Only 9–11 retained samples per empty-start hybrid trace enter this comparison. The CPU budgets differ substantially by start.

| Start | Mean CPU s | Update | E | q | Density | X² + Y² |
|---|---:|---|---:|---:|---:|---:|
| Empty | 6.8 | Ordinary | −.10319 | 215.4 | .0706 | .0101 |
| Empty | 6.8 | Hybrid | −.19403 | 636.0 | .2114 | .0669 |
| Columnar | 58.0 | Ordinary | −.20992 | 761.6 | .2492 | .2479 |
| Columnar | 58.0 | Hybrid | −.19740 | 642.6 | .2199 | .0814 |

After 2400 sweeps with the hybrid schedule, the first six seeds gave last-quarter squared order means .0526 and .0384 for empty and columnar starts. At 3000 sweeps the independent seeds 11–16 gave .0242 and .0865, respectively. Apparent agreement in a single batch is unreliable. The timed ladder used 32 replicas spanning β=64 to 6, four rounds per sweep and three block draws per slot per round. Four runs of 1200 rounds each gave zero tagged round trips despite swaps on every link. We have no evidence of a benefit from this schedule.

The convergence diagnostic takes the maximum of rank-normalized and folded rank-normalized split R-hat on the last half of each independent trace, dropping excess first records to equalize split lengths. It uses average ranks for ties. Values near one are necessary evidence in these tests but cannot rule out modes missed by all starts.

| Sweeps | Seeds | E | q | Density | X | Y | X² + Y² |
|---|---|---:|---:|---:|---:|---:|---:|
| 3000 | 11–16 | 1.0035 | 1.0028 | .9999 | 1.6968 | 1.4244 | 1.3568 |
| 9000 | 31–36 | .9996 | 1.0002 | 1.0025 | 1.3502 | 1.5371 | 1.3461 |

The two groups in the 9000-sweep test gave almost identical last-quarter mean squared order (.04792 and .04793), yet individual last-quarter means ranged from .0203 to .0927. Signed components and the magnitude both retain slow modes. The update substantially reduces initialization bias in energy, order of expansion and density. These data cannot establish equilibrium dimer order or a phase boundary.

The archived runs preceded the final guards on nonadvancing virtual-event times and the stale-kernel flag for nonstandard kernel combinations. The standalone test reproduced its log after these edits. A signed two-spin smoke test with each of dds, opitz and gbh gave weight-check deviations below 8e−16. With the feature off, a 3000-sweep comparison against parent 1973f09 on signed.spec (β=1.25, 300 warmup, five production steps, ten bins, seed 83, check every 50 attempts) reproduced the 564 recorded visit indices, signs, orders and energies. The largest difference across all series columns was below 1e−15.
