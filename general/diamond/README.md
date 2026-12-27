# Diamond equilibration experiments

Build and run from general/ on dev/diamond-equilibration. The parent was dev/conditional-roots at 9676c7f. The model has Heisenberg exchange 1 from each monomer to both spins of an incident dimer, intradimer exchange 1.7 and a staggered dimer field λ times the difference in the two dimer spins' z components. All energies include +3J₂/4 per dimer. The main runs have λ=0.16. Each dimer is diagonalized once. Its labels are m=-1, lower zero, upper zero and m=+1, in this order. A phase choice gives negative hopping amplitudes. The trace sums all magnetizations.

## How to run

    make
    g++ -std=c++17 -O2 -o testmix diamond/test.cpp
    ./testmix
    export OPENBLAS_NUM_THREADS=1
    python3 diamond/exact.py
    python3 diamond/bound.py
    python3 diamond/bench.py > diamond/open.csv
    python3 diamond/bench.py repeat > diamond/repeat.csv
    python3 diamond/bench.py 64 300 600 4 > diamond/cold.csv
    python3 diamond/bench.py 64 0 400 4 > diamond/starts.csv
    python3 diamond/bench.py 64 0 1600 6 > diamond/long.csv
    python3 diamond/report.py

Python needs NumPy and SciPy. Set WORKERS to adjust concurrent chains. Timing is machine dependent. The long runs include the prefixes in starts.csv for shared seeds. Do not pool them. Periodic command arguments are beta, thermal sweeps, recorded sweeps and number of seeds. Use a multiple of 20 recorded sweeps. Zero thermal sweeps selects the high-order initialization on odd seeds. All other starts have an empty string. Odd seeds have a horizontal columnar root and even seeds a Néel monomer root with lower-zero dimers.

## Kernels

The new switches are opt-in, independent of the legacy move menu. The inherited conditional roots are described in [the roots notes](../roots/README.md). Each sweep applies any scheduled root updates, then optional closed-word moves in the order below, then exchange. The supported worm is inside the regular step menu. The extra move period is --mix-every (default 1). The sign or phase stays in the estimator.

* --root_hb and --block_root_hb perform full or block conditional draws. --root_average changes measurement only. The average arm uses spectator averaging with the unchanged baseline chain.
* --supported-worm uses p(t|z) proportional to the modulus of the outgoing amplitude above the sampler cutoff. Append uses minus log p in the proposal ratio and retraction uses plus log p at the predecessor. A dead end gives a null append. Include worm in --moves.
* --bridge K selects a uniform nonwrapping K-hop window and enumerates paths with both endpoints fixed. Gumbel selection uses the entire absolute PMR weight, including the divided difference with all exterior nodes. --bridge-budget (4096 by default) counts label probes. Exhaustion discards the whole draw. Every member of that conditional has the same cap decision. Enumeration can be expensive.
* --composite proposes two template completions without tracing the intermediate. For each edit the auxiliary reverse uses the inverse template and the complementary length. The ratio is the forward eligible-window count times the number of insert orderings divided by the reverse count times the number of removed orderings. Add both log ratios and test only the final weight. A failed edit is a self loop.
* --weighted-refresh chooses a group uniformly, keeps its ordered complement and changes the group count by a symmetric uniform integer in [-2,2]. Negative counts reject. The next complement label has rate equal to its modulus times remaining complement count. Each available group label has rate equal to its modulus times remaining group count divided by group size. Dead ends and failed closure reject. Replay of the old word gives the reverse probability because group membership fixes the interleaving. The full weight and reverse/forward proposal ratio enter acceptance. The original Poisson refresh remains available separately. Use --groups labels for small inverse groups.
* --euler-tour treats each state-to-state hop occurrence as an edge. Wilson walks on outgoing edges give an in-tree rooted at the fixed start. All such trees have equal probability since the product of inverse outdegrees is fixed. Shuffle the outgoing edges with tree edges last, including an unrestricted shuffle at the root. The last-exit bijection gives uniform rooted labeled tours. Forgetting identical occurrence IDs has constant multiplicity. Every tour preserves the amplitude product and the energy multiset including the repeated root. It cannot by itself change occupations integrated over the tour.
* --pt-file FILE lists auxiliary slots in ladder order after the target, one positive beta and one spec path separated by whitespace per line, relative to the working directory. Supply specs with different λ to temper the coupling. Use the same component layout and ordered displacement labels. Each slot has its own Hamiltonian. Both cross weights are replayed in the receiving models including sector tests. Only closed pairs swap, first even then odd bonds. --pt-every schedules exchanges (default 1) and --pt-steps sets local steps per auxiliary between them (default 40). Auxiliaries run the regular menu including any supported worm with fixed initial mu. Conditional roots and extra closed updates apply only at the target. A target round trip tracks the original slot-zero walker to the far end and back.

--initial-word reads whitespace-separated zero-based compiled label IDs for the target. The code checks support and closure. --state-series writes sweep, order and root coordinates on closed measurement visits. The mix counters record attempts, changed words and cap failures, or eligible exchanges, accepted exchanges and skipped open pairs. Counters include warmup. An exchange can succeed between identical configurations. Timings cover production including auxiliary work.

## Validation and separate benchmarks

test.cpp compares conditional probabilities, pairwise flows and two exact tour histograms, including a graph with multiple trees. It also checks a sector where every single triangle completion from aa has zero weight but two edits can reach bb. Fixed-seed sampling tests have finite tolerance and supplement the algebra. The root cache now reuses energies only when each affected diagonal summand agrees individually. A zero net local change could previously fail the bitwise full-trace test through rounding.

exact.py diagonalizes the 12 physical spins in magnetization sectors, independently of the dressed generator. Exact E per vertex and total M² are -0.07631195 and 0.510430 at beta 4, and -0.16935248 and 0.038423 at beta 16. Each arm adds one kernel to the default menu, except hybrid, which combines the block draw, supported worm, bridge, composite, weighted refresh, tour and exchange. All use fixed mu=1. Open runs have 4000 thermal and 20000 production sweeps with 40 production steps, six seeds per arm per temperature. Global draws run every 20 sweeps, block draws every five. Bridges have length two. Four replicas follow the coupled path in bench.py. Results below give between-chain standard errors and mean production CPU milliseconds per target sweep. The autocorrelation diagnostic uses closed energy visits. It is insensitive to unvisited sectors.

| Arm | E/vertex at 4 | E/vertex at 16 | ms at 16 | Energy tau at 16 |
|---|---:|---:|---:|---:|
| Baseline | -0.07466 ± .00385 | -0.17189 ± .00333 | .082 | 37.3 |
| Global root | -0.08011 ± .00468 | -0.17349 ± .00339 | .089 | 37.7 |
| Block root | -0.07401 ± .00357 | -0.17458 ± .00470 | .100 | 35.4 |
| Spectator estimator | -0.07453 ± .00379 | -0.17189 ± .00333 | .150 | 37.3 |
| Supported worm | -0.07672 ± .00130 | -0.17325 ± .00239 | .094 | 32.0 |
| Bridge | -0.07696 ± .00254 | -0.17323 ± .00231 | .236 | 30.0 |
| Composite | -0.07360 ± .00141 | -0.17083 ± .00368 | .082 | 29.1 |
| Weighted refresh | -0.07703 ± .00319 | -0.17182 ± .00278 | .100 | 31.8 |
| Euler | -0.07376 ± .00091 | -0.16977 ± .00452 | .245 | 31.9 |
| Exchange | -0.07756 ± .00239 | -0.16693 ± .00306 | .345 | 27.9 |
| Hybrid | -0.07635 ± .00119 | -0.16780 ± .00285 | .727 | 20.6 |

At beta 16 the supported worm raised append acceptance from 1.89% to 3.27%. The weighted refresh changed 4276/125985 words. Composite changed only 59/119067. Euler changed 120020/121850 but preserved the history graph. The hybrid reduced energy autocorrelation yet cost about 8.9 times as much per sweep. These short runs do not establish a CPU efficiency gain. The worst incremental check over the 132 chains was 3.2e-14.

The three initial deviations above 2.5 between-chain standard errors were repeated with seeds 11 through 22, 8000 warmup and 40000 production sweeps. The new beta 4 composite M² was 0.51131 ± .00338 and Euler E was -0.07699 ± .00145. At beta 16 bridge M² was 0.03345 ± .00700. See repeat.csv for all repeats.

## Periodic 4 by 4 test at beta 64

The lattice has 16 monomers and 32 dimers. rho is the fraction of dimers outside the lower zero state. psi2 uses the squared horizontal and vertical staggered sums of that indicator divided by 16 squared. These are root observables in the dressed basis. Both starts have total magnetization zero initially. Periodic runs use 80 target steps, extra updates every 20 sweeps and exchange every five. Auxiliary replicas start with empty words in every experiment.

An independent equilibrium bound follows from a product of ground states on a perfect matching of tetramers and the lower zero state on every remaining dimer. The latter has zero total spin expectation, so the omitted couplings have zero expectation. Per vertex the trial energy is half the isolated tetramer energy plus 1.5 times the remaining dimer energy, or -0.18568553. The variational free-energy bound and S/N ≤ 5 log 2 give E/N ≤ -0.13153340 at beta 64. This is a one-sided test. Satisfying it cannot certify convergence.

In cold.csv both starts use empty words and only their roots differ. With 300 thermal sweeps and 600 recorded sweeps the hybrid averaged -0.07005 and -0.07276. Their apparent agreement is misleading given the bound. For the stronger stress test, seed.py interleaves four-hop cycles on the eight matching edges, starting at order 672. These are legal initial conditions, with no claim of equilibrium. starts.csv and long.csv include transients by design.

The extended diagnostic has three seeds per start and arm, each with 1600 sweeps including the transient. Between-seed scatter does not measure initialization bias.

| Arm and start | E/vertex | Mean order | rho | psi2 |
|---|---:|---:|---:|---:|
| Baseline empty | -0.08371 | 152.2 | .04781 | .00682 |
| Baseline columnar | -0.18794 | 749.7 | .24932 | .24832 |
| Hybrid empty | -0.07398 | 124.5 | .04160 | .00493 |
| Hybrid columnar | -0.18769 | 753.4 | .24967 | .24873 |

The hybrid had 387/932 eligible target swaps and 18 tagged round trips from the empty starts. The columnar runs had 0/874 target swaps. There the bridge changed 120/238 windows and the tour changed 220/238 words, but neither changes expansion order. Composite and weighted refresh each changed 0/238. The auxiliaries all started at order zero, so this test includes a large initial overlap mismatch. It establishes failure on this budget and schedule. It cannot exclude success with a different ladder or establish an ordered phase.

The next test should initialize the entire ladder in each basin with orders scaled to beta, measure adjacent order and energy histograms, and extend the ladder to a point where both histories interconvert. A physical move worth testing is a joint four-edge plaquette update of the root and the incident operator subsequences, allowing order changes. Require agreement between starts in energy, density and staggered correlations before finite-size scaling.
