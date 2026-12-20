# Exchange-cluster checks and diamond equilibration

Run from general/ with C++17, Python 3, NumPy and SciPy. Use a scratch checkout to avoid overwriting archived data. Run times are process CPU times with concurrent jobs. No timing calibration between batches was applied.

    make CXXFLAGS="-O3 -march=native -std=c++17"
    export OPENBLAS_NUM_THREADS=1
    sh cluster/check.sh
    WORKERS=3 python cluster/survey.py >cluster/survey.csv
    ONLY=fermion FIRST=7 SEEDS=48 EXTRA=1 WORKERS=3 python cluster/survey.py >cluster/fermion.csv
    export SAVE=cluster/traces
    for mode in path global cluster
    do
        FIRST=41 COUNT=1 python cluster/periodic.py "$mode" 3000 1 16 5 64 1 >cluster/"$mode".csv
    done
    FIRST=51 COUNT=4 WORKERS=3 python cluster/periodic.py repeat 4000 1 8 10 64 1 >cluster/repeat.csv
    FIRST=61 COUNT=4 WORKERS=6 python cluster/periodic.py confirm 6000 1 8 10 64 1 >cluster/confirm.csv
    python cluster/report.py survey.csv fermion.csv
    python cluster/diagnose.py
    python cluster/summary.py

The archived baseline uses parent 7065b42. The initial cluster, global, small-system survey and repeat runs preceded the addition of the fallback for unmatched displacements. All use full maps. The confirmation and check.sh runs use the final code.

## Correctness

The fixed-time test enumerates 64 closed configurations of an asymmetric four-spin example. It draws 500000 independent inputs with exact normalized weights computed on this set and measures both directions of each transition. Pairs with at least 50 total observations are included. The maximum absolute directional imbalance divided by the square root of the pooled count was 2.73 over 96 pairs. Adding a spectator to the amplitude forced the two parts together for this event sequence, giving zero partial flips and a maximum imbalance of 1.61 over 32 pairs. This also illustrates how conservative joins can immobilize a system. See check.log for the equilibrium output-frequency checks, rigid-graph fallback energy, and two-spin sign test.

The independent small-system survey uses six seeds per arm, 2500 warmup sweeps, 12000 production sweeps and 40 ordinary attempts per production sweep. Add one random trajectory draw every five sweeps for Ising, fermions and bosons, or every two sweeps on the open diamond. The second arm adds one cluster draw at the same interval. The error estimate is the sample standard deviation of chain means divided by the square root of the chain count.

| Cluster arm | β | Energy | Seed SE | Difference from ED in SE |
|---|---:|---:|---:|---:|
| Ising ring | 2 | −6.37584 | .01671 | −.23 |
| Canonical fermions, open chain | 3 | −2.12971 | .00381 | 4.13 |
| Truncated bosons | 2 | −2.06121 | .00980 | .45 |
| Open diamond per vertex | 4 | −.07688 | .00189 | −.30 |
| Open diamond per vertex | 16 | −.17086 | .00137 | −1.10 |
| Fermions, 48 additional seeds | 3 | −2.14244 | .00215 | 1.40 |

The six-seed fermion discrepancy motivated the independent 48-seed batch. Exact energy is −2.14544752. The anomaly did not persist at the original significance. The data give no evidence for a universal speedup. For example on the open diamond at β=16 the mean energy autocorrelation estimate increased from 6.32 to 6.84 recorded visits.

## Periodic dressed diamond

The benchmark uses the original 4×4 periodic graph, 80 physical spins, J₂=1.7, x=.16 and β=64. The code discovers 75 nonidentity involutions in 2683 search nodes. Each batch comprises three odd seeds starting in a columnar configuration at q=672 and three even seeds with an empty word. Every sweep has one standard attempt. The first comparison uses 16 trajectory draws followed by zero, one forced global, or one unrestricted cluster draw. The independent repeat and confirmation use eight trajectory draws and four unrestricted cluster draws. There is no preliminary warmup. The analysis uses the final half of the recorded closed visits, shortened to a common even length. Quarter CSVs include transients and repeat the total chain CPU time on each row.

Count a decorated edge when the dressed root label differs from 1. Density is the fraction of counted edges. X and Y are horizontal and vertical staggered sums divided by 16. The squared order proxy is X²+Y². This is a root-basis diagnostic. For an invariant check form four counts by separating horizontal edges by starting x parity and vertical edges by starting y parity. The 4×4 torus is a four-dimensional cube graph because each four-cycle is a two-dimensional cube. The four edge classes are its four coordinate directions. They are intrinsically defined by the transitive closure of being opposite edges in a four-cycle. Every graph automorphism permutes them. Thus the population variance of the four counts divided by 16 (anis) is invariant under global exchanges, even those beyond ordinary square-lattice symmetries. The pairs diagnostic counts unordered pairs of occupied incident edges per original vertex.

Reported R-hat is the larger of rank-normalized split R-hat and the same statistic folded around the pooled median. Ties have average ranks. The 1.01 threshold is a screening criterion. A passing value cannot exclude a mode missed by every chain.

| Schedule | Seeds | CPU s/chain | X | Y | X²+Y² | anis | q |
|---|---|---:|---:|---:|---:|---:|---:|
| Path, 3000 | 41–46 | 68.93 | 1.5335 | 1.8546 | 1.4501 | 1.3014 | 1.0093 |
| Global, 3000 | 41–46 | 81.34 | 1.0379 | 1.0268 | 1.1640 | 1.2734 | 1.0073 |
| Cluster, 3000 | 41–46 | 79.23 | 1.0023 | 1.0033 | 1.0102 | 1.0112 | 1.0079 |
| Repeat, 4000 | 51–56 | 74.35 | 1.0012 | .9999 | 1.0003 | 1.0006 | 1.0098 |
| Confirm, 6000 | 61–66 | 105.12 | 1.0007 | 1.0009 | 1.0014 | .9997 | 1.0079 |

At identical sweep count, the cluster update costs about 15% more CPU than the path baseline here. Partial exchanges occurred on 17249/18000 draws in the 3000-sweep comparison. Whole-system exchanges alone leave strong chain dependence in the invariant diagnostic. The single-cluster schedule narrowly missed the screen. With four draws, all eight diagnostics passed in each independent batch. See rhat.log for per-seed means and summary.log for the two start groups.

The squared order proxy was .05032 ± .00091 in the repeat and .05092 ± .00144 in the confirmation, using the standard error over six independent chain means per batch. In the confirmation the columnar and empty groups gave .05081 and .05102. The shifted energy per original vertex was −.19627 ± .00043. Initialization dependence in the order proxy is substantially reduced at this parameter point. These are finite-size diagnostics with limited seeds. No thermodynamic phase or scaling conclusion follows. The extra cube symmetries make it particularly important to test larger tori.

With both new cluster flags disabled, the signed example at β=1.25, seed 83, 300 warmup, 3000 production sweeps, five attempts, ten bins and checks every 50 steps gave 564 recorded visits identical in all 15 numeric columns to the parent binary.
