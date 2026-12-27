# Conditional roots in general UPMR

Run in general/ with a C++17 compiler. All mechanisms are off by default. None changes the original move menu, even with --moves all.

    make
    python3 roots/models.py
    ./upmr --spec specs/jc20 --beta 2 --root_hb --root_average --root-every 4 --measure-every 4
    ./upmr --spec specs/ising32 --beta 1 --block_root_hb --root-width 3
    ./upmr --spec specs/ising32 --beta 1 --block_root_hb --root-spectators --root_average

* --root_hb draws the complete root conditional on the **ordered** word. The older reroot_hb changes the cyclic cut.
* --block_root_hb draws a random connected or partly nonlocal subset, up to --root-width (default 4). Selection uses compiled supports, the word, and independent random choices. No proposal weighting by the current occupation.
* --root_average replaces phase and numerator measurements by conditional expectations. The ordinary ratio jackknife and specific heat construction then apply. Measurement alone consumes no chain RNG. The historical tau_int_E diagnostic divides individual measurements by their phase and can mislead in signed models. Use ratio influence series instead.
* --root-spectators modifies block draws and averaging, leaving global draws unchanged. Greedy independent sets exclude hop supports and all coordinates of moving diagonal terms. Their remaining factors may still couple through sector restrictions. A separate random stream chooses the measured set. Empty sets are legal identities.
* --root-every (default 1) schedules updates on multiples of this many sweeps in thermalization and production. Global precedes block. The original measurement schedule is independent and starts on the first sweep of each bin. Open worms are untouched.
* --root-budget (default 50000) bounds attempted transitions per contraction. An additional estimated 128 MiB limit covers node payloads, not total memory. If contraction fails, direct replay is allowed up to this many Cartesian tuples after pruning. Otherwise that update is an identity or that measurement uses the ordinary estimator. Check skipped. No incomplete partition sum is ever used.
* --root-series FILE writes the sweep and pre-ratio measurement vector on closed measured visits. Missing correlation entries are NaN. Choose a new path as this opens for overwrite.

The compiled graph includes Jordan-Wigner dependences and the union over interfering strings. Elimination follows input coordinate order. Conditional weights factor into departure moduli and the root Boltzmann factor before a final energy-profile correction. Each node carries charge, live assignments and ordered energy differences. Reverse draws use positive incoming masses. Moment propagation retains complex phases, the first two root-energy moments, diagonal insertions and single-hop observable ratios. Longer tails, correlations, susceptibilities and non-half-integral charge contributions use the replay backend. Bosons require the model's finite cutoff. Use only valid conserved quantities and sectors preserved by H. An undeclared superselection sector is not inferred. The present code shares the original 1e-14 hop support convention.

## Reproduction

Use Python 3 with numpy, scipy and pandas on Linux. Commands below run from general/. Keep the bundled raw, repeat and excluded directories elsewhere to regenerate everything in a clean checkout. A completed JSON file causes run.py to resume past that chain. Use a fresh directory after changing models or options.

    bash roots/regress.sh
    OPENBLAS_NUM_THREADS=1 python3 roots/run.py
    OPENBLAS_NUM_THREADS=1 python3 roots/analyze.py
    OPENBLAS_NUM_THREADS=1 python3 roots/repeat.py

regress.sh enumerates every feasible word through length four in ten small fixtures and compares contracted moments with full replay, tests draws and incremental bookkeeping, and checks budget skips and the three kernels. The mixed and cancellation fixtures are tracked separately. The main suite uses four streams (1701 through 1704), common seeds between modes, seven concurrent single-process workers. Each raw/*.gz is a whitespace table. Its JSON sidecar contains argv, elapsed seconds, CPU seconds and peak resident KiB. Logs contain the native jackknife, cumulative attempt counts including warmup, kernel checks and conditional diagnostics. The archive's excluded/ holds the initial flux pilot missing winding updates. Reconstruct that pilot by removing sub,worm and --mu and using 20000 sweeps and 2000 thermalization sweeps. Never pool it with raw/.

Modes base, A, B and C are ordinary, global, average and global plus average. block and both use width three without and with global averaging. specA and specB are spectator draws and spectator averaging alone. The large-system sweep is a diagnostic stress test. Check R-hat and chain dispersion before interpreting any cost ratio.

summary.csv contains per-observable means, reference values, 500-visit batch SE, between-chain SE, rank and folded split R-hat maximum, sample variance of linearized ratio contributions, autocorrelation in measurement opportunities (half convention), ESS per wall second and projected cost in seconds for absolute SE 0.01. Cost gains divide baseline by candidate. Bootstrap limits resample batches at fixed times and are descriptive. Open flux visits contribute zeros to both ratio components. chains.csv preserves counts and timing per chain. repeat.csv uses six new chains with no series output, within-chain jackknife and between-chain variance estimates. It uses rounded native output. Never interpret ratios of near-zero variances as speedups.

No speed or ergodicity guarantee follows from exact conditional updates. Keep the original moves. The map-based engine can cost more than full enumeration on small dense examples. Cold global Ising words can exhaust the budget. Inspect skipped and the repeated-chain diagnostics before adopting any option.

### Additional checks

Run these after generating the survey. memory.csv supersedes Python worker RSS for memory comparisons. Its standalone launcher measures one full chain per arm and setting without trace output. The parent worker can inflate the RSS fields in chains.csv and summary.csv.

    g++ -std=c++17 -O2 roots/memory.cpp -o memory
    python3 roots/memory.py >memory.csv
    g++ -std=c++17 -O3 roots/star.cpp -o star
    python3 roots/star.py >star.log

The star experiment measures a single fixed two-flip word, with an independent one-dimensional quadrature reference. The final row intentionally exceeds the transition budget. Its zero placeholders indicate a skipped contraction. No failed contraction enters the main survey.
