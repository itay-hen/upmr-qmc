# Subgroup heat bath for UPMR

The update is implemented in [subgroup.hpp](../subgroup.hpp). It works in the original closed-word ensemble and uses temporary auxiliary variables. The only inputs from the Hamiltonian are the compiled displacements, domains, sector predicate, matrix elements and diagonal energies. No model geometry is needed.

Build and run from general/.

    make
    ./upmr --spec diamond/toy.spec --beta 1.25 --subgroup-hb --subgroup-cap 4 --subgroup-every 2 --check 100

The switch is off by default. The orbit size limit defaults to 16 and accepts 2 through 256. The period defaults to one sweep, independently of --mix-every. Pass --subgroup-single to consider cyclic generators alone. Combined runs perform scheduled root updates first, then the subgroup heat bath, other extra kernels and replica exchange. Only the target slot uses the new kernel. A scheduled visit to an open word is an identity. No fitting or production adaptation is involved. The summary counts closed calls, changes of configuration, root and order, the sum of absolute order changes, open skips and the number of forward series layers, including warmup. Use fixed --steps for matched comparisons.

## Automatic discovery

Embed the finite component domains in the direct product of cyclic groups of their sizes. A truncated boson uses the cyclic embedding only to project coordinates. Its physical transitions are still the original nonwrapping, cutoff-constrained ones. Distinct original labels remain distinct even if they coincide in the embedding.

For each compiled displacement, breadth-first closure from zero under addition generates its cyclic subgroup. Stop on encountering a new element beyond the size cap. Deduplicate by sorted element lists. Pair the retained generators whose nonzero coordinate supports intersect, close each pair and deduplicate again. A discarded oversized cyclic group cannot belong to an admissible larger subgroup. This is a heuristic search family. It omits higher-rank groups and disjoint pairs. An empty menu gives an explicit startup error. Choose uniformly from this fixed list. All decisions up to this point are independent of the sampled configuration.

## Conditional measure

Use a row-source convention. The state is a root and an ordered word, including multiplicity. Put $a_t(x)=|D_t(x)|$ in the code's source-state convention. The sampler uses the modulus of the ordinary PMR weight. The product phase including $(-1)^q$ stays in measurement. Different compiled labels are added after taking their individual moduli, while terms already combined into a single PMR label are summed coherently by the model.

For a fixed subgroup $K$ of size $d$, project the root to its coset and each displacement to the quotient, erasing all projected identities. Denote this skeleton by $Y$. It retains the ordered list of $r$ nonzero quotient displacements. Number its cosets from 0 to $r$, with repetitions allowed. Use identical coordinates in the first and last cosets. Restrict the initial index to the set $S$ of roots in the specified trace sector. Intermediate transitions follow the original Hamiltonian. As in the parent sampler, a conserved sector must be an invariant subspace for a sector-restricted simulation.

In layer $i$, let $A_i$ have diagonal $-E(x)$ and add an edge of weight $a_t(x)$ for every supported internal label from $x$ to $x+v_t$. In $B_i$ put all supported edges with the required next quotient displacement. Let $T$ be upper block bidiagonal with these diagonal and superdiagonal blocks. Then

$$
Z_Y=\sum_{h\in S} [\exp(\beta T)]_{(0,h),(r,h)}.
$$

**Proof.** Expand the exponential with the diagonal energy separated. An ordered sequence of physical edges fixes all visited states. Integrating its holding times over the simplex of total duration $\beta$ gives precisely the absolute exponential divided difference, including the repeated endpoint. Advancing from layer zero to layer $r$ requires each boundary in order, while internal hops can occur arbitrarily often in every layer. Returning to the same root implements microscopic closure. Distributing the sums over parallel edges counts each compatible labeled word once. This proves the identity including $r=0$. For a signed Hamiltonian this is the normalization of the sampling measure, not the signed partition function.

## Positive recurrence

Choose $c$ as the maximum energy over all layers. Write $C_i=A_i+cI$, $R=\max_i\|C_i\|_\infty$, $b_i=\|B_i\|_\infty$, $P_i=C_i/R$, $Q_i=B_i/b_i$, and $\lambda=\beta R$. A diagonal edge of weight $c-E(x)$ is a virtual event. Retain its identity separately from every physical label. Boundary norms are positive on a supported skeleton. If $R=0$, only $k=0$ occurs.

Let $F_{i,k}$ denote the matrix of normalized products averaged over shuffles of $i$ boundary steps and $k$ internal steps, including virtual ones. Starting with $F_{0,0}=I$, omit terms with negative indices and use

$$
F_{i,k}=
\frac{k}{i+k}F_{i,k-1}P_i+
\frac{i}{i+k}F_{i-1,k}Q_{i-1}.
$$

The last step partitions the shuffles in exactly these proportions. Expansion of the shifted exponential and cancellation of the binomial coefficient against $(r+k)!$ give

$$
Z_Y=e^{-\beta c}\frac{\beta^r}{r!}
\left(\prod_{i<r} b_i\right)
\sum_{k\ge0}\frac{\lambda^k}{k!}
\sum_{h\in S} F_{r,k}(h,h).
$$

All normalized matrices are substochastic. Thus each diagonal entry lies in $[0,1]$. If $s_L$ is the series partial sum without its common prefactor, the omitted mass for $L+2>\lambda$ is bounded by

$$
U_L=|S|\frac{\lambda^{L+1}}{(L+1)!}
\frac{1}{1-\lambda/(L+2)}.
$$

This follows by bounding successive term ratios in the scalar exponential envelope. Draw a single uniform $u$. Continue until $u s_L$ and $u(s_L+U_L)$ fall in the same partial-sum bin. The exact inverse-CDF index is then determined. Conditional on that index $k$, choose $h$ proportional to its diagonal contribution. The implementation uses log cumulative masses. For traceback, replay the recurrence with that one source. Choose each predecessor edge proportional to its contribution to the recurrence, keeping the two last-step factors and all label weights. Drop virtual events, reverse the word and restore the chosen root.

**Why this is a heat bath.** The conditional traceback probabilities telescope to each normalized labeled path product divided by its diagonal entry and shuffle count. Multiplication by the order and root probabilities restores the shifted Taylor path law. Summing the virtual events restores the original simplex weight. Hence the output law is $\pi(C'\mid Y)$ independently of the old microscopic history. No proposal correction is needed.

## Detailed balance

For each fixed $K$ and closed configurations of positive weight, let $w$ be the absolute weight and $Z$ its total. Then

$$
\pi(C)P_K(C,C') =
\mathbf 1_{Y_K(C)=Y_K(C')}
\frac{w(C)w(C')}{Z Z_{Y_K(C)}} .
$$

The right side is symmetric. Off-diagonal open-sector transitions of this kernel vanish, and leaving open words untouched also preserves detailed balance in the extended worm ensemble. A fixed mixture over discovered subgroups is reversible. A deterministic composition with other invariant kernels preserves stationarity, though the composition need not be reversible. This argument establishes neither irreducibility of the subgroup-only chain nor rapid mixing.

## Bounds and numerical limits

Let $M$ count compiled labels, $n$ components and $D$ the orbit cap. There are at most $M+M(M-1)/2$ candidate groups. Each single or pair closure takes at most $2D$ generator additions before termination. With the ordered maps and sets used here a conservative startup bound is $O(M^2 D n\log(2+nDM))$ work and $O(M^2 D n)$ storage. These are upper bounds, not costs per sweep.

For one conditional let $p=r+1$, $d\le D$, and $e$ count stored edges including virtual edges across all layers. Then $e\le pd(M+1)$. Inspecting the old word costs $O(q)$ after label projection. A conservative construction bound is $O(Mdn\log(2+n)+qn+pd[T_E+M(T_a+n\log(2+d))])$ for energy and amplitude evaluation costs $T_E,T_a$, plus sector checks. Graph storage includes $O(e+dn+(M+r)n)$ entries. The original sampler's trace and kernel rebuild of the selected word is additional.

Through layer $L$ the forward pass costs $O((L+1)(ed+pd^2+\log(L+2)))$ arithmetic operations and $O(pd^2+(L+1)d)$ working storage. Replay and backward sampling for selected $k\le L$ cost $O((k+1)(e+pd))$ using $O(pd\sqrt{k+1})$ additional checkpoint storage plus output. Each transition layer is replayed at most a constant number of times. The implementation never exponentiates a dense matrix of dimension $pd$.

For a deterministic relative normalization tolerance $\epsilon$, take any positive path with $k_0$ internal steps and scaled series contribution $a>0$. Such a path exists since the current configuration has support. Removing repeated vertices within layers gives $k_0\le p(d-1)$. For $L\ge k_0$ and $L+1\ge 2\mathrm e\lambda$, the factorial bound gives $U_L\le 2|S|2^{-(L+1)}$. Hence an additional requirement $L+1\ge\log_2(2|S|/(a\epsilon))$ suffices. The log of the inverse path mass can itself be bounded using the minimum positive normalized edge $v$ via $a\ge \lambda^{k_0}v^{r+k_0}/[k_0!\binom{r+k_0}{k_0}]$ with the usual zero-order convention.

For the random draw, after $L$ steps the unresolved uniforms lie near at most $L+1$ cumulative boundaries. Each interval has length at most $U_L/s_L$, so the probability of continuing is at most $\min(1,(L+1)U_L/a)$ once $L\ge k_0$. The resulting exponentially decreasing tail establishes almost sure termination and finite expected work in exact arithmetic. The dependence on $\beta R$, orbit size and small weights matters. This is not a uniform polynomial bound in the bit length of $\beta$, or a mixing-time bound.

The code uses long double forward entries, standard finite-precision uniform draws and logarithmic order sums. The analytic tail bound does not enclose floating-point rounding error. Extremely small normalized products can underflow. The implementation stops on detected invalid probabilities or failure to resolve by four million layers, without installing a truncated draw. Memory and arithmetic range remain practical constraints. The parent amplitude cutoff of 1e-14 is shared by this kernel.

## Reproduction

Run from general/ with C++17, Python 3, NumPy and SciPy. The committed CSV files are chain-level records. Use fresh output paths to retain the originals.

    make
    g++ -std=c++17 -O2 -o sgtest subgroup/test.cpp
    python3 subgroup/verify.py
    export OPENBLAS_NUM_THREADS=1
    python3 diamond/exact.py
    python3 subgroup/survey.py > subgroup/survey.csv
    python3 subgroup/periodic.py > subgroup/periodic.csv
    WORKERS=7 python3 subgroup/periodic.py short > subgroup/short.csv
    python3 subgroup/report.py

The two-spin direct check fixes two quotient boundaries with two compatible microscopic representatives at each boundary. Enumeration through order 18 gave 3.20950560948711 against 3.20950560948712 from the recurrence. Samples of root, length, length-two probability and three label counts agreed within 1.7 standard errors in 30000 independent draws. The full-group normalizer matched dense ED to 1e-12. The tests include identical skeletons with different microscopic words, the zero-rate case, a sector constraint, a skipped open worm and consistency after repeated draws. Changing all three transverse signs left the modulus normalization invariant. The sampled phase was 0.52867 against the signed ED ratio 0.52191, within 1.4 standard errors. These are numerical checks in addition to the detailed-balance proof.

### Small-system survey

Each arm uses six seeds with 2500 thermal and 12000 production sweeps, 40 production attempts per sweep, fixed worm multiplier one, default menu and no other enhancements. The update intervals are 5, 5, 5, 10 and 20 sweeps in row order. Orbit caps are 4, 4, 9, 8 and 8 respectively. Actual largest groups can be smaller. The boson system has a cutoff of two particles per site and a source term. The fermion system is an open chain of six sites with three particles. Dense ED uses an independent matrix representation. The open diamond reference uses the 12 original physical spins. Energies are totals except for the diamond values per vertex, shifted by +3J₂/4 per dimer before division. Uncertainties are standard errors between seeds.

| System | Beta | ED | Baseline | With subgroup | CPU ms per sweep, base / subgroup | Energy tau, base / subgroup |
|---|---:|---:|---:|---:|---:|---:|
| Ising ring, 6 spins | 2 | -6.37200 | -6.37975 ± .01366 | -6.38224 ± .01860 | .050 / .061 | 2.10 / 1.90 |
| Fermion chain | 3 | -2.14545 | -2.14318 ± .00937 | -2.14679 ± .00415 | .036 / .061 | 2.17 / 1.76 |
| Boson ring, 3 sites | 2 | -2.06562 | -2.06563 ± .01549 | -2.05919 ± .01956 | .015 / .035 | 1.38 / 1.32 |
| Open diamond | 4 | -.07631 | -.07292 ± .00249 | -.07844 ± .00222 | .041 / .093 | 10.89 / 9.82 |
| Open diamond | 16 | -.16935 | -.17318 ± .00549 | -.17323 ± .00508 | .138 / .528 | 26.22 / 23.76 |

The largest sampled incremental check was 7.05e-15. The energy autocorrelation diagnostic counts closed visits. CPU time includes open sweeps. The slight reductions in this diagnostic alone do not establish an efficiency gain. See survey.csv for closed fractions, counts and times. CPU measurements depend on hardware and concurrent workload.

### Periodic diamond stress test

This reuses the [pre-existing initialization and observables](../diamond/README.md). The periodic lattice has 16 monomers and 32 dimers, J₂=1.7, staggered field .16 and beta 64. Each arm has three seeds per start, 1600 recorded sweeps of 80 attempts and no discarded warmup. These are relaxation diagnostics including the initial transient. The added update uses a cap of four and runs every 20 sweeps. The 256 candidates were discovered from the model. The table gives averages over chains. rho is the fraction outside the lower zero dimer state. psi² is the sum of the two squared staggered dimer components.

| Arm | Start | E per vertex | Mean order | rho | psi² | CPU ms per sweep |
|---|---|---:|---:|---:|---:|---:|
| Baseline | Empty | -.08371 | 152.2 | .04781 | .00682 | 4.55 |
| Baseline | Columnar | -.18794 | 749.7 | .24932 | .24832 | 49.49 |
| Subgroup | Empty | -.09019 | 181.2 | .05819 | .00794 | 11.77 |
| Subgroup | Columnar | -.20427 | 741.1 | .24591 | .24082 | 84.09 |

The update changed order 214 times in 480 closed calls, changed the root 26 times and accumulated 850 units of absolute order change. The typical change is small compared with the separation of the starts. The empty-start mean energy is still above the independent equilibrium upper bound of -.1315334 per vertex. The data do not establish equilibrium or lattice order.

A paired 400-sweep sensitivity test used the same seeds and starts. The cap-four runs share prefixes with the long test and must not be pooled as independent data. A cap of eight expanded the menu to 608 groups. The mean absolute order jump per scheduled call went from 230/120 to 256/120. Mean orders were 94 and 707 for cap four, 82 and 717 for cap eight. With only 120 calls per cap, this supplies no evidence that doubling the cap removed the trapping. The cap-eight columnar runs cost 108 ms per sweep versus 72 ms at cap four. A larger menu also changes selection frequencies.
