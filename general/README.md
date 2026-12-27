# upmr — general UPMR quantum Monte Carlo

See [space-time cluster heat bath](cluster/README.md) for automatic exchange discovery, detailed balance, controls and convergence data.

See [trajectory heat bath](trajectory/README.md) for automatic continuous-time block updates and the optional temperature ladder.

See [subgroup heat bath](subgroup/README.md) for automatic displacement-group discovery, the conditional sampler, proofs and benchmarks.

See [diamond experiments](diamond/README.md) for optional supported worms, bridges, composite updates, weighted refresh, Euler tours and replica exchange.

`upmr` is a generalization of the spin-1/2 PMR-QMC code (`fidsus_pmrqmc`: Barash, Babakhani, Hen 2023, with the
fidelity-susceptibility extensions) to the general closed-walk framework of *QMC of everything* (v37).
It works for any Hamiltonian built from fermion modes, spins/qudits of any dimension and bosons, with complex
coefficients, and provides the v37 update families.

| | spin-1/2 code | `upmr` |
|---|---|---|
| degrees of freedom | qubits | fermions (Jordan–Wigner), spin-S / d-level qudits, bosons, mixed |
| off-diagonal structure | Pauli X-strings, GF(2) | displacement labels with mixed moduli (Z_2, Z_d, Z) |
| cycles | GF(2) null space | relation templates of 3–4 labels + worm |
| divided differences | Gupta–Barash–Hen incremental algorithm (`divdiff.hpp`) | node-addition Taylor state updated per move (`ddstate.hpp`, default); Opitz and Gupta–Barash–Hen kernels as options |
| compile step | `prepare.cpp` writes `hamiltonian.hpp`, recompile per model | no recompilation: the model is read at run time |
| input | `H.txt` Pauli strings | `H.txt` Pauli strings (same format) **or** a general spec file |

## Build

```bash
make
```

## Input

**Pauli format (same as the spin-1/2 code).** Each line is `coef  i P  j P ...` with 1-based qubit indices and
`P` in `X Y Z`:

```bash
./upmr --pauli H.txt --pobs O=O.txt --beta 2 --fidsus O
```

**General spec format** (also read by `../upmr_gen`, written by `../gen_models.py`):

```
comp F            # fermion mode (Jordan–Wigner order = order of the F lines)
comp S 3          # spin-1 (d = 3); local value v = 0..d-1, S^z = v - S
comp B 8          # boson mode, n = 0..8
canonical 1       # optional: keep the fermion number of the root fixed
root 1 0 1 0      # optional: initial basis state
term TAG re im k  op c  op c ...     # Hamiltonian term coef * op op ... (acts right to left)
obs  NAME re k  op c ...            # observable term (real coefficient); obsc NAME re im k ... for complex
conserve NAME re k op c ...         # diagonal quantity that root moves must preserve (e.g. Gauss law)
```

Operators: fermions `cd c n`; spins `Sp Sm Sz`, plus Pauli `X Y Z` for `S 2`; bosons `bd b nb`; `K:a:b` = |a><b|
on any spin/qudit or boson component (so any local operator can be written). Observables may be off-diagonal.
The observables `Hdiag` and `Hoff` (diagonal and off-diagonal parts of H) are always defined.

## Moves

`--moves` takes a comma list (default `basis,basislab,swap,pair,sep,reroot,sub,worm`; `all` = word menu, `v37` = full preset):

| name | v37 update | spin-1/2 code |
|---|---|---|
| `basis` | basis-state modification (one component ±1) | spin flip |
| `basislab` | root shifted by a label displacement | — |
| `swap` | local swap | swap of Sq[m], Sq[m+1] |
| `pair` | adjacent pair insertion/deletion | insertion/deletion of Sq[m]=Sq[m+1] |
| `sep` | separated pair insertion/deletion (kink pair) | — |
| `sub` | subcycle replacement with relation templates (`--tmax 3|4`) | fundamental cycle completion |
| `reroot` | cycle re-rooting, Metropolis | block swap |
| `reroot_hb` | cycle re-rooting, exact heat bath | — |
| `reversal` | inner-loop reversal (targeted) | — |
| `exchange` | segment exchange, equal- and opposite-oriented | — |
| `worm` | worm append/retract, open weight mu·κ^\|D\| (`--mu`: tuned during thermalization; `--worm-kappa`, default 1/nc) | — |
| `rotate` | open-word rotation | — |
| `refresh` | relation-group refresh (see below) | — |

With supported head proposals, reachable prefixes and connected admissible roots at zero order, the worm and basis moves give irreducibility. Relation templates speed up mixing along short relations.

**Worm weights and tuning.** In the open sector the worm and optional open rotations act, so the defect D = z_q − z_0 performs a random walk.
With uniform open weights that walk spreads over the 2^N defects of N spins, the return time to D = 0 grows like 2^N,
and closed/open sojourns last thousands of sweeps. On the TFIM ring this left N = 16 at β ≥ 3 and N = 24 stuck open.
Open words therefore weigh mu·κ^|D| (`--worm-kappa`, default 1/nc; 1 restores uniform weights), where |D| counts
the unit displacements between head and root. The number of defects of size d grows like (2nc)^d/d!, so κ ≈ 1/nc
bounds the open-sector entropy. Closed weights, and therefore every estimator, are unchanged. The tuner of mu now
evaluates a window only after it holds at least 4 sector changes. Its update ln mu += ln(f/(1−f)) is exact if the
closed fraction is f = 1/(1+mu·R), and the tuner waits for crossings during long open sojourns. Only open-to-open ratios cancel mu. Closing rates can depend on it. The old
tuner swung between mu ≈ 1e-2 and the 1e-15 floor. Now tuned mu is O(1) on the TFIM rings (N = 12–24, β ≤ 8, closed
fraction 0.35–0.53). Energy efficiency is unchanged on TFIM N = 12 and 1.2× higher on the U(1) QLM at L = 16.

### Relation-group refresh

`refresh` deletes every occurrence of the labels of one group, draws new counts N'_i ~ Poisson(β c_i) conditioned on
the group's *current* net displacement (so any partition is valid, not only closure-splitting ones), orders them
uniformly and interleaves them into the remaining word. `--groups labels` (each label with its inverse),
`templates` (union of relation templates up to `--tmax`) or `all`. `--interleave uniform` places the new events
uniformly; `--interleave confluent` uses the law of uniformly placed events under the imaginary-time law of the
remaining word, which needs no times: P(k) = K! |F[nodes of s, node j repeated k_j+1 times]| / (β^K |F[nodes of s]|),
sampled one event at a time. c_i is the rms of |d_i(z)| over random states.

Tests: exact bookkeeping (`--check`), agreement with ED on five models in all four variants (including refresh
without the worm, which is irreducible there), and two benchmarks:

| model | result |
|---|---|
| TFIM chain N = 12, β = 2, per-label groups | energy efficiency 2.1× (uniform) and 1.5× (confluent) over the default local set; τ_int(E) 9.6 → 3.9 → 2.8; acceptance 51% / 54% |
| XX ring N = 8 with fields, β = 4, one group (the ring) | fixes the parity-sector trapping of template moves (⟨∏X⟩ 0.165 ± 0.014 without, ED 0.263), but accepts 0.8% and is ~6× less efficient than the worm |

Large groups fail: when a group has many labels the conditioned draw rarely closes (the 30-label flux ring hits the
2000-try cap, and refresh becomes a null move). Keep groups to a few labels, or use relation blocks.

**Relation blocks (`--groups relations`).** Instead of a partition, the move picks from overlapping blocks: every label
with its inverse, every fundamental GF(2) circuit of the labels whose displacements have order two, and every short
relation template up to `--tmax`. In a block whose displacements all have order two the counts are drawn exactly
(`--draw exact`, the default here): the old parity vector plus a null vector of the block, with probability ∝
∏ tanh(β c_i)^{p_i}, then Poisson counts of the given parity. A single long relation thus has two candidates, where
rejection would almost never close. Blocks with other displacements, or with nullity above 12, fall back to the capped
rejection draw. `--draw exact` also works with the other group options; their default stays `reject`, so earlier runs are
reproduced bit for bit. The default interleaving is `uniform`, which was more efficient than `confluent` in all four
models where both were timed.

For labels of order two, with amplitudes that never vanish and unconstrained basis moves, refresh over these blocks and
basis moves are irreducible without the worm. With vanishing amplitudes this can fail, so keep the worm on.

Efficiency 1/(σ²·CPU) of E over the default moves (worm included), from jackknife errors rms-averaged over 8 seeds of about
5 CPU s each, `refresh` added to the default list; factors below about 1.5 are not established:

| model | `labels` | `relations` |
|---|---|---|
| XX ring with fields, N = 8 / 16, β = 4 | 1.1 / 1.8 | 1.3 / 1.8 |
| ∑X + ∏X + ½∑ZZ, N = 6, β = 2 | 2.3 | 4.0 |
| same, N = 14 (exact E = −15.567) | stuck: −15.08 to −15.25, one seed −16.50 | −15.53 to −15.60 |
| XX square lattice with field, 3×3 / 4×4, β = 1 | 2.1 / 1.2 | 3.7 / 1.5 |
| long-range fermion chain, L = 8, β = 2 | 1.2 | 1.7 |
| U(1) quantum link model, L = 16, β = 4 | 0.5 | 0.6 |

At N = 14 the default moves alone also stay in one sector for most of the run (−15.09 to −15.42). In the link model 0.1%
of the proposals are accepted: leave refresh off there. Test: `tests/relation_blocks.py`.

## Observables

Always reported: `E`, `E2`, `Cv`, `q`, `Ediag`, `H_<tag>` (energy of each off-diagonal term class), the average
sign, and every observable (`NAME`, plus `NAME_root` with the root-only estimator; both are exact).

| option | quantity |
|---|---|
| `--corr A:B --tau t1,t2` | C_AB(τ) = Tr[e^{-(β-τ)H} A e^{-τH} B]/Z (τ = 0 gives ⟨AB⟩) |
| `--chi A:B` | ∫₀^β C_AB(τ) dτ |
| `--fidsus A` | fidelity susceptibility of H = H₀ + λA: ∫₀^{β/2} τ [C_AA(τ) − ⟨A⟩²] dτ (also prints `J[A]` = ∫₀^{β/2} τ C_AA) |

Off-diagonal observable terms are estimated by replacing Hamiltonian hops with the observable ("tails": every
ordering of a multiset of Hamiltonian labels with the same total displacement, normalized by the number of
supported orderings). Tails of up to 4 labels and families of several tails are found automatically so that every
state where the observable acts is covered; a warning is printed if some term remains unreachable. `--chi` and
`--fidsus` need observables reached through single Hamiltonian labels (true whenever the perturbation is a term
of H); `--corr` works with any tails. `--corr-every N` measures correlators every N sweeps.

Errors are jackknife errors over `--bins` bins of ratio estimators ⟨sX⟩/⟨s⟩. Run independent seeds to check
them for long-autocorrelation observables.

## Weight evaluation and performance

**Default (`--kernel dds`): node updates.** The node multiset of the current walk is held as the Taylor state of
*Divided Differences* (I. Hen), Sec. 9.4, `ddstate.hpp`: w_m = q! h_m(x − σ)/(m+q)!, x = −βE, m ≤ M with
M ≈ e·β(E_max − E_min) + 40, independent of q. Adding a node costs O(M) and is stable; removing one costs O(M) and is
not, so a running error bound is carried and a proposal whose bound exceeds 1e-10 of the value is evaluated afresh.
Local moves (swap, pair and separated-pair moves, re-rooting, worm, subcycle replacement) therefore cost O(M) in the
weight instead of O(q·K). Proposals that change many nodes (basis moves change every energy) are valued with the
Opitz kernel, which is faster than building a state, and the state is rebuilt only if they are accepted.
Basis moves (`basis`, `basislab`) are cheaper still. A root change by a displacement D moves every state of the walk by
D, so only the diagonal terms and hop amplitudes that involve the changed components are re-evaluated, in one pass
that stops at the first zero amplitude. The energy changes are then often uniform (a component entering the diagonal
only through its own on-site term) or zero on most of the walk: the more common of the two is applied to every node at
no cost, by the shift identity e[x + a] = e^a e[x] (the Taylor state depends only on x − σ, so σ simply moves), and
the remaining nodes are removed and added one by one. In the molecule benchmark at L = 16, 78% of basis proposals
change no energy and 6% shift all of them uniformly. The
equal-time estimators use two state builds: the prefix and suffix lists come from one forward and one backward build,
and every ω_k = F[X + E_k]/(βF[X]) is one trial addition, O(qM) in total instead of one O(q²) divided difference per
distinct node. Builds add eight nodes at a time along a wavefront so that the sequential recurrences in m run in
parallel; ω trial additions are interleaved the same way. Spreads with β·spread > 600 fall back to the Opitz kernel.
Correlators use the same states. The C(τ) prefix and suffix arrays are one build each, with one snapshot per node.
χ is one build over nodes 1..q plus one trial addition per distinct node. The fidelity susceptibility keeps the
prefix T_p as a state: it adds one node per p, and every f_h[T_p + v] is a trial addition. The confluent
f_h[T_p + v + v] is the derivative of that addition in v (`add_logs2`, nonnegative terms), and close distinct pairs
take one state copy each. This replaces O(nd·q) extended-range additions and removals per step. Together with an
O(1) node-to-value index, it makes `--fidsus/--chi/--corr` runs on the TFIM chain (N = 12) 6–8× faster per sweep:
0.72 → 0.10 ms at β = 2, 1.9 → 0.30 at β = 4, 9.4 → 1.2 at β = 8. The estimates are identical, and enumeration
agrees with the extended-range path to 1e-14.

**`--kernel opitz`:** every proposal is evaluated from scratch with a double-precision balanced Opitz kernel
(`opitz.hpp`), which is cheap and fully vectorizable. **`--kernel gbh`:** the Gupta–Barash–Hen extended-range engine
(`divdiff.hpp`), updated incrementally; with it (and with `opitz`) correlators use extended-range prefix arrays. The kernels agree to ~1e-13
for q ≤ 500 and β·spread ≤ 8000 (`tests/kernel_opitz.cpp`, `tests/kernel_dds.cpp`); the Opitz kernel keeps its running
sum on a separate logarithmic scale, which fixes the overflow of `../edd.h` at β·spread of several hundred.

Moves recompute only the states, energies and amplitudes inside the changed window.

| benchmark (single core, CPU ms per sweep) | `upmr_gen` | `upmr --kernel opitz`² | `upmr` (dds)² | `upmr` (dds + shifted basis moves) |
|---|---|---|---|---|
| U(1) QLM, L = 16, β = 4 | 0.71¹ | 0.31 | 0.17 | 0.17 |
| U(1) QLM, L = 32, β = 4 | | 1.21 | 0.40–0.62 | 0.39–0.60 |
| molecule + Wilson chain + plasmon, L = 4, β = 38.7 | 1.7–2.1 | 0.36–0.37 | 0.32–0.33 | 0.30 |
| molecule + Wilson chain + plasmon, L = 16, β = 38.7 | 6.2–6.4 | 0.84–1.11 | 0.88–0.93 | 0.37–0.41 |

¹ earlier run on an idle machine; all other entries were measured side by side, two seeds each, under the same
(heavy) load. ² before the shifted basis moves (commit 193db58).

TFIM chain N = 12, β = 2, energy: `upmr` has 37× higher 1/(σ²·t_CPU) than the spin-1/2 PMR-QMC code. 

**Bookkeeping (commit a584df8).** Four further changes remove work outside the kernel:
* a proposal updates the amplitude sums (log |A| and phase) from the changed hop amplitudes only;
* the equal-time estimators and χ start from the sampler's own divided-difference state, by node removals with an
  accuracy check, and fall back to a fresh build when it fails (reuse succeeds in 97–100% of measurements;
  `--no-state-reuse` turns it off and gives the same results);
* diagonal observables are evaluated from their terms directly and updated only on the terms whose components
  changed;
* window, worm and re-root moves change the stored states in place instead of copying all (q+1)·n_c entries.

Same-seed output is bit-identical with and without the in-place updates, and enumeration agrees exactly with the
code before these changes.

| benchmark (single core, CPU ms per sweep, two seeds) | before | after |
|---|---|---|
| U(1) QLM, L = 32, β = 4 | 0.39, 0.35 | 0.22, 0.20 |
| molecule + Wilson chain + plasmon, L = 16, β = 38.7 | 0.48, 0.42 | 0.33, 0.32 |
| long-range chain, L = 12, β = 2 | 0.13, 0.16 | 0.11, 0.06 |
| TFIM chain N = 12, β = 4, with `--fidsus/--chi/--corr` | 0.18, 0.17 | 0.16, 0.15 |
| TFIM chain N = 16, β = 3 (default moves, worm) | 0.14, 0.09 | 0.11, 0.07 |

Measured side by side (same seed, same load); compare the two columns with each other, not with the table above,
which was measured under different load.

## Tests (`tests/`)

* `ed.py` — exact diagonalization from the same input files, written independently of the C++ amplitude code
  (explicit Kronecker products and Jordan–Wigner strings).
* `compare.py enum L -- ARGS` — exact sums over all closed configurations with q ≤ L (`--enumerate L`) against ED.
  This tests every estimator without Monte Carlo noise.
* `run_mc_tests.py` — every move added on its own to an ergodic base, on six models (qubits with XX/YY/XY terms,
  a fermion/spin-1/boson model with complex hopping, the three-label spin–boson model, a flux-π Hubbard ring
  with a spin-1 and a boson, a spin–boson pair, and the U(1) quantum link model), against ED, several seeds.
* `relation_blocks.py` — refresh with overlapping relation blocks, against ED and against the exactly solvable 14-spin
  model whose two parity sectors trap the other moves (about a minute).
* `--check N` — every N steps, recompute the weight from scratch and compare with the incremental bookkeeping.
* `kernel_check.cpp`, `kernel_extreme.cpp`, `kernel_opitz.cpp` — the kernels against each other, against `edd.h` and against
  60-digit arithmetic; `kernel_dds.cpp` — random walks of node additions and removals against the Opitz kernel.

## Files

`model.hpp` (components, operators, labels, templates, observable tails), `sampler.hpp` (configuration, moves,
incremental kernel), `measure.hpp` (estimators), `upmr.cpp` (driver), `opitz.hpp` (double-precision kernel), `ddstate.hpp` (node-update Taylor state), `divdiff.hpp` (Gupta–Barash–Hen divided
differences, CC BY 4.0, with small additions), `edd.h` (balanced Opitz kernel, used by the tests).

## License

MIT (see `../LICENSE`), except `divdiff.hpp`, which is CC BY 4.0 (see its header).

## Block-history update (opt-in)

`--moves ...,block` adds a Gibbs update that redraws the root value and the complete history of one block of
components while the history of all other components is held fixed (`block.hpp`). The expansion order changes freely
and there is no Metropolis step. No imaginary times are drawn: the update inserts an integer number of null steps at
the occurrences of the walk, which gives every block history on the retained list of exterior states the same divided
difference, samples the block from a product of small transfer matrices, and deletes the null steps again.

    --blocks sites|bonds|c,c;c,c   one block per component (default), per pair of components moved by one label, or an explicit list
    --block-ref rankone|max        reference energy: rank-one slot transfer for two-state blocks (default), or largest block energy + eta
    --block-eta X                  slack above the largest block energy (used by `max`, and by `rankone` where it does not apply)
    --block-dd fast|slow           null counts from the Taylor state (default) or from full divided differences (reference path)
    --block-verify --block-profile debug check of the exterior skeleton; stage timings

A block heat bath that restores event times instead (`--path-hb`, below) decorrelates equally fast per draw and is
cheaper: on a triangular-lattice test with 9 to 36 spins it was four to six times more efficient than this update, so
prefer `--path-hb` where both apply.

The update is valid for closed walks (it does nothing on an open worm configuration). On its own it need not be
ergodic: it never changes the exterior of the chosen block, and with pair blocks on the XX ring it stays in one
sector. Use it together with the ordinary moves unless connectivity is known. With `block` absent from `--moves` the
random stream and all results are unchanged.

Tests: `tests/block_gate1.py`, `tests/block_gate1b.py` (finite checks of the count laws, the one-spin kernel, detailed
balance, planted bugs, the exterior-only oracle; independent of the C++ code) and `tests/block_kernel.py` (the
implemented kernel against the exact transition row; build the driver first with
`c++ -O2 -std=c++17 -o tests/block_kernel tests/block_kernel.cpp`).

## Optional conditional roots

See [roots/README.md](roots/README.md) for the independent --root_hb, --block_root_hb and --root_average switches, cost limits, spectator discovery, validation and benchmarks. All default to off.

## v37 schedule

    make
    ./upmr --pauli tests/models/tfim3.txt --beta .85 --moves v37 --seed 17
    python3 tests/v37_ed.py
    python3 tests/closed_ed.py

The standalone preset keeps the existing word mixture and adds the no-times site block (all site dimensions at most 64), a timed block if a label support fits the cap, exchange clusters when a compatible domain pair exists, a width-two bridge, split/join, composite and Euler draws. A path ladder replaces cluster scheduling. The startup menu prints the resolved entries, including duplicates for selection weights. The second line shows extras scheduled by sweep. The legacy default and the meaning of `all` are unchanged. Individual flags still allow a specific schedule. A move can return the current word if no window or relation applies.

Use --split-join to split one hop into two or join two hops into one. The conditional probabilities are proportional to the product of the two amplitude magnitudes. The reverse path includes the same window position. In contrast, --bridge L fixes the length at L. Optional --weighted-refresh implements a separate weighted interleaving. Check closure splitting and support separately before relying on refresh alone for connectivity.

The ED test uses eight independent seeds for each of 22 schedules and checks E, E², diagonal energy, incremental weights and accepted moves. It tests nonergodic moves on a connected background. The three-spin problem has a nontrivial binary relation. A six-standard-error gate across many correlated checks catches large discrepancies but cannot establish detailed balance.

## Native spin-½ engine

For a spin-½ Hamiltonian use [SpinHalf](SPIN_HALF.md). It evaluates the physical PMR modulus at the supplied temperature. Run make test-spin for deterministic checks, per-move diagonalization and CPU efficiency measurements.

## Auxiliary proposals for other samplers

Compile closed_proposal.cpp once as a separate C++17 translation unit and include closed_proposal.hpp in the host. Give each worker its own Proposal object, a fixed component domain and distinct nonidentity displacement labels. Preserve the native label order. Positive dimensions are cyclic and negative dimensions denote bounded occupations. Call draw on copies of a closed root and word with a fresh random seed. The host must validate the result, reject out-of-sector candidates, and test its full target ratio times the returned proposal correction. Keep ordinary moves for connectivity.

The auxiliary ensemble has zero diagonal, unit hopping magnitudes and beta one. Its supported words have weight 1/q!. The proposal mixes independent choices of one lifted block, one lifted exchange, a bridge, a composite edit, an Euler tour, a split/join, or eight steps of a fixed reversible menu including the worm. A fixed power preserves reversibility. Open endpoints and auxiliary-only inverse labels are rejected without redrawing. The resulting log reverse/forward ratio is log(q_new!) − log(q_old!). This construction preserves the host measure under the outer Metropolis test. It does not make a heat bath for the auxiliary law rejection-free for the host. Heat baths for the physical UPMR weight remain available directly in upmr. Site dimensions above 64 and trajectory supports above 16 are excluded from their respective auxiliary block menus. The implementation limits occupation factors per shift to 16. The tests require NumPy.
