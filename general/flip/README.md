# Spin-flip cluster heat bath (`--flip-hb`)

`--cluster-hb` exchanges components, so it never changes `sum_i Z_i` at any imaginary time. This update
flips two-level spins in space-time clusters and creates and removes single-spin hops while doing so. It
is off by default; with the option off the output for a fixed seed is unchanged.

    ./upmr --spec model.spec --beta 2 --flip-hb [--flip-every N] [--flip-steps N]
    ./upmr --spec model.spec --beta 2 --flip-hb --moves none      # the cluster update alone

`--flip-every N` runs the update every N sweeps (default 1) and `--flip-steps N` makes N draws per call
(default 1). Each call lifts the closed word to event times (`TimedWalk::lift`), makes the draws and
reinstalls the word (`TimedWalk::install`). Calls on open words are skipped and counted. `--moves none` is
accepted only with `--flip-hb`; use it only when every off-diagonal label is a cut label (see below),
since pinned events are never created or removed by this update.

## The move

The timed walk has the density `exp(-int E(z(tau)) dtau) prod_k |d_{t_k}|`; integrating over the times
gives the absolute PMR weight. The update works in that ensemble. Phases are recomputed by `install`.

* A component is **flippable** if it is a two-level spin (`S 2`).
* A label is a **cut label** of spin i if its displacement is `{i}`, none of its operator strings acts on
  another component or carries a Jordan-Wigner sign, its modulus `g_i` is the same in both spin states,
  and the flip changes no `conserve` quantity. The last two conditions are checked numerically at setup.
* Every other label is **pinned**: its events keep their time and label.

One draw:

1. Add Poisson events of rate `g_i` on each spin with a cut label. Hops with the cut label and these
   virtual events are the cuts of spin i; a cut weighs `g_i` whether or not the spin changes across it.
2. The cuts divide each spin's time circle into segments, the vertices of a union-find structure.
3. Diagonal strings are grouped by support into factors. On each interval over which a factor's state and
   segments are constant, with length `dt` and `w(F) = [E_f(z) - E_f(z with F flipped)] dt`:
   * one spin a: add `w(a)` to the log odds of its cluster;
   * two spins: with `r = (w(a) + w(b) - w(ab))/2`, add `w(a) - r` and `w(b) - r` to the two clusters and,
     if `r < 0`, join them with probability `1 - e^r`;
   * three to eight spins: with `w_min = min_F w(F) <= 0`, join all of them with probability
     `1 - e^{w_min}` and add `log[(e^{w(all)} - e^{w_min})/(1 - e^{w_min})]`; otherwise do nothing;
   * more than eight spins: join all and add `w(all)` (a warning is printed; the relative orientation
     of those spins then changes only through the other updates).
4. A pinned event joins the segments of all flippable components in its support and adds
   `log|d_t(flipped)| - log|d_t(current)|` to that cluster (minus infinity if the flipped amplitude is zero).
5. Each cluster with log odds `L` flips with probability `1/(1 + e^{-L})`.
6. A cut whose two sides now differ is a hop with the cut label; a cut whose sides agree is removed.
7. If the new root leaves the sector, the whole draw is discarded.

## Why it is correct

Drawing the virtual events is drawing from their exact conditional law in an extended ensemble where the
operator at a cut is `g_i (1 + X_i)`. At fixed cut times every assignment of spins to segments is a valid
walk, and its weight is a product of factor-interval terms and pinned amplitudes. Each term is written as
a sum of nonnegative parts: a flat part that leaves the spins free (times single-cluster odds) and a part
that fixes the relative orientation of the spins it joins. For two spins this is the Swendsen-Wang split,
with no bond when the current orientation is the unfavourable one (`r >= 0`). For more spins the flat part
is `e^{w_min}` and the remainder is used only between the current state and the fully flipped one, which
is a heat bath restricted to those two states. The parts are drawn given the spins, then the clusters are
flipped given the parts with the exact odds, so the joint density is invariant and the step satisfies
detailed balance. Forgetting the virtual events, and lifting and dropping the times, preserve both.
The sector rejection is symmetric.

## Limits

* Without a two-level spin that has a cut label the program stops with an error.
* The update alone is ergodic only if there are no pinned labels. Otherwise keep the ordinary moves.
* Large gains are expected only for unfrustrated Ising-type models without longitudinal fields. Fields
  give large clusters a small flip probability, frustration makes clusters grow, and every pinned event
  joins all spins in its support. The update stays correct in these cases but may not help.
* Each call rebuilds the whole walk (`install`), so the cost per call is not linear in the number of
  events and the memory grows as (events) x (components). This limits the reachable sizes.
* It is not combined with `--path-replicas` or `--pt-file`.

## Timed mode for large sizes (`--timed`)

    ./upmr --spec model.spec --beta 16 --flip-hb --timed --chi M:M [--timed-freq K] [--path-hb --path-steps N]

`--timed` keeps the root and the timed path between draws and never reinstalls the word, so it builds no
state table and no divided difference. A sweep is `--flip-steps` flip draws followed, with `--path-hb`, by
`--path-steps` trajectory block updates. None of the ordinary moves run. The run starts from the
sampler's initial configuration (the empty word, or `--initial-word` after one lift).

* Positive weights only: the program stops unless every hop amplitude is real and nonpositive on 500
  random states. The walk sign is not carried.
* With pinned labels it stops unless `--path-hb` is given, because the flip update alone is not ergodic.
* It stops if its updates cannot reach every closed walk (`closure.hpp`). Path blocks cannot create a hop on
  more components than `--path-cap` allows, and cannot change how often hops wind around a loop longer than a
  block. The program compares two integer lattices of hop counts: those of all closed walks, and those generated
  by the path blocks and by pairs of cut hops. The test does not look at amplitudes that vanish on some states.
* It runs with `--path-hb` alone as well; then the `X_cut`, `Z_flip` and improved outputs are absent.

Estimators (averages over the times at fixed walk reproduce the divided-difference estimators):

| Output | Definition |
|---|---|
| `E` | `(1/beta) int E_diag dtau - q/beta` |
| `NAME` (every diagonal observable) | `(1/beta) int A dtau` |
| `chi[A,B]`, `chi[A,B](n)` | `(1/beta) Re[A(w_n) conj B(w_n)]`, `A(w) = int A(tau) e^{i w tau} dtau`, `w_n = 2 pi n/beta`, n = 0..K. n = 0 is the ordinary `--chi A:B`. The disconnected part is not subtracted. |
| `X_cut` | `sum_i <X_i>` over spins with a cut label: `(1/beta) sum_hops 1/g_i` |
| `chi[X_cut,X_cut](n)` | `(|K(w_n)|^2 - sum_hops 1/g_i^2)/beta`, `K(w) = sum_hops e^{i w tau}/g_i` |
| `chi[Z_flip,Z_flip]` | n = 0 susceptibility of `sum_i Z_i` over the two-level spins |
| `chi_improved[Z_flip,Z_flip]` | the same from clusters, `(1/beta) sum_clusters (signed length)^2`. Given only if there are no pinned labels and every diagonal factor is unchanged when all its two-level spins flip; this is decided from the model, because averaging only the draws with zero log odds is biased |

Errors come from the bins with `bin_error.hpp`. The last line prints the integrated autocorrelation
times of `E` and of the first `chi` (the square of the integrated magnetization for `--chi M:M`).

### Momentum-resolved functions (`--grid`)

    ./upmr --spec L64.spec --beta 32 --flip-hb --timed --grid 64,64 --grid-freq 0,1,4 --grid-file out.grid

`--grid L1,L2,...` places component i at the mixed-radix coordinates of i, last coordinate fastest, on a periodic
grid. Every component must have a cut label. For every momentum and every listed Matsubara index the file holds

    ZZ(k,n) = |sum_i e^{-i k r_i} Z_i(w_n)|^2 / (beta N)
    XX(k,n) = (|sum_hops e^{i w_n tau - i k r}/g|^2 - sum_hops 1/g^2) / (beta N)

per bin, as float32 after one text line. `flip/grid.py` has the reader (`load`) and, run from `general/`, tests
the option against exact diagonalization on 2 x 5, 3 x 3, 6 and 2 x 2 x 2 grids. No disconnected part is subtracted.

### Three- and four-operator functions (`--multi`)

    ./upmr --spec L16.spec --beta 8 --flip-hb --timed --multi Z_flip:Z_flip:Z_flip:Z_flip \
           --multi Z_flip:Z_flip:X_cut:X_cut --multi-freq 6 --multi-file out.multi

Each `--multi` names two to four operators: diagonal observables of the spec, `Z_flip` or `X_cut` (as in the table
above). With `A(n) = int_0^beta A(tau) e^{i w_n tau} dtau`, the file holds per bin the raw averages `<A(n1) B(n2) ...>`
for all indices up to `--multi-freq` (at most 16) with `n1 + n2 + ... = 0`, and those of all sublists of zero total
frequency. Averages related by complex conjugation are equal and stored once. They are not divided by beta.
Two estimators are stored:

* **walk**: diagonal operators from the path, `X_cut` from its hops with weight `1/g_i`. A product of several `X_cut`
  runs over distinct hops; the coincident terms are removed exactly.
* **cluster**: every cut of the last flip draw, hop or virtual event, is an insertion of `g_i (1 + X_i)`, and products
  of `Z_flip` are averaged over the cluster orientations. It measures `X_cut` plus the number of cut sites, a constant
  that drops out of all cumulants but not out of the raw averages. It is stored for products of `Z_flip` and `X_cut`
  only, and only under the condition of `chi_improved`; otherwise the entries are NaN.

`flip/multi.py` reads the file (`load`), forms connected averages (`Cumulants`) and errors (`jackknife`). Run from
`general/` it compares every stored average and cumulant with exact time-ordered integrals on four models of four spins.

## Tests

`sh flip/check.sh` (from `general/`, after `make`) runs 12 seeds per case, seeds `1000 + 17 s`, and uses
the scatter between seeds as the error. A deviation above 4 standard errors fails. Exact values come from
`tests/ed.py`. Results of one run of the script (deviation in standard errors):

| Case | Options | E | M or other | chi[M,M] |
|---|---|---|---|---|
| `four.spec` (fields, frustration, three-body term), beta 1.3 | `--moves none` | +0.05 | +0.82 | -1.75 |
| `four_pair.spec` (same without the three-body term) | `--moves none` | -1.64 | -0.39 | -0.61 |
| `four.spec` | default moves, `--check 100` | +0.89 | +1.73 | -3.16 |
| `pinned.spec` (adds `0.3 X0 X1` and `X1 Z2`) | default moves, `--check 100` | -0.28 | -0.01 | +0.51 |
| `mixed_spin.spec` (fermions, spin 1, boson, one two-level spin), beta 1 | default moves, `--check 100` | +0.63 | zs -0.31, n0 +0.39, sz +1.20 | |
| `trajectory/signed.spec`, beta 1.25 | default moves, `--check 100` | -0.03 | sign -0.08 | |
| `tfim3.spec` (3 x 3, Gamma 3.045), beta 1.5 | `--moves none` | -1.76 | | -0.52 |
| `tfim3.spec` | default moves, `--check 100` | +0.01 | | -0.11 |

`tests/models/mixed.spec` (no two-level spin) is refused with the error above. The largest `--check`
deviation was 4.4e-14. The -3.16 was followed up with 48 seeds (`5000 + 31 s`) on `four.spec`:

| Options | Sweeps | E | M | chi[M,M] |
|---|---|---|---|---|
| `--moves none --flip-hb` | 1e6 | -3.458113(461), +2.23 | -0.804507(585), +0.32 | 6.301021(2302), -0.55 |
| `--flip-hb` | 3e5 | -3.459616(768), -0.61 | -0.804740(1014), -0.05 | 6.299518(4433), -0.63 |

Exact: E = -3.459144, M = -0.804693, chi = 6.302293.

### Timed mode

`sh flip/check.sh` also compares every timed estimator with exact diagonalization, with `--timed-freq 2`,
12 seeds `2000 + 13 s`. Largest deviations in one run of the script:

| Case | Options | Quantities | Largest deviation |
|---|---|---|---|
| `tfim3.spec`, beta 1.5 | `--flip-hb --timed` | E, q, M, X_cut, chi[M,M](0..2), chi[X_cut,X_cut](0..2), plain and improved chi[Z_flip,Z_flip] | -2.10 (E) |
| `four.spec`, beta 1.3 | `--flip-hb --timed` | the same without the improved estimator | +0.99 |
| `timed_pinned.spec` (adds `-0.3 X0 X1`, `-0.2 X2 X3`), beta 1.3 | `--flip-hb --timed --path-hb --path-steps 4` | the same plus A and chi[A,M](0..2) | +3.23 (chi[A,M]) |

The +3.23 was followed up with 48 seeds (`9000 + 29 s`, 5e5 sweeps): E -0.14, M +1.00, chi[M,M] -0.43,
chi[A,M] +1.24, with chi[A,M] = 0.153125(413) against the exact 0.152615. `pinned.spec` (mixed-sign
amplitudes) and `timed_pinned.spec` without `--path-hb` are refused.

## Timing

2D transverse-field Ising model, `python3 flip/tfim.py L > tL.spec`, Gamma = 3.045, beta = L/2,
`--chi M:M`, 12 seeds `300 + 7 s`, six runs at a time on a shared laptop, so the times are rough. The
cost is CPU time x (relative scatter of one run / 0.01)^2.

| L | Options | Sweeps | chi/N | CPU s per run | Cost for 1% |
|---|---|---|---|---|---|
| 4 | `--moves none --flip-hb` | 20000 | 6.678(29) | 4.3 | 10 s |
| 4 | `--flip-hb` | 4000 | 6.82(9) | 2.3 | 52 s |
| 4 | default | 20000 | 6.86(29) | 10.3 | 2100 s |
| 6 | `--moves none --flip-hb` | 6000 | 15.09(19) | 7.0 | 130 s |
| 6 | default | 6000 | 35.3(1.4) | 27 | not converged |

At L = 6 the default moves had not equilibrated in 6000 sweeps, so no cost is quoted for them. With the
default moves about half of the flip calls fall on open words and are skipped. Clusters per draw were
about 116 (L = 4) and 397 (L = 6), and the largest held about 0.40 and 0.33 of the space-time volume.

### Timed mode, sizes 4 to 32

Same model, `--flip-hb --timed --chi M:M`, 12 seeds `300 + 7 s`, six runs at a time on the same laptop.
`tau` is the integrated autocorrelation time of the integrated magnetization squared, in sweeps.

| L | Sweeps | chi/N | chi/N, improved | ms per sweep | Events + virtual | tau | Cost for 1% | Cost, improved |
|---|---|---|---|---|---|---|---|---|
| 4 | 40000 | 6.655(20) | 6.654(17) | 0.077 | 0.2e3 | 2.9 | 3.2 s | 2.3 s |
| 6 | 20000 | 15.32(7) | 15.30(6) | 0.26 | 0.7e3 | 3.6 | 12 s | 10 s |
| 8 | 10000 | 26.91(14) | 26.96(13) | 0.62 | 1.6e3 | 4.3 | 19 s | 17 s |
| 16 | 3000 | 106.0(2.2) | 106.2(2.1) | 6.0 | 12e3 | 5.5 | 940 s | 830 s |
| 32 | 1000 | 387(10) | 390(10) | 57 | 96e3 | 4.8 | 4900 s | 4200 s |

The time per sweep is 0.4 to 0.6 microseconds per event, so close to linear in the number of events.
The L = 32 run used 112 MB. A separate transverse-field Ising program gave chi/N = 6.697(28) at L = 4
and 15.20(10) at L = 6 (Monte Carlo values supplied with the task, not exact). Against the default moves
the cost at L = 4 falls from about 2100 s to 3.2 s. No ratio is quoted at L = 6 and above because the
default moves did not converge there in the runs above. The costs at L = 16 and 32 rest on 12 short
runs each and are rough.
