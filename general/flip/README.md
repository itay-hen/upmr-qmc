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
