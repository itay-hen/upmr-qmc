# Spin-½ PMR-QMC

Use `spin_half.hpp` for a Hermitian Pauli Hamiltonian. The engine evaluates the physical divided difference at the requested β and the magnitude of the product of the hopping amplitudes. It uses sparse XOR masks and parity in 64-bit lanes, with a scalar walk for conditional block draws. The phase, including the order sign, belongs in estimators. Supply one sampler per worker and fixed Hamiltonian, temperature and sector.

## Minimal example

```cpp
#include "spin_half.hpp"
#include <iostream>

int main() {
    pmr37::SpinModel m(3);
    for (int j=0; j<3; ++j) {
        m.diagonal.push_back({-.7,{j,(j+1)%3}});
        m.hop({j},-.85);
    }
    pmr37::SpinHalf s(m,1.15,-1,17);
    double sum=0;
    int visits=0;
    for (int i=0; i<200000; ++i) {
        s.step();
        if (i<10000 || !s.closed()) continue;
        sum+=s.diagonal()-s.word().size()/s.inverse_temperature();
        ++visits;
    }
    std::cout << sum/visits << '\n'; // sign-free example only
}
```

From this directory, save the example as example.cpp and run

    c++ -O3 -std=c++17 example.cpp closed_proposal.cpp -o example
    ./example

Bits are 0 and 1. Each term in `diagonal` or `hopping[t]` is a coefficient times the product of (2 bit − 1) over its site list, evaluated **before** the flip. Use unique nonempty flip masks in host order and sum terms with identical flips in one group. The `spin_model` helper converts legacy PMR arrival masks, including sign changes on flipped Z factors. Use `diagonal_table` for small real tables in most-significant-site-first order. The caller supplies a Hermitian Hamiltonian, including any matrix-element zeros.

With `fixed_ones >= 0`, the initial root and all subsequent roots have that many one bits. For a canonical thermal sector use a Hamiltonian conserving that number. Test connectivity of the admissible roots. A diagonal Hamiltonian in a fixed sector needs additional host moves to exchange occupied and empty sites.

## Move selectors

Call `step(pmr37::Move::timed)` for one attempt, or `step()` for a uniform choice from the applicable default menu. A missing window, forbidden amplitude or incompatible support gives a self-loop. The 14 v37 families and the three further proposals have the following selectors.

| Update | Selector |
|---|---|
| Basis change, one spin or label displacement | basis, label |
| Neighbor interchange | swap |
| Adjacent or separated inverse pairs | pair, separated |
| Subcycle and amplitude-weighted triangle | subcycle, split_join |
| Cycle re-rooting, Metropolis or conditional | reroot, reroot_hb |
| Inner-loop reversal | reversal |
| Segment exchange, both orientations | exchange |
| Relation-group refresh, uniform or confluent gaps, or weighted replay | refresh, confluent, weighted_refresh |
| Head worm, uniform or amplitude-weighted label | worm, supported_worm |
| Open-word rotation | rotation |
| Block history without times | block |
| Block trajectory with a time lift | timed |
| Space-time exchange cluster | cluster |
| Fixed-length endpoint bridge | bridge |
| Rooted Euler tour | euler |
| Paired subcycle edits | composite |

The default `mixture` uses uniform worm labels and uniform refresh gaps. Choose `supported_worm` or `confluent` explicitly for the more expensive alternatives. The weighted replay is a separate move. The bridge width is two. Trajectories use blocks with dimension at most 16. Exchange clusters require a time lift and a compatible pair. The no-times kernel draws sites and two-site flip supports. Relation groups include fundamental binary circuits. Short templates have length at most four (three above 64 labels). Fixed-order moves alone generally cannot equilibrate a chain.

## Using a different host

Compile `closed_proposal.cpp` once as its own C++17 translation unit, without application macros. For hosts using `pmr37::host_move`, set e.g. `-DPMR_SPIN_MOVE=timed` on the host translation unit to override `mixture`. The standalone `upmr --moves v37` uses its own sweep schedule with the same physical kernels and enables packed evaluation for compatible Pauli terms.

* Persistent walks can enter the open sector. Measure at scheduled closed visits, keeping repeats. Use phase-weighted sums divided by the sum of phases for a signed or complex model. The closed estimator `energy2()` differentiates the divided difference twice. Squaring the one-visit energy estimator would give a biased second moment.
* For a closed host, pass copies of root and word to `draw(root,word,seed,correction,move)` with a fresh seed. False means a self-loop. A worm call makes eight attempts and rejects open endpoints without retrying. A rotation call mixes worm and rotation steps over the same fixed length. A true result replaces the copies and returns log W(old) − log W(new) for the physical modulus W. Keep the new state directly for that law subject to any common support limits. For target T use log T(new) − log T(old) + correction in the outer Metropolis test, including any extra marked-choice or tag probabilities. For a time-resolved state, `times()` draws the conditional ordered times on [0,β] when a lift exists.
* Each draw imports its input anew. Reload the accepted host state with `load` before switching from proposal calls to persistent steps. A closed host still needs its ordinary moves for connectivity. In particular the even-length worm excursion cannot by itself change order parity.
* The general `Proposal` class remains available for nonbinary or directed hosts with an external acceptance test.

## Reproducible tests and efficiency

    make test-v37
    make test-spin
    python3 tests/spin_ed.py --sites 9 --start 1010000
    python3 tests/spin_ed.py --seeds 36 --start 2010000 --arms swap
    python3 tests/spin_ed.py --sites 6 --seeds 36 --start 2110000 --arms label
    python3 tests/spin_ed.py --signed --seeds 48 --start 2310000 --arms swap

The deterministic test covers an imaginary arrival factor, ordered times, 129 spins, forbidden hops, a fixed sector and an analytic proposal ratio. The statistical test builds a dense Pauli Hamiltonian independently in NumPy. It checks E, E², Z at site zero and mean expansion order on interacting rings at β = 1.15. A frustrated bond in the signed test provides a separate check of the mean sign and three signed numerators against the absolute partition function.

Each arm uses 12 independent seeds, 4,000 warmup intervals and 24,000 recorded intervals per seed by default. The gate requires observed changes during warmup and deviations below six between-seed standard errors. This regression test cannot establish balance. For individual moves, six random background attempts (basis, swap, pair, subcycle) precede the tested attempt. Rotation gets a worm attempt too. The baseline has seven background draws. The persistent mixture has seven menu draws. For comparable host costs, host_old, host_native and host_timed each add a single imported update after seven background draws, with the auxiliary proposal, physical mixture and physical timed draw respectively.

The CSV reports pooled effective samples per process CPU second for three observables. It keeps open ticks at zero influence in the autocorrelation series and uses a window of six estimated statistical inefficiencies. The clock includes proposals, imports and measurements, excluding setup, warmup, file output and diagonalization. The signed rates describe the numerators. Compare like observables and schedules on the same machine. Test the intended system sizes, phase and slow modes before choosing a production schedule.
