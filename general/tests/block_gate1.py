"""Gate 1: finite checks of the count laws, the one-spin kernel and the two-bit example."""
import math, itertools, sys
import numpy as np
from scipy.stats import poisson
import mpmath as mp
from block_ref import *

rng = np.random.default_rng(7)
worst = {}
def rec(name, v): worst[name] = max(worst.get(name, 0.0), float(v))

# ---- 1. divided differences: analytic equal nodes, multiprecision, beta scaling
for beta in (0.3, 1.0, 2.7):
    for q in range(0, 9):
        e = 0.37; rec('equal nodes', abs(F([e] * (q + 1), beta) / (math.exp(-beta * e) * beta ** q / math.factorial(q)) - 1))
    for trial in range(40):
        n = rng.integers(1, 9); E = rng.normal(0, 2, n)
        if trial % 3 == 0 and n > 2: E[1] = E[0]; E[-1] = E[0] + 1e-9          # repeated and nearly coincident nodes
        ref = F_mp(E, beta); rec('double vs mp', abs(F(E, beta) / float(ref) - 1))
        if trial % 3: rec('series vs bidiagonal expm (distinct nodes)', abs(F_expm(E, beta) / float(ref) - 1))
        rec('shift covariance', abs(F(E + 5.5, beta) / (math.exp(-beta * 5.5) * F(E, beta)) - 1))
        rec('beta scaling', abs(F(E * 2, beta / 2) * 2 ** (n - 1) / F(E, beta) - 1))

# ---- 2. local replacement identity with remainder
beta = 0.9
for trial in range(30):
    B = list(rng.normal(0, 1.5, rng.integers(0, 5))); E = rng.normal(); C = E + abs(rng.normal()) * 1.3
    rec('one-step identity', abs(F(B + [C], beta) + (C - E) * F(B + [E, C], beta) - F(B + [E], beta)) / F(B + [E], beta))
    s = 0.0
    for k in range(0, 60):
        s += (C - E) ** k * F(B + [C] * (k + 1), beta)
        rem = (C - E) ** (k + 1) * F(B + [E] + [C] * (k + 1), beta)       # exact remainder after the term k
        rec('finite remainder', abs(s + rem - F(B + [E], beta)) / F(B + [E], beta))

# ---- 3. the three count samplers give one joint law (mixed energies, equal energies with unequal references)
beta = 0.8
beta = 0.6
E = np.array([0.4, -0.3, 0.4, 0.4]); C = np.array([1.1, 0.2, 0.4, 0.9])      # occurrence 2 has lambda = 0; 0 and 3 equal energy
lam = C - E; tot = 0.0
for K in range(0, 4):
    for k in weak_compositions(4, K):
        d = count_law_direct(E, C, k, beta); tot += d
        for order in ([0, 1, 2, 3], [3, 1, 0, 2], [2, 0, 3, 1]):
            rec('successive vs direct', abs(count_law_successive(E, C, k, beta, order) - d))
        if K <= 2:
            for Lam in (lam.max(), 1.7 * lam.max(), 2.0):
                t, bound = count_law_thinning(E, C, k, beta, Lam, 13)
                rec('thinning vs direct', max(0.0, abs(t - d) - bound)); rec('thinning tail bound', bound)
for b in ([0, 0, 0, 0], [2, 0, 1, 3]):
    rec('allocation normalization', abs(allocation_probabilities(E, b, beta).sum() - 1))
# normalization of the direct law (exact remainder is positive; check the partial sums approach 1 from below)
big = sum(count_law_direct(E, C, k, beta) for K in range(0, 11) for k in weak_compositions(4, K))
assert 0 < 1 - big < 1e-5, big
rec('count law mass missing at K<=10', 1 - big)
# mean counts: E[sum k] = beta sum_r p_r(0) lambda_r
mean = sum(sum(k) * count_law_direct(E, C, k, beta) for K in range(0, 11) for k in weak_compositions(4, K))
rec('mean retained count', abs(mean - beta * (allocation_probabilities(E, [0] * 4, beta) * lam).sum()))

# ---- 4. one spin, H = E I - r X: kernel on the order q against the closed formula
def onespin(E0, r, eta, beta, qmax, Kcap, Lcap=None):
    M = Model(np.array([[E0, -r], [-r, E0]]), xs=[0, 1], ys=[0, 0])
    P = {}
    for q in range(0, qmax + 1, 2):
        p = tuple([0, 1] * (q // 2) + [0]) if q else (0,)
        row, miss = kernel_row(M, eta, p, beta, Kcap, Lcap); agg = {}
        for p2, pr in row.items(): agg[(p2[0], len(p2) - 1)] = agg.get((p2[0], len(p2) - 1), 0.0) + pr
        P[q] = (agg, miss)
    return P
E0, r, beta = 0.3, 0.8, 1.1
for eta in (0.0, 0.5, 0.8, 1.9):
    P = onespin(E0, r, eta, beta, 4, 6)
    for q, (agg, miss) in P.items():
        rec('one spin: omitted mass', abs(miss - poisson.sf(6, beta * eta)))
        for (root, u), pr in agg.items():
            f = 0.0
            for k in range(0, 7):
                if u > q + k or (eta == 0.0 and k): continue
                den = sum(math.comb(q + k, l) * r ** l * (eta ** (q + k - l) if q + k - l else 1.0) for l in range(0, q + k + 1, 2))
                f += poisson.pmf(k, beta * eta) * math.comb(q + k, u) * r ** u * (eta ** (q + k - u) if q + k - u else 1.0) / den
            rec('one spin: kernel vs formula', abs(pr - f / 2))                  # the new root is fair
        if eta == 0.0: assert set(u for (_, u) in agg) == {q}, 'order must be frozen at eta = 0'
# stationary law and detailed balance on a truncated order space, eta = r (rank one)
pi = lambda q: (beta * r) ** q / math.factorial(q) / math.cosh(beta * r)
P = onespin(E0, r, r, beta, 6, None, 10)
for q in P:
    for (root, u), pr in P[q][0].items():
        if u in P:
            back = sum(v for (rt, uu), v in P[u][0].items() if uu == q)
            fwd = sum(v for (rt, uu), v in P[q][0].items() if uu == u)
            rec('one spin: detailed balance', abs(pi(q) * fwd - pi(u) * back))
# K_null ~ Poisson(beta eta), uniform over weak compositions (q = 2, K = 2: six vectors of equal probability)
vals = [count_law_direct([E0] * 3, [E0 + 0.5] * 3, k, beta) for k in weak_compositions(3, 2)]
assert len(vals) == 6; rec('weak compositions uniform', max(vals) - min(vals)); rec('K_null Poisson', abs(sum(vals) - poisson.pmf(2, beta * 0.5)))
multinomial = [math.factorial(2) / math.prod(math.factorial(x) for x in k) / 9 for k in weak_compositions(3, 2)]
assert max(multinomial) / min(multinomial) == 2.0                               # a multinomial would not be uniform

# ---- 5. biased spin H = E0 + b Z - r X against the 2x2 exponential (root law and mean order by a counting field)
b = 0.45
M = Model(np.array([[E0 - b, -r], [-r, E0 + b]]), xs=[0, 1], ys=[0, 0])
paths = M.paths(16); w = np.array([M.weight(p, beta) for p in paths]); Z = w.sum()
Zex = np.trace(expm(-beta * M.H)).real; rec('biased spin: Z (q<=16)', abs(Z / Zex - 1))
h = 1e-5; Zt = lambda t: np.trace(expm(-beta * np.array([[E0 - b, -t * r], [-t * r, E0 + b]]))).real
qmean = (math.log(Zt(1 + h)) - math.log(Zt(1 - h))) / (2 * h)
rec('biased spin: <q> vs counting field', abs(sum(wi * (len(p) - 1) for wi, p in zip(w, paths)) / Z - qmean))
ix = {p: i for i, p in enumerate(paths)}
for eta in (0.0, 0.6, math.hypot(b, r) - b):                                     # last: rank-one reference
    Pm = np.zeros((len(paths), len(paths)))
    for i, p in enumerate(paths):
        if len(p) - 1 > 6: Pm[i, i] = 1.0; continue                             # long paths: identity (kept out of the check)
        row, miss = kernel_row(M, eta, p, beta, None, 10)
        for p2, pr in row.items():
            if p2 in ix: Pm[i, ix[p2]] += pr
    short = [i for i, p in enumerate(paths) if len(p) - 1 <= 6]
    flow = w[:, None] * Pm / Z
    rec('biased spin: detailed balance', np.abs(flow - flow.T)[np.ix_(short, short)].max())

# ---- 6. two-bit worked example (x = block bit, y = outside bit, state index 2*y + x as in the brief's fixture)
H = np.array([[.81, .3 + .4j, .46, .17j], [0, -.22, -.23 + .1j, .31], [0, 0, .14, 0], [0, 0, 0, .14]], complex)
H = H + np.triu(H, 1).conj().T
M2 = Model(H, xs=[0, 1, 0, 1], ys=[0, 0, 1, 1])
print('two-bit fixture: |H| magnitudes (departure-first)\n', np.round(M2.A, 4))
# H_abs partition function and mean phase by enumeration up to order 16 (independent of the kernel)
beta = 0.85
paths = M2.paths(9); w = np.array([M2.weight(p, beta) for p in paths]); ph = np.array([M2.phase(p) for p in paths])
Habs = np.diag(M2.E) - M2.A.T
print('Z_abs enumerated / exact (q<=9): %.8f   mean phase enumerated %.6f%+.1ej exact %.6f' % (
    w.sum() / np.trace(expm(-beta * Habs)).real, (w * ph).sum().real / w.sum(), (w * ph).sum().imag / w.sum(),
    np.trace(expm(-beta * H)).real / np.trace(expm(-beta * Habs)).real))
rec('two-bit: mean phase (q<=9)', abs((w * ph).sum() / w.sum() - np.trace(expm(-beta * H)).real / np.trace(expm(-beta * Habs)).real))
ix = {p: i for i, p in enumerate(paths)}; Pm = np.zeros((len(paths),) * 2); eta = 0.38
short = [i for i, p in enumerate(paths) if len(p) - 1 <= 4]
for i in short:
    row, miss = kernel_row(M2, eta, paths[i], beta, None, 7)
    for p2, pr in row.items():
        if p2 in ix: Pm[i, ix[p2]] += pr
flow = w[:, None] * Pm
rec('two-bit: detailed balance (q<=4, L<=7)', np.abs(flow - flow.T)[np.ix_(short, short)].max() / w.sum())

print()
for k, v in worst.items(): print('%-42s %.3e' % (k, v))
tol = {'series vs bidiagonal expm (distinct nodes)': 1e-6, 'thinning tail bound': 1.0, 'count law mass missing at K<=10': 1e-6, 'biased spin: Z (q<=16)': 1e-8, 'count law mass missing at K<=10': 1e-5,
       'biased spin: <q> vs counting field': 1e-6, 'two-bit: mean phase (q<=9)': 1e-4, 'one spin: omitted mass': 1e-12}
bad = [k for k, v in worst.items() if v > tol.get(k, 2e-11)]
print('PASS' if not bad else 'FAIL: %s' % bad); sys.exit(bool(bad))
