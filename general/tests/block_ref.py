"""Independent finite reference for the discrete block-history update (construction A).

States are integers 0..n-1 of a dense Hermitian H. A block decomposition is two integer arrays xs, ys with
z <-> (xs[z], ys[z]) one to one on the allowed states. Departure-first magnitudes A[z, z'] = |H[z', z]|.
A rooted closed path is a tuple (z_0, ..., z_q = z_0); for q = 0 it is (z_0,).
Nothing here uses the C++ code.
"""
import itertools, math
from functools import lru_cache
import numpy as np
from scipy.linalg import expm
import mpmath as mp


def F(nodes, beta):
    """F_beta(E_0..E_q) = exp(beta t)[-E_0, ..., -E_q] > 0, as an entry of a bidiagonal matrix exponential."""
    return _F(tuple(sorted(float(e) for e in nodes)), float(beta))


@lru_cache(None)
def _F(nodes, beta):
    # positive series: exp[x_0..x_n] = e^lo sum_m h_m(x - lo) / (m + n)!, x = -beta E (no cancellation)
    x = -beta * np.array(nodes); lo = x.min(); y = x - lo; n = len(y) - 1
    M = int(3 * y.max() + 60); h = np.zeros(M + 1); h[0] = 1.0
    for v in y:
        if v:
            for m in range(1, M + 1): h[m] += v * h[m - 1]
    fac = np.cumprod(np.concatenate(([1.0], 1.0 / np.arange(n + 1, n + M + 1)))) / math.factorial(n)
    return math.exp(lo) * float(h @ fac) * beta ** n


def F_expm(nodes, beta):
    n = len(nodes)
    T = np.diag(-np.array(nodes, float)) + np.diag(np.ones(n - 1), 1)
    return expm(beta * T)[0, -1]


def F_mp(nodes, beta, dps=60):
    """Same quantity in multiprecision (Taylor series of the bidiagonal exponential, shifted to positive terms)."""
    with mp.workdps(dps):
        x = [-mp.mpf(e) * mp.mpf(beta) for e in nodes]; lo = min(x); y = [v - lo for v in x]; n = len(y) - 1
        # exp[x_0..x_n] = e^lo * sum_m h_m(y) / (m+n)!, h_m complete homogeneous symmetric polynomial
        h = [mp.mpf(1)] + [mp.mpf(0)] * 160
        for v in y:
            for m in range(1, len(h)): h[m] += v * h[m - 1]
        s = mp.fsum(h[m] / mp.factorial(m + n) for m in range(len(h)))
        return mp.e ** lo * s * mp.mpf(beta) ** n


class Model:
    def __init__(self, H, xs, ys, root_mask=None):
        H = np.asarray(H, complex); assert np.allclose(H, H.conj().T)
        self.H = H; self.n = len(H); self.E = H.diagonal().real.copy()
        self.A = np.abs(H.T).copy(); np.fill_diagonal(self.A, 0.0)
        self.xs = np.asarray(xs); self.ys = np.asarray(ys)
        self.zof = {(int(x), int(y)): z for z, (x, y) in enumerate(zip(xs, ys))}
        self.xvals = {}
        for z in range(self.n): self.xvals.setdefault(int(self.ys[z]), []).append(int(self.xs[z]))
        self.root_mask = np.ones(self.n, bool) if root_mask is None else np.asarray(root_mask, bool)

    rule = 'max'

    def reference(self, y, eta):
        X = self.xvals[y]; e = [self.E[self.zof[(x, y)]] for x in X]
        if self.rule == 'rankone' and len(X) == 2:
            r = self.A[self.zof[(X[0], y)], self.zof[(X[1], y)]]
            if r > 0: return 0.5 * (e[0] + e[1]) + math.hypot(0.5 * (e[0] - e[1]), r)     # (C - e0)(C - e1) = r^2
        return max(e) + eta

    def weight(self, p, beta):
        w = F(self.E[list(p)], beta)
        for a, b in zip(p, p[1:]): w *= self.A[a, b]
        return w

    def phase(self, p):
        ph = 1.0 + 0j
        for a, b in zip(p, p[1:]): ph *= -self.H[b, a] / self.A[a, b]
        return ph

    def paths(self, qmax):
        """All rooted closed paths with positive weight and order <= qmax (root in the mask)."""
        nb = [np.nonzero(self.A[z])[0] for z in range(self.n)]
        out = []
        def rec(p):
            if p[-1] == p[0] and (len(p) > 1): out.append(tuple(p))
            if len(p) - 1 == qmax: return
            for b in nb[p[-1]]: rec(p + [int(b)])
        for z in range(self.n):
            if self.root_mask[z]: out.append((z,)); rec([z])
        return out


def weak_compositions(parts, total):
    for c in itertools.combinations_with_replacement(range(parts), total):
        yield tuple(np.bincount(c, minlength=parts)) if total else (0,) * parts


def count_law_direct(E, C, k, beta):
    lam = np.asarray(C) - np.asarray(E)
    val = F(np.repeat(C, 1 + np.asarray(k)), beta) / F(E, beta)
    for l, kk in zip(lam, k): val *= l ** int(kk) if kk else 1.0
    return val


def count_law_successive(E, C, k, beta, order=None):
    """Product of the stop / add probabilities of the scalar-ratio sampler, occurrences processed in `order`."""
    cur = list(E); prob = 1.0
    for r in (order if order is not None else range(len(E))):
        lam = C[r] - E[r]
        for _ in range(int(k[r])):
            prob *= lam * F(cur + [C[r]], beta) / F(cur, beta); cur = cur + [C[r]]
        nxt = list(cur); nxt[r] = C[r]
        prob *= F(nxt, beta) / F(cur, beta); cur = nxt
    return prob


def count_law_thinning(E, C, k, beta, Lam, Nmax):
    """Poisson(beta Lam) candidates allocated by confluent ratios from the old full DD, then binomial thinning.
    Returns (probability summed over N <= Nmax, bound on the neglected mass)."""
    E = np.asarray(E, float); lam = np.asarray(C) - E; k = np.asarray(k); n = len(E); K = int(k.sum())
    if Lam == 0: return (1.0 if K == 0 else 0.0), 0.0
    tot = 0.0; FE = F(E, beta)
    for N in range(K, Nmax + 1):
        pois = math.exp(-beta * Lam) * (beta * Lam) ** N / math.factorial(N)
        for d in weak_compositions(n, N - K):
            b = k + np.asarray(d)
            alloc = math.factorial(N) * F(np.repeat(E, 1 + b), beta) / (beta ** N * FE)
            thin = 1.0
            for r in range(n):
                p = lam[r] / Lam
                thin *= math.comb(int(b[r]), int(k[r])) * (p ** int(k[r]) if k[r] else 1.0) * ((1 - p) ** int(d[r]) if d[r] else 1.0)
            tot += pois * alloc * thin
    from scipy.stats import poisson
    return tot, float(poisson.sf(Nmax, beta * Lam))


def allocation_probabilities(E, b, beta):
    E = np.asarray(E, float); nodes = np.repeat(E, 1 + np.asarray(b))
    return np.array([(1 + b[r]) * F(list(nodes) + [E[r]], beta) / (beta * F(nodes, beta)) for r in range(len(E))])


def transfers(M, eta, glist):
    """Transfer matrices along a retained exterior list (list of y values, one per position), as dicts of arrays
    indexed by the allowed block values of the two exterior states."""
    Ts = []
    for y, y2 in zip(glist, glist[1:]):
        X, X2 = M.xvals[y], M.xvals[y2]; T = np.zeros((len(X), len(X2)))
        for i, x in enumerate(X):
            for j, x2 in enumerate(X2):
                z, z2 = M.zof[(x, y)], M.zof[(x2, y2)]
                T[i, j] = (M.reference(y, eta) - M.E[z]) if z == z2 else M.A[z, z2]
        Ts.append(T)
    return Ts


def conditional_given_list(M, eta, glist):
    """Exact law of the collapsed path given the retained exterior list: dict path -> probability."""
    Ts = transfers(M, eta, glist); X0 = M.xvals[glist[0]]; out = {}; tot = 0.0
    L = len(glist) - 1
    if L == 0:
        for x in X0:
            z = M.zof[(x, glist[0])]
            if M.root_mask[z]: out[(z,)] = 1.0; tot += 1.0
    else:
        for xseq in itertools.product(*[range(len(M.xvals[y])) for y in glist[:-1]]):
            z0 = M.zof[(X0[xseq[0]], glist[0])]
            if not M.root_mask[z0]: continue
            full = xseq + (xseq[0],); w = 1.0
            for j, T in enumerate(Ts):
                w *= T[full[j], full[j + 1]]
                if w == 0: break
            if w == 0: continue
            zs = [M.zof[(M.xvals[y][i], y)] for y, i in zip(glist, full)]
            # delete a step iff it is an unchanged-exterior slot with unchanged block (i.e. the full state repeats)
            col = [zs[0]] + [b for a, b in zip(zs, zs[1:]) if b != a]
            out[tuple(col)] = out.get(tuple(col), 0.0) + w; tot += w
    assert tot > 0
    return {p: w / tot for p, w in out.items()}


def kernel_row(M, eta, p, beta, Kcap, Lcap=None):
    """Exact transition row of construction A from path p, null counts truncated at total Kcap.
    Returns (dict new path -> probability, omitted mass)."""
    E = M.E[list(p)]; yold = [int(M.ys[z]) for z in p]; C = np.array([M.reference(y, eta) for y in yold])
    row = {}; mass = 0.0
    if Lcap is not None: Kcap = Lcap - (len(p) - 1)       # a cap on the list length is common to both directions
    for K in range(Kcap + 1):
        for k in weak_compositions(len(p), K):
            pk = count_law_direct(E, C, k, beta)
            if pk == 0: continue
            mass += pk
            glist = [y for y, kk in zip(yold, k) for _ in range(1 + kk)]
            for p2, pr in conditional_given_list(M, eta, glist).items(): row[p2] = row.get(p2, 0.0) + pk * pr
    return row, 1.0 - mass


def bits_model(H, nq, block):
    """Qubit model in the index convention of tests/ed.py (component 0 most significant)."""
    n = 1 << nq; xs = np.zeros(n, int); ys = np.zeros(n, int)
    for z in range(n):
        bits = [(z >> (nq - 1 - c)) & 1 for c in range(nq)]
        xs[z] = sum(bits[c] << i for i, c in enumerate(block))
        ys[z] = sum(bits[c] << i for i, c in enumerate([c for c in range(nq) if c not in block]))
    return Model(H, xs, ys)
