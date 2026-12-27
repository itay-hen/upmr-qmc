"""Fault injection (each planted bug must break detailed balance) and the exterior-only oracle (construction B)."""
import numpy as np, math, itertools
from scipy.linalg import expm
import block_ref as ref
from block_ref import *
H = np.array([[.81, .3 + .4j, .46, .17j], [0, -.22, -.23 + .1j, .31], [0, 0, .14, 0], [0, 0, 0, .14]], complex); H = H + np.triu(H, 1).conj().T
M = Model(H, xs=[0, 1, 0, 1], ys=[0, 0, 1, 1]); beta = 0.85; eta = 0.38
paths = M.paths(4); w = np.array([M.weight(p, beta) for p in paths]); ix = {p: i for i, p in enumerate(paths)}
def residual():
    P = np.zeros((len(paths),) * 2)
    for i, p in enumerate(paths):
        row, _ = kernel_row(M, eta, p, beta, None, 6)
        for p2, pr in row.items():
            if p2 in ix: P[i, ix[p2]] += pr
    f = w[:, None] * P / w.sum(); return np.abs(f - f.T).max()
print('correct kernel                         balance residual %.2e' % residual())
orig_T, orig_law, orig_F = ref.transfers, ref.count_law_direct, ref.F
def bug_T(kind):
    def T(M_, eta_, glist):
        Ts = orig_T(M_, eta_, glist)
        for (y, y2), t in zip(zip(glist, glist[1:]), Ts):
            if y != y2:
                if kind == 'drop exterior factor': t[t > 0] = 1.0
                if kind == 'freeze old label': t[~np.eye(len(t), dtype=bool)] = 0.0
        return Ts
    return T
for kind in ('drop exterior factor', 'freeze old label'):
    ref.transfers = bug_T(kind)
    try: print('%-38s balance residual %.2e' % (kind, residual()))
    except AssertionError: print('%-38s zero normalizer (support lost)' % kind)
ref.transfers = orig_T
ref.count_law_direct = lambda E, C, k, b: math.exp(-b * (np.asarray(C) - np.asarray(E)).sum()) * math.prod((b * l) ** kk / math.factorial(kk) if kk else 1.0 for l, kk in zip(np.asarray(C) - np.asarray(E), k))
print('%-38s balance residual %.2e' % ('independent Poisson counts', residual()))
ref.count_law_direct = lambda E, C, k, b: orig_law(list(E[:-1]), list(C[:-1]), k[:-1], b) if len(E) > 1 and k[-1] == 0 else (orig_law(E, C, k, b) if len(E) == 1 else 0.0)
print('%-38s balance residual %.2e' % ('omit the last (root) occurrence', residual()))
ref.count_law_direct = orig_law
ref.F = lambda nodes, b: orig_F(nodes, b) / b ** (len(nodes) - 1)
print('%-38s balance residual %.2e' % ('drop beta^q from the DD', residual()))
ref.F = orig_F

# ---- construction B: lifted matrix; Z_Y sums exactly the collapsed histories with exterior skeleton Y
d = 2
def skeleton(p):
    ys = [int(M.ys[z]) for z in p]; return tuple([ys[0]] + [b for a, b in zip(ys, ys[1:]) if b != a])
big = M.paths(10); wb = np.array([M.weight(p, beta) for p in big])
for Y in ((0,), (0, 1, 0), (1, 0, 1), (0, 1, 0, 1, 0)):
    m = len(Y) - 1; D = np.zeros(((m + 1) * d,) * 2)
    for j, y in enumerate(Y):
        zs = [M.zof[(x, y)] for x in range(d)]
        D[j * d:(j + 1) * d, j * d:(j + 1) * d] = M.A[np.ix_(zs, zs)] - np.diag(M.E[zs])
        if j < m:
            z2 = [M.zof[(x, Y[j + 1])] for x in range(d)]; D[j * d:(j + 1) * d, (j + 1) * d:(j + 2) * d] = M.A[np.ix_(zs, z2)]
    ZY = np.trace(expm(beta * D)[:d, m * d:(m + 1) * d]); enum = sum(wi for wi, p in zip(wb, big) if skeleton(p) == Y)
    print('Y = %-16s Z_Y lifted %.10f  enumerated (q<=10) %.10f' % (Y, ZY, enum))
# one application of A from a fixed history is not the exterior-only conditional
Y = (0, 1, 0); cond = {p: wi for wi, p in zip(wb, big) if skeleton(p) == Y}; tot = sum(cond.values())
p0 = (0, 3, 0)                                                     # 00 -> 11 -> 00 in the (x, y) labelling: both bits flip together
row, miss = kernel_row(M, eta, p0, beta, 8)
tv = 0.5 * sum(abs(row.get(p, 0.0) - cond.get(p, 0.0) / tot) for p in set(row) | set(cond))
print('total variation between one A step from %s and the exterior-only conditional: %.4f (omitted mass %.1e)' % (p0, tv, miss))
print('A keeps its start with probability %.4f; the exterior-only conditional gives it %.4f' % (row.get(p0, 0), cond[p0] / tot))
