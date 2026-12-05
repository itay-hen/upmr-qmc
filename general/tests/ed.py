#!/usr/bin/env python3
"""Exact diagonalization reference for upmr (independent of the C++ amplitude code).

Reads the same model files (--spec or --pauli/--pobs), builds every operator as explicit Kronecker
products (Jordan-Wigner strings for fermions), and prints the quantities upmr reports:
E, E2, Cv, q, Ediag, H_<tag>, <A>, C[A,B](tau), chi[A,B] = int_0^beta C, J[A] = int_0^{beta/2} tau C_AA,
fidsus[A] = J[A] - beta^2/8 <A>^2.
"""
import argparse, sys
import numpy as np
import scipy.sparse as sps

def local(kind, d):
    if kind == 'F':
        c = np.array([[0., 1.], [0., 0.]]); return dict(c=c, cd=c.T.copy(), n=np.diag([0., 1.]), I=np.eye(2), JW=np.diag([1., -1.]))
    if kind == 'S':
        S = (d - 1) / 2; m = np.arange(d) - S
        Sp = np.zeros((d, d))
        for v in range(d - 1): Sp[v + 1, v] = np.sqrt(S * (S + 1) - m[v] * (m[v] + 1))
        r = dict(Sp=Sp, Sm=Sp.T.copy(), Sz=np.diag(m), I=np.eye(d))
        if d == 2: r.update(X=np.array([[0., 1.], [1., 0.]]), Y=np.array([[0., 1j], [-1j, 0.]]), Z=np.diag([-1., 1.]))
        return r
    nmax = d; b = np.diag(np.sqrt(np.arange(1, nmax + 1.)), 1)
    return dict(b=b, bd=b.T.copy(), nb=np.diag(np.arange(nmax + 1.)), I=np.eye(nmax + 1))

class Spec:
    def __init__(s):
        s.comps = []; s.H = []; s.obs = {}; s.cons = {}; s.canonical = False; s.root = None
    def dims(s): return [2 if k == 'F' else (d if k == 'S' else d + 1) for k, d in s.comps]

def parse_ops(tokens, k):
    ops = []
    for i in range(k):
        o, c = tokens[2 * i], int(tokens[2 * i + 1]); ops.append((o, c))
    return ops

def load_spec(fn):
    sp = Spec()
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith('#'): continue
        kw = t[0]
        if kw == 'comp':
            if t[1] == 'F': sp.comps.append(('F', 2))
            elif t[1] in ('S', 'Q'): sp.comps.append(('S', int(t[2])))
            else: sp.comps.append(('B', int(t[2])))
        elif kw == 'canonical': sp.canonical = bool(int(t[1]))
        elif kw == 'root': sp.root = [int(x) for x in t[1:]]
        elif kw == 'term':
            coef = complex(float(t[2]), float(t[3])); k = int(t[4]); sp.H.append((t[1], coef, parse_ops(t[5:], k)))
        elif kw in ('obs', 'conserve'):
            coef = float(t[2]); k = int(t[3]); d = sp.obs if kw == 'obs' else sp.cons
            d.setdefault(t[1], []).append((coef, parse_ops(t[4:], k)))
        elif kw == 'obsc':
            coef = complex(float(t[2]), float(t[3])); k = int(t[4]); sp.obs.setdefault(t[1], []).append((coef, parse_ops(t[5:], k)))
    return sp

def read_pauli(fn):
    out = []; nq = 0
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith('#'): continue
        coef = float(t[0])
        if coef == 0: continue
        ops = []; pat = ''
        for i in range(1, len(t) - 1, 2):
            q = int(t[i]); P = {'1': 'X', '2': 'Y', '3': 'Z'}.get(t[i + 1], t[i + 1].upper()); ops.append((P, q - 1)); nq = max(nq, q); pat += P
        out.append((''.join(sorted(pat)) or 'I', coef, ops))
    return out, nq

def load_pauli(fn, pobs):
    sp = Spec(); H, nq = read_pauli(fn); sp.comps = [('S', 2)] * nq; sp.H = H
    for name, f in pobs:
        o, _ = read_pauli(f); sp.obs[name] = [(c, ops) for _, c, ops in o]
    return sp

def build(sp):
    dims = sp.dims(); L = [local(k, d) for k, d in sp.comps]; nc = len(dims); D = int(np.prod(dims))
    ferm = [i for i, (k, _) in enumerate(sp.comps) if k == 'F']
    cache = {}
    def el(o, c):
        if (o, c) in cache: return cache[(o, c)]
        if o.startswith('K:'):
            a, b = map(int, o.split(':')[1:]); n = dims[c]; f = np.zeros((n, n)); f[a, b] = 1.0
        else: f = L[c][o]
        M = sps.csr_matrix(np.array([[1.0 + 0j]]))
        for j in range(nc):
            if j == c: g = f
            elif o in ('c', 'cd') and j in ferm and j < c: g = L[j]['JW']
            else: g = np.eye(dims[j])
            M = sps.kron(M, sps.csr_matrix(g), format='csr')
        cache[(o, c)] = M; return M
    def string(coef, ops):
        M = coef * sps.identity(D, dtype=complex, format='csr')
        for o, c in ops: M = M @ el(o, c)
        return M.tocsr()
    return D, string

def thermal(sp, beta, corr=(), taus=(), chi=(), fid=()):
    D, string = build(sp)
    Z0 = lambda: sps.csr_matrix((D, D), dtype=complex)
    H = Z0(); tagm = {}; Hoff = Z0(); Hd = Z0()
    for tag, coef, ops in sp.H:
        M = string(coef, ops); H = H + M
        if abs(M - sps.diags(M.diagonal())).max() == 0: Hd = Hd + M
        else: Hoff = Hoff + M; tagm[tag] = tagm.get(tag, Z0()) + M
    assert abs(H - H.conj().T).max() < 1e-10, "H not Hermitian"
    O = {k: sum((string(c, ops) for c, ops in v), Z0()) for k, v in sp.obs.items()}
    O['Hdiag'] = Hd; O['Hoff'] = Hoff
    # sector
    vals = np.indices(sp.dims()).reshape(len(sp.dims()), -1)
    sel = np.ones(D, bool); root = sp.root or [0] * len(sp.comps)
    ferm = [i for i, (k, _) in enumerate(sp.comps) if k == 'F']
    if sp.canonical: sel &= vals[ferm].sum(0) == sum(root[i] for i in ferm)
    ridx = int(np.ravel_multi_index(root, sp.dims()))
    for name, v in sp.cons.items():
        C = np.real(sum((string(c, ops) for c, ops in v), Z0()).diagonal()); sel &= np.abs(C - C[ridx]) < 1e-9
    I = np.where(sel)[0]
    if len(I) < D:
        leak = abs(H[I][:, np.where(~sel)[0]]).max() if (~sel).any() else 0
        assert leak < 1e-12, "H connects the sector to its complement"
    sub = lambda M: M[I][:, I].toarray()
    Hs = sub(H)
    if np.abs(Hs.imag).max() == 0: Hs = Hs.real
    import scipy.linalg as sla
    w, V = sla.eigh(Hs, driver='evr'); w0 = w.min(); ws = w - w0
    p = np.exp(-beta * ws); Z = p.sum(); p /= Z
    rot = lambda M: V.conj().T @ sub(M) @ V
    ev = lambda M: float(np.real(np.sum(p * np.diag(rot(M)))))
    r = {'E': float(p @ w), 'E2': float(p @ w ** 2)}; r['Cv'] = beta ** 2 * (r['E2'] - r['E'] ** 2)
    r['q'] = -beta * ev(Hoff); r['Ediag'] = ev(Hd)
    for t, M in tagm.items(): r['H_' + t] = ev(M)
    for k, M in O.items(): r[k] = ev(M); r[k + '_root'] = r[k]
    ea = np.exp(-beta * ws) / Z
    def Cmat(A, B, tau):
        Ar, Br = rot(O[A]), rot(O[B])
        return float(np.real(np.sum(np.exp(-(beta - tau) * ws)[:, None] * Ar * np.exp(-tau * ws)[None, :] * Br.T) / Z))
    for A, B in corr:
        for t in taus: r['C[%s,%s](%g)' % (A, B, t)] = Cmat(A, B, t)
    wm, wn = ws[:, None], ws[None, :]; Dl = wn - wm
    for A, B in chi:
        Ar, Br = rot(O[A]), rot(O[B])
        with np.errstate(divide='ignore', invalid='ignore'):
            K = np.where(np.abs(beta * Dl) < 1e-10, beta * np.exp(-beta * wm), (np.exp(-beta * wm) - np.exp(-beta * wn)) / np.where(Dl == 0, 1, Dl))
        r['chi[%s,%s]' % (A, B)] = float(np.real(np.sum(K * Ar * Br.T)) / Z)
    h = beta / 2
    for A in fid:
        Ar = rot(O[A]); x = h * Dl
        with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
            big = (np.exp(-beta * wm) - np.exp(-h * (wm + wn)) * (1 + x)) / np.where(Dl == 0, 1, Dl) ** 2
            small = np.exp(-beta * wm) * h ** 2 * (0.5 - x / 3 + x ** 2 / 8 - x ** 3 / 30)
            K = np.where(np.abs(x) < 1e-2, small, big)
        J = float(np.real(np.sum(K * Ar * Ar.T)) / Z)
        r['J[%s]' % A] = J; r['fidsus[%s]' % A] = J - beta ** 2 / 8 * r[A] ** 2
    r['dim'] = len(I)
    return r

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--spec'); ap.add_argument('--pauli'); ap.add_argument('--pobs', action='append', default=[])
    ap.add_argument('--beta', type=float, required=True)
    ap.add_argument('--corr', action='append', default=[]); ap.add_argument('--tau', default='')
    ap.add_argument('--chi', action='append', default=[]); ap.add_argument('--fidsus', action='append', default=[])
    a = ap.parse_args()
    sp = load_spec(a.spec) if a.spec else load_pauli(a.pauli, [x.split('=') for x in a.pobs])
    taus = [float(x) for x in a.tau.split(',') if x]
    r = thermal(sp, a.beta, [tuple(c.split(':')) for c in a.corr], taus, [tuple(c.split(':')) for c in a.chi], a.fidsus)
    for k, v in r.items(): print('ED', k, '%.15g' % v)
