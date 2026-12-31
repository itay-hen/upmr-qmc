#!/usr/bin/env python3
"""Read a --grid file, and test --grid against exact diagonalization. Run from general/: flip/grid.py"""
import math, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

def load(name):
    """header dict and array [bin][operator Z,X][frequency][k1][k2]... (complete bins only)"""
    with open(name, 'rb') as f:
        t = f.readline().decode().split(); x = np.fromfile(f, np.float32)
    assert t[0] == 'UPMR-GRID' and t[1] == '1'
    i, j = t.index('dims'), t.index('freqs')
    h = dict(beta=float(t[3]), per=int(t[5]), bins=int(t[7]), dims=[int(v) for v in t[i + 1:j]], freqs=[int(v) for v in t[j + 1:]])
    shape = [2, len(h['freqs'])] + h['dims']; m = int(np.prod(shape))
    return h, x[:len(x) // m * m].reshape([-1] + shape).astype(float)

def write_spec(name, dims, J, G):
    """anisotropic Ising couplings J[d] along dimension d, periodic; each site has its own coordinates in mixed radix"""
    n = int(np.prod(dims)); H = np.zeros((2 ** n, 2 ** n)); X = np.array([[0, 1], [1, 0.]]); Z = np.diag([-1., 1])
    site = lambda o, i: np.kron(np.kron(np.eye(2 ** i), o), np.eye(2 ** (n - i - 1)))
    with open(name, 'w') as f:
        for i in range(n): f.write('comp S 2\n')
        for i in range(n):
            f.write(f'term x {-G} 0 1 X {i}\n'); H -= G * site(X, i)
            c = np.unravel_index(i, dims)
            for d, L in enumerate(dims):
                e = list(c); e[d] = (e[d] + 1) % L; j = int(np.ravel_multi_index(e, dims))
                if j == i or (L == 2 and c[d]): continue
                f.write(f'term z {-J[d]} 0 2 Z {i} Z {j}\n'); H -= J[d] * site(Z, i) @ site(Z, j)
    return H, [[site(o, i) for i in range(n)] for o in (Z, X)]

def exact(H, ops, dims, beta, freqs):
    e, v = np.linalg.eigh(H); p = np.exp(-beta * (e - e[0])); p /= p.sum(); de = e[:, None] - e[None, :]; n = len(ops[0])
    r = np.array([np.unravel_index(i, dims) for i in range(n)]); out = np.zeros([2, len(freqs), n])
    for o in range(2):
        m = np.array([v.T @ a @ v for a in ops[o]])
        for w, k in enumerate(freqs):
            om = 2 * math.pi * k / beta
            with np.errstate(divide='ignore', invalid='ignore'): ker = (p[None, :] - p[:, None]) * de / (om * om + de * de)
            ker = np.where(np.abs(de) < 1e-11, beta * p[:, None] if k == 0 else 0.0, ker)
            for q in range(n):
                a = np.tensordot(np.exp(-2j * math.pi * (r / np.array(dims)) @ r[q]), m, 1)
                out[o, w, q] = (ker * np.abs(a) ** 2).sum() / n
    return out.reshape([2, len(freqs)] + list(dims))

def test(dims, J, G, beta, freqs, seeds, sweeps, jobs):
    with tempfile.TemporaryDirectory() as d:
        spec = d + '/s'; ref = exact(*write_spec(spec, dims, J, G), dims, beta, freqs)
        def run(s):
            r = subprocess.run(['./upmr', '--spec', spec, '--beta', str(beta), '--flip-hb', '--timed', '--therm', '1000', '--sweeps', str(sweeps), '--bins', '10', '--seed', str(4000 + s),
                '--grid', ','.join(map(str, dims)), '--grid-freq', ','.join(map(str, freqs)), '--grid-file', f'{d}/g{s}'], capture_output=True, text=True)
            if r.returncode: sys.exit(r.stderr)
            t = [l.split() for l in r.stdout.splitlines() if l.startswith('RESULT')]; t = {a[1]: float(a[2]) for a in t}; x = load(f'{d}/g{s}')[1].mean(0)
            n = int(np.prod(dims)); zero = (0,) * len(dims)        # the uniform static values are also printed by the main estimators
            return x, abs(x[(0, 0) + zero] * n / t['chi[Z_flip,Z_flip]'] - 1) + abs(x[(1, 0) + zero] * n / t['chi[X_cut,X_cut]'] - 1)
        with ThreadPoolExecutor(jobs) as ex: r = list(ex.map(run, range(seeds)))
    x = np.array([a[0] for a in r]); z = (x.mean(0) - ref) / (x.std(0, ddof=1) / seeds ** .5); same = max(a[1] for a in r)
    ok = np.abs(z).max() < 5 and same < 1e-5
    print(f'grid {dims} freqs {freqs}: {z.size} values, rms deviation {np.sqrt((z ** 2).mean()):.2f}, largest {np.abs(z).max():.2f}, uniform values agree to {same:.1e} {"ok" if ok else "FAIL"}')
    return ok

if __name__ == '__main__':
    j = int(os.environ.get('FLIP_JOBS', os.cpu_count() or 4)); ok = True
    for a in [([2, 5], [.6, .9], 1.1, 1.7), ([3, 3], [1, .7], 2.0, 1.5), ([6], [1.0], .9, 2.0), ([2, 2, 2], [.3, .5, .8], 1.3, 1.2)]:
        ok &= test(*a, [0, 1, 2, 5], 24, 20000, j)
    sys.exit(0 if ok else 1)
