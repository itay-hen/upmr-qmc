#!/usr/bin/env python3
"""Read a --multi file and form cumulants; test --multi against exact values. Run from general/: flip/multi.py"""
import itertools, math, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

SEED = int(os.environ.get('MULTI_SEED', 6000)); SWEEPS = int(os.environ.get('MULTI_SWEEPS', 40000))

def load(name):
    """dict: beta, per, keys (tuples of (operator, frequency)), flag (cluster estimator present), x[bin][walk, cluster][moment]"""
    with open(name, 'rb') as f:
        t = f.readline().split(); assert t[:2] == [b'UPMR-MULTI', b'1']
        n = int(t[9]); rows = [f.readline().decode().split() for _ in range(n)]; assert f.readline() == b'DATA\n'
        x = np.fromfile(f, float)
    keys = [tuple((a.rsplit(':', 1)[0], int(a.rsplit(':', 1)[1])) for a in r[1:]) for r in rows]
    return dict(beta=float(t[3]), per=int(t[5]), bins=int(t[7]), keys=keys, flag=np.array([r[0] == '1' for r in rows]),
                x=x[:len(x) // (2 * n) * 2 * n].reshape(-1, 2, n))

def partitions(s):
    if not s: yield []; return
    for k in range(len(s)):
        for rest in itertools.combinations(range(1, len(s)), k):
            block = [s[0]] + [s[i] for i in rest]
            for p in partitions([s[i] for i in range(1, len(s)) if i not in rest]): yield [block] + p

class Cumulants:
    """Connected averages of all stored products. c(x) maps averages [..., moment] to cumulants of the same shape. The cluster
    estimator measures X_cut plus a constant, which drops out of every cumulant except the single average <X_cut>."""
    def __init__(s, keys):
        s.index = {}
        for i, k in enumerate(keys): s.index[s.norm(k)] = i; s.index[s.norm([(a, -n) for a, n in k])] = i
        s.terms = []
        for k in keys:
            t = {}
            for p in partitions(list(k)):
                if any(sum(n for _, n in b) for b in p): continue       # vanishes: nonzero total frequency
                j = tuple(sorted(s.index[s.norm(b)] for b in p)); t[j] = t.get(j, 0) + (-1) ** (len(p) - 1) * math.factorial(len(p) - 1)
            s.terms.append(t)
    @staticmethod
    def norm(k): return tuple(sorted(k))
    def find(s, *k):
        """position of a product, e.g. find(('Z_flip', 1), ('Z_flip', -1), ('X_cut', 0))"""
        return s.index[s.norm(k)]
    def __call__(s, x):
        x = np.asarray(x); return np.stack([sum(c * np.prod(x[..., list(j)], axis=-1) for j, c in t.items()) for t in s.terms], -1)

def jackknife(x, f):
    """value and error of f(averages) from the rows of x"""
    n = len(x); t = x.sum(0); v = np.array([f((t - a) / (n - 1)) for a in x])
    return f(t / n), np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum(0))

def exact(spec, beta, keys):
    """raw averages from time-ordered integrals, by exponentials of block matrices"""
    from scipy.linalg import expm
    sys.path.insert(0, 'tests'); import ed
    sp = ed.load_spec(spec); D, string = ed.build(sp); n = len(sp.comps)
    mat = lambda l: np.real(sum(string(c, o) for c, o in l).toarray())
    H = mat([(c, o) for _, c, o in sp.H]); O = {k: mat(v) for k, v in sp.obs.items()}
    O['Z_flip'] = mat([(1, [('Z', i)]) for i in range(n)]); O['X_cut'] = mat([(1, [('X', i)]) for i in range(n)])
    e, v = np.linalg.eigh(H); O = {k: v.T @ a @ v for k, a in O.items()}; h = -beta * np.diag(e - e[0]); Z = np.exp(-beta * (e - e[0])).sum()
    def raw(key):
        r = 0; m = len(key) + 1
        for p in itertools.permutations(key):
            B = np.zeros((m * D, m * D), complex); w = 0
            for j in range(m):
                B[j * D:(j + 1) * D, j * D:(j + 1) * D] = h + 2j * np.pi * w * np.eye(D)
                if j < m - 1: B[j * D:(j + 1) * D, (j + 1) * D:(j + 2) * D] = beta * O[p[j][0]]; w += p[j][1]
            r += np.trace(expm(B)[:D, -D:])
        return (r / Z).real
    return np.array([raw(k) for k in keys])

def test(name, spec, beta, lists, freq, cluster, extra=(), seeds=24, sweeps=SWEEPS, jobs=4):
    with tempfile.TemporaryDirectory() as d:
        if '\n' in spec: open(d + '/s', 'w').write(spec); spec = d + '/s'
        def run(s):
            cmd = ['./upmr', '--spec', spec, '--beta', str(beta), '--flip-hb', '--timed', '--therm', '1000', '--sweeps', str(sweeps), '--bins', '10', '--seed', str(SEED + 7 * s),
                   '--multi-freq', str(freq), '--multi-file', f'{d}/m{s}', *extra]
            for l in lists: cmd += ['--multi', l]
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode: sys.exit(r.stderr)
            t = {l.split()[1]: float(l.split()[2]) for l in r.stdout.splitlines() if l.startswith('RESULT')}
            return load(f'{d}/m{s}'), t
        with ThreadPoolExecutor(jobs) as ex: r = list(ex.map(run, range(seeds)))
        keys, flag = r[0][0]['keys'], r[0][0]['flag']; ref = exact(spec, beta, keys)
    c = Cumulants(keys); x = np.array([a[0]['x'].mean(0) for a in r]); ok = True; out = []
    size = np.array([len(k) for k in keys])
    def report(label, m, e, a, sel):
        nonlocal ok
        z = (m[sel] - a[sel]) / e[sel]; good = abs(z).max() < 5 and np.sqrt((z ** 2).mean()) < 1.6; ok &= good
        out.append(f'{label}: {len(z)} rms {np.sqrt((z ** 2).mean()):.2f} max {abs(z).max():.2f} precision {np.median(np.abs(e[sel] / a[sel])):.1e}{"" if good else " FAIL"}')
    report('raw', x[:, 0].mean(0), x[:, 0].std(0, ddof=1) / seeds ** .5, ref, size > 0)
    for m in (2, 3, 4):
        if not (size == m).any(): continue
        report(f'walk {m}', *jackknife(x[:, 0], c), c(ref), size == m)
        if cluster:
            sel = (size == m) & flag & np.array([sum(o == 'Z_flip' for o, _ in k) % 2 == 0 for k in keys])
            y = np.where(flag, x[:, 1], 0)
            if sel.any(): report(f'cluster {m}', *jackknife(y, c), c(ref), sel)
    if bool(flag.any()) != cluster or np.isnan(x[:, 1]).any(0).tolist() != (~flag).tolist(): ok = False; out.append('cluster flags FAIL')
    zz = (('Z_flip', 0), ('Z_flip', 0))                                 # must equal what the main estimators print
    if zz in keys:
        j = keys.index(zz)
        for a, t in r:
            for o, q in ((0, 'chi'), (1, 'chi_improved')):
                if o <= cluster and abs(a['x'][:, o, j].mean() / beta / t[q + '[Z_flip,Z_flip]'] - 1) > 1e-8: ok = False; out.append(q + ' differs FAIL')
    print(f'multi {name:12s}', '; '.join(out), 'ok' if ok else 'FAIL', flush=True)
    return ok

UNEVEN = 'comp S 2\n' * 4 + '''term z -0.9 0 2 Z 0 Z 1
term z 0.6 0 2 Z 1 Z 2
term z -0.4 0 2 Z 2 Z 3
term z -0.7 0 2 Z 3 Z 0
term x -0.8 0 1 X 0
term x -1.2 0 1 X 1
term x -0.5 0 1 X 2
term x -1.0 0 1 X 3
obs S 1 1 Z 0
obs S -1 1 Z 2
'''
CASES = {
    'uneven': ('uneven', UNEVEN, 1.4, ['Z_flip:Z_flip:Z_flip:Z_flip', 'Z_flip:Z_flip:X_cut:X_cut', 'X_cut:X_cut:X_cut:X_cut', 'S:Z_flip:X_cut'], 2, True),
    'four': ('fields', 'flip/four.spec', 1.3, ['M:M:M', 'M:Z_flip:X_cut:X_cut', 'M:X_cut:X_cut'], 2, False),
    'pinned': ('pinned', 'flip/timed_pinned.spec', 1.3, ['A:M:M:X_cut', 'A:A:M:M', 'X_cut:X_cut:X_cut'], 1, False, ['--path-hb', '--path-steps', '4']),
    'body': ('four-body', 'flip/four_body.spec', 1.0, ['Z_flip:Z_flip:Z_flip:Z_flip', 'Z_flip:Z_flip:X_cut:X_cut'], 2, True)}

if __name__ == '__main__':
    j = int(os.environ.get('FLIP_JOBS', os.cpu_count() or 4))
    sys.exit(0 if all([test(*CASES[k], jobs=j) for k in (sys.argv[1:] or CASES)]) else 1)
