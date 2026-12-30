#!/usr/bin/env python3
"""Tests of the spin-flip cluster heat bath. Run from general/ (see check.sh).
Each case runs independent seeds; the error is the scatter between seeds."""
import subprocess, sys, re, math, os
from concurrent.futures import ThreadPoolExecutor
import numpy as np

SEEDS = int(os.environ.get('FLIP_SEEDS', 12)); JOBS = int(os.environ.get('FLIP_JOBS', os.cpu_count() or 4))
LIMIT = 4.0
LOCAL = ['--check', '100']
ALONE = ['--moves', 'none']

def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True)

def ed(spec, beta, chi):
    out = run([sys.executable, 'tests/ed.py', '--spec', spec, '--beta', str(beta)] + (['--chi', chi] if chi else [])).stdout
    return {l.split()[1]: float(l.split()[2]) for l in out.splitlines() if l.startswith('ED ')}

def signed_exact(beta):
    x = np.array([[0, 1], [1, 0.]]); z = np.diag([-1., 1]); i = np.eye(2)
    d = .21 * np.kron(z, i) - .13 * np.kron(i, z); o = .8 * np.kron(x, i) + .7 * np.kron(i, x) + .55 * np.kron(x, x)
    part = lambda h: np.exp(-beta * np.linalg.eigvalsh(h)).sum()
    return part(d + o) / part(d - o)

def case(name, spec, beta, keys, extra, sweeps, exact=None, chi='M:M', scale=1.0):
    ref = ed(spec, beta, chi)
    if exact: ref.update(exact)
    cmds = [['./upmr', '--spec', spec, '--beta', str(beta), '--flip-hb', '--therm', '2000', '--sweeps', str(sweeps),
             '--seed', str(1000 + 17 * s)] + (['--chi', chi] if chi else []) + extra for s in range(SEEDS)]
    with ThreadPoolExecutor(JOBS) as ex: outs = list(ex.map(run, cmds))
    vals = {k: [] for k in keys}; dev = 0.0; ok = True
    for o in outs:
        if o.returncode: print(name, 'FAILED TO RUN', o.stderr.strip()); return False
        for l in o.stdout.splitlines():
            t = l.split()
            if l.startswith('RESULT ') and t[1] in vals: vals[t[1]].append(float(t[2]))
            if l.startswith('# check:'): dev = max(dev, float(t[-1]))
    if '--check' in extra:
        good = dev < 1e-10; ok &= good
        print(f'{name:22s} bookkeeping deviation {dev:.2e} {"ok" if good else "FAIL"}')
    for k in keys:
        v = np.array(vals[k]) * (scale if k.startswith('chi') else 1.0); mean = v.mean(); err = v.std(ddof=1) / math.sqrt(len(v))
        target = ref[k] * (scale if k.startswith('chi') else 1.0)
        dv = (mean - target) / err; good = abs(dv) <= LIMIT; ok &= good
        print(f'{name:22s} {k:10s} {mean:.6f} +- {err:.6f}  exact {target:.6f}  {dv:+.2f} {"ok" if good else "FAIL"}')
    return ok

ok = True
k3 = ['E', 'M', 'chi[M,M]']
ok &= case('four, flip only', 'flip/four.spec', 1.3, k3, ALONE, 200000)
ok &= case('four pair, flip only', 'flip/four_pair.spec', 1.3, k3, ALONE, 200000)
ok &= case('four, with local', 'flip/four.spec', 1.3, k3, LOCAL, 60000)
ok &= case('pinned', 'flip/pinned.spec', 1.3, k3, LOCAL, 60000)
r = run(['./upmr', '--spec', 'tests/models/mixed.spec', '--beta', '1', '--flip-hb', '--sweeps', '100'])
good = r.returncode != 0 and 'flip cluster needs a two-level spin' in r.stderr; ok &= good
print(f'{"mixed, no spin":22s} refused: {"ok" if good else "FAIL"}')
ok &= case('mixed with spin', 'flip/mixed_spin.spec', 1.0, ['E', 'zs', 'n0', 'sz'], LOCAL, 60000, chi=None)
ok &= case('signed', 'trajectory/signed.spec', 1.25, ['E', 'sign'], LOCAL, 60000, exact={'sign': signed_exact(1.25)}, chi=None)
ok &= case('tfim 3x3, flip only', 'flip/tfim3.spec', 1.5, ['E', 'chi[M,M]'], ALONE, 40000, scale=1 / 9)
ok &= case('tfim 3x3, with local', 'flip/tfim3.spec', 1.5, ['E', 'chi[M,M]'], LOCAL, 6000, scale=1 / 9)

# ---- timed mode (--timed): every estimator against exact diagonalization of two-level-spin specs
def spin_ed(spec, beta, nfreq, pairs):
    X = np.array([[0, 1], [1, 0.]]); Z = np.diag([-1., 1]); n = 0; H = []; O = {}
    for l in open(spec):
        t = l.split()
        if not t: continue
        if t[0] == 'comp': n += 1
        if t[0] in ('term', 'obs'):
            k0 = 4 if t[0] == 'term' else 3
            ops = [(t[k0 + 1 + 2 * i], int(t[k0 + 2 + 2 * i])) for i in range(int(t[k0]))]
            (H if t[0] == 'term' else O.setdefault(t[1], [])).append((float(t[2]), ops))
    def mat(terms):
        M = np.zeros((2 ** n, 2 ** n))
        for c, ops in terms:
            m = np.eye(1)
            for i in range(n):
                f = np.eye(2)
                for o, j in ops:
                    if j == i: f = f @ (X if o == 'X' else Z)
                m = np.kron(m, f)
            M += c * m
        return M
    Hm = mat(H); e, v = np.linalg.eigh(Hm); p = np.exp(-beta * (e - e[0])); p /= p.sum()
    O = {k: mat(x) for k, x in O.items()}; O['X_cut'] = mat([(1.0, [('X', i)]) for i in range(n)])
    Hd = np.diag(np.diag(Hm)); ref = {'E': p @ e, 'q': -beta * np.trace(v @ np.diag(p) @ v.T @ (Hm - Hd))}
    for k, x in O.items(): ref[k] = p @ np.diag(v.T @ x @ v)
    de = e[:, None] - e[None, :]
    def chi(A, B, w):
        a = v.T @ O[A] @ v; b = v.T @ O[B] @ v
        with np.errstate(divide='ignore', invalid='ignore'):
            ker = (p[None, :] - p[:, None]) * de / (w * w + de * de)
        if w == 0: ker = np.where(np.abs(de) < 1e-12, beta * p[:, None], ker)
        else: ker = np.where(np.abs(de) < 1e-12, 0.0, ker)
        return float((ker * a * b.T).sum())
    for A, B in pairs:
        for k in range(nfreq + 1): ref['chi[%s,%s]' % (A, B) + ('(%d)' % k if k else '')] = chi(A, B, 2 * math.pi * k / beta)
    return ref

def timed(name, spec, beta, extra, sweeps, pairs, improved):
    nf = 2; allp = pairs + [('X_cut', 'X_cut')]; ref = spin_ed(spec, beta, nf, allp)
    keys = [k for k in ref]
    cmd = ['./upmr', '--spec', spec, '--beta', str(beta), '--flip-hb', '--timed', '--timed-freq', str(nf), '--therm', '2000',
           '--sweeps', str(sweeps)] + extra
    for A, B in pairs: cmd += ['--chi', A + ':' + B]
    with ThreadPoolExecutor(JOBS) as ex: outs = list(ex.map(run, [cmd + ['--seed', str(2000 + 13 * s)] for s in range(SEEDS)]))
    vals = {}; ok = True
    for o in outs:
        if o.returncode: print(name, 'FAILED TO RUN', o.stderr.strip()); return False
        for l in o.stdout.splitlines():
            t = l.split()
            if l.startswith('RESULT '): vals.setdefault(t[1], []).append(float(t[2]))
    if improved:
        ref['chi[Z_flip,Z_flip]'] = ref['chi_improved[Z_flip,Z_flip]'] = ref['chi[M,M]']; keys += ['chi[Z_flip,Z_flip]', 'chi_improved[Z_flip,Z_flip]']
    elif 'chi_improved[Z_flip,Z_flip]' in vals: print(name, 'improved estimator reported where it does not apply FAIL'); ok = False
    for k in keys:
        if k not in vals or len(vals[k]) != SEEDS: print(f'{name:22s} {k} missing FAIL'); ok = False; continue
        v = np.array(vals[k]); mean = v.mean(); err = v.std(ddof=1) / math.sqrt(len(v)); dv = (mean - ref[k]) / err
        good = abs(dv) <= LIMIT; ok &= good
        print(f'{name:22s} {k:28s} {mean:.6f} +- {err:.6f}  exact {ref[k]:.6f}  {dv:+.2f} {"ok" if good else "FAIL"}')
    return ok

ok &= timed('timed tfim 3x3', 'flip/tfim3.spec', 1.5, [], 40000, [('M', 'M')], True)
ok &= timed('timed four', 'flip/four.spec', 1.3, [], 100000, [('M', 'M')], False)
ok &= timed('timed pinned', 'flip/timed_pinned.spec', 1.3, ['--path-hb', '--path-steps', '4'], 100000, [('M', 'M'), ('A', 'M')], False)
# no cluster estimator with a term odd under flipping all spins; present and exact with an even four-body term
ok &= timed('timed three-body', 'flip/three_body.spec', 1.0, [], 100000, [('M', 'M')], False)
ok &= timed('timed four-body', 'flip/four_body.spec', 1.0, [], 100000, [('M', 'M')], True)
# a five-spin hop needs a path block of 32 states; pair hops around a ring need single-spin hops to change parity
ok &= timed('timed five-spin hop', 'flip/five_flip.spec', 1.0, ['--path-hb', '--path-cap', '32', '--path-steps', '4'], 50000, [('M', 'M')], False)
ok &= timed('timed ring', 'flip/ring_cut.spec', 1.5, ['--path-hb', '--path-steps', '4'], 50000, [('M', 'M')], False)
for spec, extra, msg in [('flip/pinned.spec', ['--path-hb'], 'positive walk weights'), ('flip/timed_pinned.spec', [], 'needs --path-hb'),
                         ('flip/five_flip.spec', ['--path-hb'], 'cannot reach every closed walk'), ('flip/ring.spec', ['--path-hb'], 'cannot reach every closed walk')]:
    r = run(['./upmr', '--spec', spec, '--beta', '1', '--flip-hb', '--timed', '--sweeps', '100'] + extra)
    good = r.returncode != 0 and msg in r.stderr; ok &= good
    print(f'{"timed refusal":22s} {spec}: {"ok" if good else "FAIL"}')
print('ALL PASS' if ok else 'SOME FAILED')
sys.exit(0 if ok else 1)
