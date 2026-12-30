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
print('ALL PASS' if ok else 'SOME FAILED')
sys.exit(0 if ok else 1)
