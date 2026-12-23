#!/usr/bin/env python3
"""Tests of the relation blocks of the refresh move (--groups relations) against exact results. Run after make:

  python3 relation_blocks.py [--jobs N]

1. Refresh without the worm on parity models with positive amplitudes, and with the worm on models with mixed
   displacements (rejection fallback), against exact diagonalization, with incremental bookkeeping checked.
2. The 14-spin model -H = sum X_i + prod X_i + 0.5 sum Z_i Z_{i+1} at beta = 2, whose word splits into two sectors
   (product label used an even or odd number of times, E = -15.189 and -16.547). Each seed must find the mixture.
"""
import argparse, math, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); M = os.path.join(H, 'models'); sys.path.insert(0, H)
from compare import run_ed

def prod_model(n, b, J=0.5):
    """Exact E: prod X commutes with H, and the rest is an open transverse-field chain (free fermions)."""
    e = np.linalg.svd(np.eye(n) + np.diag([J] * (n - 1), 1), compute_uv=False)
    def lz(b):
        A = np.prod(2 * np.cosh(b * e)); B = np.prod(2 * np.sinh(b * e))
        return math.log((A + B) / 2 * math.exp(b) + (A - B) / 2 * math.exp(-b))
    return -(lz(b + 1e-5) - lz(b - 1e-5)) / 2e-5

LOC = 'basis,basislab,swap,pair,reroot,refresh'
CASES = [('xxring8.txt', '--pauli', 4, LOC, 60000), ('xxgrid3.txt', '--pauli', 1, LOC, 60000), ('tfim3.txt', '--pauli', 2, LOC, 60000),
         ('mixed.spec', '--spec', 2, LOC + ',sub,worm', 60000), ('sb.spec', '--spec', 3, LOC + ',sub,worm', 60000), ('h3.spec', '--spec', 2, LOC + ',sub,worm', 60000)]
PROD = ('prod14.txt', '--pauli', 2, 'basis,basislab,swap,pair,sep,reroot,sub,worm,refresh', 30000)

def run(a):
    (f, k, b, mv, n), seed, il = a
    c = [os.path.join(H, '..', 'upmr'), k, os.path.join(M, f), '--beta', str(b), '--moves', mv, '--groups', 'relations', '--interleave', il,
         '--mu', '1', '--sweeps', str(n), '--therm', str(n // 10), '--seed', str(seed), '--check', '500']
    t = subprocess.run(c, capture_output=True, text=True, check=True).stdout
    r = {x[0]: (float(x[1]), float(x[2])) for x in re.findall(r'^RESULT (\S+)\s+(\S+) (\S+)', t, re.M)}
    return f, seed, il, r, float(re.search(r'max deviation (\S+)', t)[1]), re.search(r'# refresh: exact.*', t)[0]

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--jobs', type=int, default=6); a = ap.parse_args()
    ed = {c[0]: run_ed([c[1], os.path.join(M, c[0]), '--beta', str(c[2])]) for c in CASES}
    ed[PROD[0]] = {'E': prod_model(14, 2)}
    jobs = [(c, s, il) for c in CASES for il in ('uniform', 'confluent') for s in (1, 2)] + [(PROD, s, 'uniform') for s in range(1, 9)]
    bad = 0; nz = 0; allz = []
    with ThreadPoolExecutor(a.jobs) as p:
        for f, s, il, r, dev, note in p.map(run, jobs):
            z = {k: (r[k][0] - ed[f][k]) / r[k][1] for k in ('E', 'q', 'Ediag') if k in ed[f] and r[k][1] > 0}
            allz += z.values(); ok = max(map(abs, z.values())) < 4.5 and dev < 1e-9; bad += not ok
            print(f'{"ok  " if ok else "FAIL"} {f:12s} {il:9s} seed {s}  E {r["E"][0]:.4f}({r["E"][1]:.4f}) exact {ed[f]["E"]:.4f}  z ' + ' '.join(f'{k}{v:+.1f}' for k, v in z.items()) + f'  dev {dev:.0e} {note[11:]}', flush=True)
    allz = np.array(allz); print(f'{len(allz)} comparisons, rms z {np.sqrt((allz**2).mean()):.2f}, max {abs(allz).max():.2f}; failures {bad}'); sys.exit(bad > 0)
