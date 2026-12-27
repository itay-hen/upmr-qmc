#!/usr/bin/env python3
"""Exact transition law of the block-history update against the implemented kernel.

For each fixture, an independent enumeration (dense H from tests/ed.py, divided differences by a positive series,
explicit sums over null counts and block histories) gives the transition row from one fixed configuration. The C++
kernel is drawn n times from that configuration; a chi-square test over outcomes compares the two.
Usage: block_kernel.py [n]      (builds nothing: compile tests/block_kernel.cpp first, see README)
"""
import sys, os, subprocess, math, itertools
import numpy as np
from scipy.stats import chi2
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import ed, block_ref as ref
n = int(sys.argv[1]) if len(sys.argv) > 1 else 200000

def dense(sp):
    D, string = ed.build(sp); H = sum(string(c, ops) for _, c, ops in sp.H)
    return np.asarray(H.todense())

def model(sp, block, rule):
    H = dense(sp); dims = sp.dims(); vals = np.indices(dims).reshape(len(dims), -1).T
    out = [c for c in range(len(dims)) if c not in block]
    xs = [int(np.ravel_multi_index(v[block], [dims[c] for c in block])) for v in vals]
    ys = [int(np.ravel_multi_index(v[out], [dims[c] for c in out])) if out else 0 for v in vals]
    M = ref.Model(H, xs, ys); M.rule = rule; return M, dims

def run(name, kind, fn, beta, block, eta, rule, path, Kcap, dd='fast', seed=5):
    seed += int(os.environ.get('BLOCK_SEED', 0))
    sp = ed.load_spec(fn) if kind == 'spec' else ed.load_pauli(fn, [])
    M, dims = model(sp, block, rule)
    p = tuple(int(np.ravel_multi_index([int(ch) for ch in s], dims)) for s in path)
    assert M.weight(p, beta) > 0, 'fixture path has zero weight'
    row, miss = ref.kernel_row(M, eta, p, beta, Kcap)
    cmd = [os.path.join(here, 'block_kernel'), kind, fn, str(beta), ','.join(map(str, block)), str(eta), rule, dd, str(n), str(seed)] + list(path)
    out = subprocess.run(cmd, capture_output=True, text=True); assert out.returncode == 0, out.stderr
    obs = {}
    for line in out.stdout.split('\n'):
        if line.strip():
            c, s = line.split(); obs[tuple(int(np.ravel_multi_index([int(ch) for ch in x], dims)) for x in s.split(','))] = int(c)
    # categories: outcomes with expected count >= 10; everything else (rare outcomes and the omitted null counts) pooled
    cats = [k for k, v in row.items() if v * n >= 10]; e = np.array([row[k] * n for k in cats]); o = np.array([obs.get(k, 0) for k in cats])
    e_rest = n - e.sum(); o_rest = n - o.sum()
    stat = ((o - e) ** 2 / e).sum() + ((o_rest - e_rest) ** 2 / e_rest if e_rest > 5 else 0.0); dof = len(cats) - (0 if e_rest > 5 else 1)
    pv = chi2.sf(stat, dof); zmax = np.abs((o - e) / np.sqrt(e)).max()
    unknown = sum(v for k, v in obs.items() if k not in row)
    same = obs.get(p, 0) / n
    print('%-34s outcomes %4d  categories %4d  omitted mass %.1e  chi2/dof %7.1f/%-4d p=%.3f  max|z| %.2f  unlisted draws %d  P(unchanged) %.3f (exact %.3f)' % (
        name, len(row), len(cats), miss, stat, dof, pv, zmax, unknown, same, row.get(p, 0.0)))
    print('      rest: observed %d expected %.1f; row sum + omitted = %.12f' % (o_rest, e_rest, sum(row.values()) + miss))
    return pv, unknown, miss

if __name__ == '__main__':
    mdl = os.path.join(here, 'models'); res = []
    two = os.path.join(mdl, 'block_two.txt')
    if os.environ.get('BLOCK_ONLY') == 'two':
        run('two-bit complex, x block', 'pauli', two, 0.85, [1], 0.38, 'max', ['00', '01', '10', '00'], 9); sys.exit(0)
    res.append(run('two-bit complex, x block', 'pauli', two, 0.85, [1], 0.38, 'max', ['00', '01', '10', '00'], 7, seed=7))
    res.append(run('two-bit complex, rejection DD', 'pauli', two, 0.85, [1], 0.38, 'max', ['00', '01', '10', '00'], 7, dd='reject', seed=8))
    res.append(run('two-bit complex, rank-one ref', 'pauli', two, 0.85, [1], 0.0, 'rankone', ['00', '01', '10', '00'], 7))
    res.append(run('two-bit complex, slow DD', 'pauli', two, 0.85, [1], 0.38, 'max', ['00', '01', '10', '00'], 7, dd='slow', seed=6))
    res.append(run('two-bit complex, empty word', 'pauli', two, 0.85, [1], 0.38, 'max', ['10'], 8, seed=11))
    res.append(run('two-bit complex, y block', 'pauli', two, 0.85, [0], 0.2, 'max', ['01', '11', '00', '01'], 7))
    t3 = os.path.join(mdl, 'tfim3.txt')
    res.append(run('3 spins XX+YY, rejection DD', 'pauli', os.path.join(mdl, 'tfim3.txt'), 0.9, [1], 0.0, 'rankone', ['010', '110', '101', '100', '010'], 6, dd='reject', seed=13))
    res.append(run('3 spins XX+YY, site block', 'pauli', t3, 0.9, [1], 0.0, 'rankone', ['010', '110', '101', '100', '010'], 6, seed=12))
    res.append(run('3 spins XX+YY, pair block', 'pauli', t3, 0.9, [0, 1], 0.3, 'max', ['010', '011', '101', '100', '010'], 4))
    mx = os.path.join(mdl, 'mixed.spec')
    res.append(run('fermion+spin-1+boson, spin-1 block', 'spec', mx, 0.3, [2], 0.25, 'max', ['1001', '1011', '1001'], 6))
    res.append(run('fermion+spin-1+boson, fermion pair', 'spec', mx, 0.3, [0, 1], 0.1, 'max', ['1011', '0111', '1011'], 5))
    res.append(run('fermion+spin-1+boson, boson block', 'spec', mx, 0.3, [3], 0.25, 'max', ['1020', '1021', '1020'], 6))
    bad = [r for r in res if r[0] < 1e-3 or r[1] > max(5, 20 * r[2] * n)]
    print('PASS' if not bad else 'FAIL'); sys.exit(bool(bad))
