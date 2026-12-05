#!/usr/bin/env python3
"""Run upmr (exact enumeration or Monte Carlo) and the ED reference with the same arguments and compare.

  compare.py enum  L    -- <model/observable args>      exact sums over q <= L vs ED (deterministic)
  compare.py mc    ARGS -- <model/observable args>      Monte Carlo vs ED (z-scores); ARGS = extra upmr options
"""
import subprocess, sys, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
UPMR = os.path.join(HERE, '..', 'upmr')
ED = [sys.executable, os.path.join(HERE, 'ed.py')]

def ed_args(args):
    keep = {'--spec', '--pauli', '--pobs', '--beta', '--corr', '--tau', '--chi', '--fidsus'}
    out = []; i = 0
    while i < len(args):
        if args[i] in keep: out += args[i:i + 2]; i += 2
        else: i += 1
    return out

def run_ed(args):
    r = subprocess.run(ED + ed_args(args), capture_output=True, text=True, check=True).stdout
    return {l.split()[1]: float(l.split()[2]) for l in r.splitlines() if l.startswith('ED ')}

def run_enum(L, args):
    r = subprocess.run([UPMR] + args + ['--enumerate', str(L)], capture_output=True, text=True)
    if r.returncode: print(r.stdout, r.stderr); raise SystemExit(1)
    return {l.split()[1]: float(l.split()[2]) for l in r.stdout.splitlines() if l.startswith('EXACT ')}, r.stdout

def run_mc(extra, args):
    r = subprocess.run([UPMR] + args + extra, capture_output=True, text=True)
    if r.returncode: print(r.stdout, r.stderr); raise SystemExit(1)
    res = {}
    for l in r.stdout.splitlines():
        if l.startswith('RESULT '):
            t = l.split(); res[t[1]] = (float(t[2]), float(t[3]))
    return res, r.stdout

def enum_compare(L, args, quiet=False, tol=1e-7):
    ex, out = run_enum(L, args); ed = run_ed(args); worst = 0.0; rows = []
    for k, v in ex.items():
        if k not in ed or k.startswith('H_mixed'): continue
        d = abs(v - ed[k]) / max(1.0, abs(ed[k])); worst = max(worst, d); rows.append((k, v, ed[k], d))
    if not quiet:
        for k, v, e, d in rows: print(f"  {k:30s} enum {v: .12f}  ED {e: .12f}  rel {d:.1e}")
    return worst, len(rows)

def mc_compare(extra, args, quiet=False):
    res, out = run_mc(extra, args); ed = run_ed(args); zs = []
    for k, (m, e) in res.items():
        if k not in ed or k.startswith('H_mixed') or k.endswith('_root') and False: continue
        if e <= 0: continue
        z = (m - ed[k]) / e; zs.append((k, m, e, ed[k], z))
    if not quiet:
        for k, m, e, x, z in zs: print(f"  {k:30s} QMC {m: .6f} +- {e:.6f}  ED {x: .6f}  z {z:+.2f}")
    return zs, out

if __name__ == '__main__':
    mode = sys.argv[1]; i = sys.argv.index('--')
    if mode == 'enum':
        w, n = enum_compare(int(sys.argv[2]), sys.argv[i + 1:]); print(f"enumeration vs ED: {n} quantities, worst relative deviation {w:.2e}")
    else:
        zs, out = mc_compare(sys.argv[2:i], sys.argv[i + 1:])
        print('\n'.join(l for l in out.splitlines() if l.startswith('#')))
        print(f"max |z| = {max(abs(z[-1]) for z in zs):.2f} over {len(zs)} quantities")
