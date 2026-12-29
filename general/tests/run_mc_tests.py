#!/usr/bin/env python3
"""Monte Carlo validation: every move added on its own to an ergodic base set, on several small models,
compared with exact diagonalization (z-scores). Runs in parallel.

  python3 run_mc_tests.py [--sweeps N] [--seeds K]
"""
import argparse, os, sys, json, math
from collections import defaultdict
from statistics import stdev
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from compare import run_mc, run_ed
M = os.path.join(HERE, 'models')

MODELS = {
    'tfim3': ['--pauli', f'{M}/tfim3.txt', '--pobs', f'Ox={M}/O_x.txt', '--pobs', f'Om={M}/O_mix.txt', '--beta', '2',
              '--corr', 'Ox:Ox', '--corr', 'Om:Hdiag', '--tau', '0,0.5,1.3', '--chi', 'Ox:Ox', '--fidsus', 'Ox', '--fidsus', 'Hdiag'],
    'mixed': ['--spec', f'{M}/mixed.spec', '--beta', '2', '--corr', 'hopx:hopx', '--corr', 'sz:x', '--corr', 'two:x', '--tau', '0,0.7',
              '--chi', 'hopx:sz', '--fidsus', 'hopx', '--fidsus', 'SxSx'],
    'h3': ['--spec', f'{M}/h3.spec', '--beta', '2'],
    'ring_pi': ['--spec', f'{M}/ring_pi.spec', '--beta', '2'],
    'sb': ['--spec', f'{M}/sb.spec', '--beta', '3', '--fidsus', 'sz'],
    'qlm4': ['--spec', f'{M}/qlm4.spec', '--beta', '2'],
}
BASE = 'basis,basislab,swap,pair'
VARIANTS = {
    'base+worm': BASE + ',worm',
    'default': 'basis,basislab,swap,pair,sep,reroot,sub,worm',
    '+sep': BASE + ',sep,worm', '+sub': BASE + ',sub,worm', '+reroot': BASE + ',reroot,worm', '+reroot_hb': BASE + ',reroot_hb,worm',
    '+reversal': BASE + ',reversal,worm', '+exchange': BASE + ',exchange,worm', '+rotate': BASE + ',worm,rotate', 'all': 'all',
    'rf_unif': BASE + ',refresh,worm --interleave uniform --groups labels',
    'rf_conf': BASE + ',refresh,worm --interleave confluent --groups labels',
    'rf_conf_tpl': BASE + ',refresh,worm --interleave confluent --groups templates',
    'rf_noworm': BASE + ',refresh --interleave confluent --groups templates',
}
MU = {'tfim3': 0.3, 'mixed': 0.3, 'h3': 0.3, 'ring_pi': 0.05, 'sb': 0.5, 'qlm4': 0.1}

def job(a):
    model, var, seed, sweeps = a
    mv = VARIANTS[var].split()
    extra = ['--moves', mv[0]] + mv[1:] + ['--sweeps', str(sweeps), '--therm', str(sweeps // 10),
             '--bins', '40', '--seed', str(seed), '--tmax', '4', '--corr-every', '1']
    if 'refresh' in mv[0] or var == 'all':
        extra += ['--check', '5000']
    res, out = run_mc(extra, MODELS[model])
    for line in out.splitlines():
        if line.startswith('# check:') and not float(line.split()[-1]) < 1e-9:
            raise ValueError((model, var, seed, line))
    return model, var, seed, res, out

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--sweeps', type=int, default=200000); ap.add_argument('--seeds', type=int, default=4)
    ap.add_argument('--models', default=','.join(MODELS)); ap.add_argument('--variants', default=','.join(VARIANTS)); ap.add_argument('--out', default='')
    a = ap.parse_args()
    models = a.models.split(','); variants = a.variants.split(',')
    if a.seeds < 1:
        ap.error("need at least one seed")
    ed = {m: run_ed(MODELS[m]) for m in models}
    jobs = [(m, v, s + 1, a.sweeps) for m in models for v in variants for s in range(a.seeds)]
    rows = []; allz = []; samples = defaultdict(list)
    with ProcessPoolExecutor(max_workers=os.cpu_count()) as ex:
        for model, var, seed, res, out in ex.map(job, jobs):
            zs = []
            for k, (mval, err) in res.items():
                if k not in ed[model] or k.startswith('H_mixed'):
                    continue
                ref = ed[model][k]
                if not all(map(math.isfinite, (mval, err, ref))) or err < 0:
                    raise ValueError((model, var, seed, k, mval, err, ref))
                samples[model, var, k].append((mval, err))
                # Conserved quantities can have roundoff-level scatter.
                if err < 1e-12:
                    if not math.isclose(mval, ref, rel_tol=1e-9, abs_tol=1e-9):
                        raise ValueError(("unresolved zero error", model, var, seed, k, mval, ref))
                    continue
                zs.append((abs(mval - ref) / err, k, mval, err, ref))
            if not zs or not {'E', 'E2', 'q'} <= (res.keys() & ed[model].keys()):
                raise ValueError(("missing comparisons", model, var, seed))
            zs.sort(reverse=True); allz += [z[0] for z in zs]
            ms = [l for l in out.splitlines() if 'ms_per_sweep' in l][0].split()
            rows.append((model, var, seed, len(zs), zs[0] if zs else None, ms[ms.index('ms_per_sweep') + 1], ms[ms.index('tau_int_E') + 1]))
            z = zs[0]
            print(f"{model:8s} {var:11s} seed {seed}: {len(zs):3d} quantities, max |z| {z[0]:.2f} ({z[1]}: {z[2]:.5f}+-{z[3]:.5f} vs ED {z[4]:.5f})  ms/sweep {rows[-1][5]}", flush=True)
    n = len(allz); frac2 = sum(z > 2 for z in allz) / n; frac3 = sum(z > 3 for z in allz) / n
    print(f"\n{n} comparisons: fraction |z|>2 = {frac2:.3f} (Gaussian 0.046), |z|>3 = {frac3:.4f} (Gaussian 0.0027), max {max(allz):.2f}")
    # Equal-length independent runs. Give each seed equal weight, so a
    # spuriously small within-chain error cannot dominate the pooled mean.
    worst = 0.0
    for (model, var, k), runs in sorted(samples.items()):
        if len(runs) != a.seeds:
            raise ValueError(("incomplete seed coverage", model, var, k))
        values, errors = zip(*runs)
        mean = math.fsum(values) / a.seeds
        within = math.sqrt(math.fsum(e*e for e in errors)) / a.seeds
        between = stdev(values) / math.sqrt(a.seeds) if a.seeds > 1 else 0.0
        err = max(within, between)
        ref = ed[model][k]
        z = abs(mean - ref) / err if err >= 1e-12 else 0.0  # constants checked above
        worst = max(worst, z)
        if z > 3 or (model == "ring_pi" and var == "rf_noworm") or (model == "mixed" and var == "base+worm" and k == "C[two,x](0)"):
            print(f"{model} {var} {k} mean {mean:.9g} within {within:.4g} between {between:.4g} ED {ref:.9g} |z| {z:.3f}")
    print(f"{len(samples)} pooled checks, max |z| {worst:.3f}")
    if a.out: json.dump([dict(model=r[0], variant=r[1], seed=r[2], n=r[3], maxz=r[4][0], worst=r[4][1], ms=r[5], tau=r[6]) for r in rows], open(a.out, 'w'), indent=1)

    # Match the relation-block suite's ED threshold. Also reject a severely
    # trapped individual chain even if pooling masks its deviation.
    if worst > 4.5 or max(allz) > 10:
        sys.exit("Monte Carlo validation failed")
