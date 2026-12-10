#!/usr/bin/env python3
"""noise_floor_v2.py BASE [--members PREFIX] [--skip-days N]

Noise floor of a set of SCAM members (BASE and the cases named BASE.p*, or PREFIX*), from their daily
means on history tape 1 (cam.h0a): for each PPE metric, the spread among the members, day by day.

  surface/TOA metrics (PRECT, CLDTOT, LHFLX, SHFLX, FLNT, FSNT): per day the base value and the
     standard deviation across members; then, over the days after the first N (spin-up, default 1),
     the mean spread and the ratio of that spread to the base case's day-to-day variability
  profiles (T, Q, CLOUD, Nudge_T, Nudge_Q, Nudge_U, Nudge_V): by level, the member spread averaged over
     the same days, next to the base case's day-to-day variability at that level
"""
import argparse, glob, os, sys
import numpy as np
from netCDF4 import Dataset

# v2: the cases' scratch directory is PPE_SCRATCH, default /glade/derecho/scratch/$USER (v1: one user's)
SCR = os.environ.get('PPE_SCRATCH') or '/glade/derecho/scratch/' + os.environ.get('USER', '')
SURF = [('PRECT', 86400e3, 'mm/d'), ('CLDTOT', 1.0, 'frac'), ('LHFLX', 1.0, 'W/m2'), ('SHFLX', 1.0, 'W/m2'),
        ('FLNT', 1.0, 'W/m2'), ('FSNT', 1.0, 'W/m2')]
PROF = [('T', 1.0, 'K'), ('Q', 1e3, 'g/kg'), ('CLOUD', 1.0, 'frac'), ('Nudge_T', 86400.0, 'K/d'),
        ('Nudge_Q', 86400e3, 'g/kg/d'), ('Nudge_U', 86400.0, 'm/s/d'), ('Nudge_V', 86400.0, 'm/s/d')]

ap = argparse.ArgumentParser()
ap.add_argument('base')
ap.add_argument('--members', default=None, help='case-name prefix of the members (default BASE.p)')
ap.add_argument('--skip-days', type=int, default=1)
a = ap.parse_args()
prefix = a.members or a.base + '.p'
cases = [a.base] + sorted(os.path.basename(d) for d in glob.glob(f'{SCR}/{prefix}*') if os.path.isdir(d))

def load(case):
    fs = sorted(f for f in glob.glob(f'{SCR}/{case}/run/{case}.cam.h0a.*.nc'))
    out, lev = {}, None
    for f in fs:
        with Dataset(f) as d:
            if len(d['time']) == 0:
                continue
            if lev is None and 'lev' in d.variables:
                lev = np.asarray(d['lev'][:])
            for name, _, _ in SURF + PROF:
                if name in d.variables:
                    v = np.asarray(d[name][:], dtype=float)
                    v = v.reshape(v.shape[0], -1) if v.ndim <= 2 or name in [s[0] for s in SURF] else v.reshape(v.shape[0], v.shape[1])
                    out.setdefault(name, []).append(v)
    return {k: np.concatenate(v, axis=0) for k, v in out.items()}, lev

data, lev = {}, None
for c in cases:
    d, l = load(c)
    if d:
        data[c] = d; lev = lev if lev is not None else l
    else:
        print(f'   (no daily means for {c}, left out)')
cases = [c for c in cases if c in data]
if len(cases) < 3:
    sys.exit(f'need the base and at least 2 members with output; have {cases}')
nd = min(data[c]['PRECT'].shape[0] for c in cases)
s = a.skip_days
print(f'== noise floor: {len(cases)} cases ({cases[0]} and {len(cases) - 1} members), {nd} days; '
      f'statistics over days {s + 1}..{nd}')

print('\n   daily means at the column: base value / standard deviation across the members')
print('   day ' + ''.join(f'{n:>22s}' for n, _, _ in SURF))
print('       ' + ''.join(f'{"(" + u + ")":>22s}' for _, _, u in SURF))
for k in range(nd):
    row = []
    for n, f, _ in SURF:
        x = np.array([data[c][n][k, 0] for c in cases]) * f
        row.append(f'{x[0]:11.3f} /{x.std(ddof=1):9.3f}')
    print(f'   {k + 1:3d} ' + ''.join(f'{r:>22s}' for r in row))
print('\n   over days %d..%d:  mean member spread | base day-to-day variability | ratio' % (s + 1, nd))
for n, f, u in SURF:
    X = np.array([data[c][n][s:nd, 0] for c in cases]) * f          # (case, day)
    spread = X.std(axis=0, ddof=1).mean()
    var = X[0].std(ddof=1)
    print(f'   {n:8s} {spread:12.4f} {u:7s} | {var:12.4f} | {spread / var if var > 0 else np.nan:7.3f}')

print('\n   profiles over days %d..%d: mean member spread (base day-to-day variability), selected levels' % (s + 1, nd))
names = [p for p in PROF if all(p[0] in data[c] for c in cases)]
print('   lev hPa' + ''.join(f'{n + " (" + u + ")":>24s}' for n, _, u in names))
nl = data[cases[0]][names[0][0]].shape[1]
for k in range(0, nl, max(1, nl // 16)):
    row = []
    for n, f, _ in names:
        X = np.array([data[c][n][s:nd, k] for c in cases]) * f
        row.append(f'{X.std(axis=0, ddof=1).mean():10.3g} ({X[0].std(ddof=1):9.3g})')
    lab = f'{lev[k]:7.1f}' if lev is not None else f'{k:7d}'
    print(f'   {lab}' + ''.join(f'{r:>24s}' for r in row))
