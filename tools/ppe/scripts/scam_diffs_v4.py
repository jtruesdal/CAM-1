#!/usr/bin/env python3
"""scam_diffs_v4.py CASE [CASE...] -- replay fidelity of SCAM runs: TDIFF and QDIFF (SCAM minus the
forcing column, written every step on the case's h1i tape).  Per day: max |TDIFF| (K) and max |QDIFF|
(kg/kg) over the column, and the first step where either is nonzero."""
import glob, os, sys
import numpy as np
from netCDF4 import Dataset, num2date
# v4: the cases' scratch directory is PPE_SCRATCH, default /glade/derecho/scratch/$USER (v3: one user's)
SCR = os.environ.get('PPE_SCRATCH') or '/glade/derecho/scratch/' + os.environ.get('USER', '')
args = sys.argv[1:]
nprof = 0
if '--profile' in args:
    i = args.index('--profile'); nprof = int(args[i + 1]); del args[i:i + 2]
for case in args:
    files = sorted(glob.glob(f'{SCR}/{case}/run/{case}.cam.h1i.*.nc'))
    if not files:
        print(f'== {case}: no h1i files'); continue
    t_all, td, qd = [], [], []
    for f in files:
        with Dataset(f) as d:
            tv = d['time']
            if len(tv) == 0:
                continue   # a file opened at the end of the run, without records
            t_all += [str(x)[:16] for x in num2date(tv[:], tv.units, getattr(tv, 'calendar', 'noleap'))]
            td.append(np.abs(np.asarray(d['TDIFF'][:])).reshape(len(tv), -1).max(axis=1))
            qd.append(np.abs(np.asarray(d['QDIFF'][:])).reshape(len(tv), -1).max(axis=1))
    td = np.concatenate(td); qd = np.concatenate(qd)
    nz = np.nonzero((td > 0) | (qd > 0))[0]
    first = f'step {nz[0]} ({t_all[nz[0]]})' if len(nz) else 'never'
    print(f'== {case}: {len(td)} steps, first nonzero difference: {first}')
    print(f'   max |TDIFF| {td.max():.3e} K   max |QDIFF| {qd.max():.3e} kg/kg')
    if nprof:
        # TDIFF and QDIFF by level for the first nprof steps (first file), with the level pressure
        with Dataset(files[0]) as d:
            T = np.asarray(d['TDIFF'][:nprof]).reshape(min(nprof, len(d['time'])), -1)
            Q = np.asarray(d['QDIFF'][:nprof]).reshape(T.shape[0], -1)
            p = None
            if 'lev' in d.variables:
                p = np.asarray(d['lev'][:])
        print('   TDIFF (K) by level, first steps  [lev hPa: step 1, 2, ...]')
        for k in range(T.shape[1]):
            if np.any(T[:, k] != 0) or np.any(Q[:, k] != 0):
                lab = f'{p[k]:8.2f}' if p is not None else f'{k:8d}'
                print(f'   {lab}  T ' + ' '.join(f'{x:9.2e}' for x in T[:, k]) + '   Q ' + ' '.join(f'{x:9.2e}' for x in Q[:, k]))
    days = sorted(set(s[:10] for s in t_all))
    print('   day         max|TDIFF| K   max|QDIFF| kg/kg')
    for day in days:
        i = [k for k, s in enumerate(t_all) if s.startswith(day)]
        print(f'   {day}   {td[i].max():.3e}      {qd[i].max():.3e}')
