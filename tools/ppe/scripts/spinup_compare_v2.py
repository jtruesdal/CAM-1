#!/usr/bin/env python3
"""spinup_compare_v2.py CASE_A CASE_B [--run-root DIR] [--plateau-days N]

Spin-up length of a PPE forcing segment: CASE_B starts later than CASE_A (same configuration).
For every model day both have daily means for (CAM h0, CLM h0), report the global, area-weighted
RMS difference A-B, normalized by the spatial RMS variability of A on that day (dimensionless, so
fields can be compared), and at the sites the absolute difference of the column mean.  The spin-up
length S per field is the first day from which the difference stays within 1.2 x its plateau (the
median of the last N days, default 7): before that, B still remembers its initial state.
"""
import argparse, glob, os, re, sys
import numpy as np
from netCDF4 import Dataset

ap = argparse.ArgumentParser()
ap.add_argument('a'); ap.add_argument('b')
ap.add_argument('--run-root', default='/glade/derecho/scratch/jet')
ap.add_argument('--plateau-days', type=int, default=7)
args = ap.parse_args()
CAMV = ['T', 'Q', 'U', 'V', 'CLOUD', 'num_a1', 'num_a2', 'num_a3', 'num_a4',
        'PS', 'TS', 'PRECC', 'PRECL', 'CLDTOT', 'LHFLX', 'SHFLX', 'FLNT', 'FSNT']
CLMV = ['H2OSOI', 'TSOI', 'EFLX_LH_TOT', 'FSH', 'SNOWDP']
SITES = {'manus': (-2.06, 147.43), 'nauru': (-0.521, 166.916), 'darwin': (-12.425, 130.892)}

def files(case, pat):
    fs = sorted(glob.glob(os.path.join(args.run_root, case, 'run', f'{case}.{pat}.*.nc')))
    out = {}
    for f in fs:
        m = re.search(r'\.(\d{4}-\d\d-\d\d)-\d{5}\.nc$', f)
        if m:
            out[m.group(1)] = f
    return out

def nearest(lat, lon, t):
    d = np.pi / 180.
    h = np.sin(0.5*d*(lat - t[0]))**2 + np.cos(d*t[0])*np.cos(d*lat)*np.sin(0.5*d*(lon - t[1]))**2
    return int(np.argmin(h))

def compare(pat, varlist, hdim, label):
    fa, fb = files(args.a, pat), files(args.b, pat)
    days = sorted(set(fa) & set(fb))
    # the file dated after the last full day holds only the final step: not a daily mean
    days = [d for d in days if not (d == days[-1] and len(days) > 1 and d.endswith('-01') and d > days[0])] if days else days
    if not days:
        print(f'{label}: no common days ({len(fa)} files for A, {len(fb)} for B)'); return
    res = {v: [] for v in varlist}
    site = {s: [] for s in SITES}
    with Dataset(fa[days[0]]) as d:
        w = np.asarray(d['area'][:], np.float64).ravel() if 'area' in d.variables else None
        if 'landfrac' in d.variables:
            lf = np.asarray(d['landfrac'][:], np.float64).ravel()
            w = w * np.where(np.isfinite(lf), lf, 0.0)
        lat = np.asarray(d['lat'][:], np.float64).ravel() if 'lat' in d.variables else None
        lon = np.asarray(d['lon'][:], np.float64).ravel() if 'lon' in d.variables else None
        sidx = {s: nearest(lat, lon, t) for s, t in SITES.items()} if (lat is not None and lat.size == w.size) else {}
    for day in days:
        with Dataset(fa[day]) as da, Dataset(fb[day]) as db:
            for v in varlist:
                if v not in da.variables or v not in db.variables:
                    res[v].append(np.nan); continue
                xa = np.ma.filled(da[v][:].astype(np.float64), np.nan).reshape(-1, w.size)
                xb = np.ma.filled(db[v][:].astype(np.float64), np.nan).reshape(-1, w.size)
                ok = np.isfinite(xa) & np.isfinite(xb) & (w > 0)
                ww = np.broadcast_to(w, xa.shape)[ok]
                dif = np.sqrt(np.sum(ww * (xa - xb)[ok]**2) / np.sum(ww))
                mean = np.sum(ww * xa[ok]) / np.sum(ww)
                var = np.sqrt(np.sum(ww * (xa[ok] - mean)**2) / np.sum(ww))
                res[v].append(dif / var if var > 0 else np.nan)
                if v == 'T' and sidx:
                    for s, i in sidx.items():
                        site[s].append(float(np.nanmean(np.abs(xa[:, i] - xb[:, i]))))
    print(f'\n== {label}: {len(days)} common days, {days[0]} .. {days[-1]}')
    print('   normalized global RMS difference A-B by day (day 1 = first common day); S = days to discard before the difference stays at its plateau')
    print('   %-12s' % 'field' + ''.join('%7d' % (k + 1) for k in range(len(days))) + '   S')
    n = args.plateau_days
    for v in varlist:
        r = np.array(res[v])
        if np.all(np.isnan(r)):
            continue
        plateau = np.nanmedian(r[-n:]) if len(r) >= n else np.nan
        s = '-'
        if np.isfinite(plateau):
            within = r <= 1.2 * plateau + 1e-30
            for k in range(len(r)):
                if np.all(within[k:]):
                    s = str(k); break
        print('   %-12s' % v + ''.join('%7.3f' % x for x in r) + '   ' + s)
    if any(site.values()):
        print('   T at sites, mean |A-B| over the column (K)')
        for s, vals in site.items():
            print('   %-12s' % s + ''.join('%7.3f' % x for x in vals))

compare('cam.h0a', CAMV, 'ncol', 'CAM daily means')
compare('clm2.h0a', CLMV, 'lndgrid', 'CLM daily means (land, area x landfrac weighted)')
