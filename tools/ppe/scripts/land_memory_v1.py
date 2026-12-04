#!/usr/bin/env python3
"""land_memory_v1.py L1 L2 [--scratch DIR]

Land memory of the initial state, from two offline land runs that differ only in their start (L2 starts
later): over their common months both see the same ERA5 forcing, so their difference is memory of their
different initial states.  From the monthly history (clm2.h0*) of both runs, per common month and region:

    D = RMS_w(L2 - L1),  V = RMS_w(L1 - mean_w(L1)),  R = D / V      (w = area x landfrac)

for total water storage, shallow and deep soil water and temperature, water table, snow and the surface
fluxes.  Printed as yearly means of R (and the RMS difference D in the field's units for the last year),
then, for each field and region, the last year in which R exceeded 0.05 (memory still noticeable).
Regions: global land, tropics (|lat| < 23.5), northern and southern mid-latitudes (23.5-60), high northern
latitudes (> 60).
"""
import argparse, glob, os, re, sys
import numpy as np
from netCDF4 import Dataset

ap = argparse.ArgumentParser()
ap.add_argument('l1'); ap.add_argument('l2')
ap.add_argument('--scratch', default='/glade/derecho/scratch/jet')
a = ap.parse_args()

def files(case):
    fs = sorted(glob.glob(f'{a.scratch}/{case}/run/{case}.clm2.h0*.nc'))
    out = {}
    for f in fs:
        m = re.search(r'\.(\d{4}-\d{2})(-\d{5})?\.nc$', f)
        if m:
            out[m.group(1)] = f
    return out

f1, f2 = files(a.l1), files(a.l2)
months = sorted(set(f1) & set(f2))
if not months:
    sys.exit('no common months')
print(f'== land memory: {a.l2} - {a.l1}, {len(months)} common months {months[0]} .. {months[-1]}')

with Dataset(f1[months[0]]) as d:
    lat = np.asarray(d['lat'][:]).ravel()
    w = np.asarray(d['area'][:], dtype=float).ravel() * np.asarray(d['landfrac'][:], dtype=float).ravel()
    w = np.where(np.isfinite(w), w, 0.0)
    nsoi = len(d.dimensions['levsoi']) if 'levsoi' in d.dimensions else None
    ngrnd = len(d.dimensions['levgrnd']) if 'levgrnd' in d.dimensions else None
REG = {'global': np.ones_like(lat, bool), 'tropics': np.abs(lat) < 23.5,
       'N midlat': (lat >= 23.5) & (lat < 60), 'S midlat': (lat <= -23.5) & (lat > -60), 'N high': lat >= 60}

# derived fields: (name, variable, level slice or None, units)
FIELDS = [('TWS', 'TWS', None, 'mm'), ('H2OSOI 0-10', 'H2OSOI', (0, 10), 'mm3/mm3'),
          ('H2OSOI 10+', 'H2OSOI', (10, nsoi), 'mm3/mm3'), ('TSOI 0-10', 'TSOI', (0, 10), 'K'),
          ('TSOI 10+', 'TSOI', (10, ngrnd), 'K'), ('ZWT', 'ZWT', None, 'm'), ('H2OSNO', 'H2OSNO', None, 'mm'),
          ('EFLX_LH_TOT', 'EFLX_LH_TOT', None, 'W/m2'), ('FSH', 'FSH', None, 'W/m2')]

def get(d, var, sl):
    if var not in d.variables:
        return None
    x = np.asarray(d[var][:], dtype=float)
    x = np.where(np.abs(x) > 1e30, np.nan, x)
    x = x[0] if x.shape[0] == 1 else x                 # drop time
    if sl is not None:
        x = np.nanmean(x[sl[0]:sl[1]], axis=0)         # mean over the layers
    return x.ravel()

R = {(n, r): [] for n, _, _, _ in FIELDS for r in REG}
D = {(n, r): [] for n, _, _, _ in FIELDS for r in REG}
for mth in months:
    with Dataset(f1[mth]) as d1, Dataset(f2[mth]) as d2:
        for n, var, sl, _ in FIELDS:
            x1, x2 = get(d1, var, sl), get(d2, var, sl)
            for r, m in REG.items():
                if x1 is None:
                    R[n, r].append(np.nan); D[n, r].append(np.nan); continue
                ok = m & np.isfinite(x1) & np.isfinite(x2) & (w > 0)
                ww = w[ok]
                dd = np.sqrt(np.sum(ww * (x2[ok] - x1[ok]) ** 2) / ww.sum())
                mu = np.sum(ww * x1[ok]) / ww.sum()
                vv = np.sqrt(np.sum(ww * (x1[ok] - mu) ** 2) / ww.sum())
                D[n, r].append(dd); R[n, r].append(dd / vv if vv > 0 else np.nan)

years = sorted(set(m[:4] for m in months))
for r in REG:
    print(f'\n-- {r}: yearly mean of R = RMS(L2-L1)/spatial RMS(L1); last column: RMS(L2-L1) in the last year')
    print('   field        ' + ''.join(f'{y:>7s}' for y in years) + '   last-yr RMS diff')
    for n, _, _, u in FIELDS:
        rr = np.array(R[n, r]); dd = np.array(D[n, r])
        if np.all(np.isnan(rr)):
            continue
        ym = [np.nanmean(rr[[i for i, m in enumerate(months) if m.startswith(y)]]) for y in years]
        last = np.nanmean(dd[[i for i, m in enumerate(months) if m.startswith(years[-1])]])
        print(f'   {n:12s} ' + ''.join(f'{v:7.3f}' for v in ym) + f'   {last:10.3g} {u}')

print('\n-- last year with yearly-mean R > 0.05 (memory of the start still noticeable)')
print('   field        ' + ''.join(f'{r:>10s}' for r in REG))
for n, _, _, _ in FIELDS:
    row = []
    for r in REG:
        rr = np.array(R[n, r])
        ym = {y: np.nanmean(rr[[i for i, m in enumerate(months) if m.startswith(y)]]) for y in years}
        above = [y for y in years if ym[y] > 0.05]
        row.append(above[-1] if above else 'none')
    print(f'   {n:12s} ' + ''.join(f'{v:>10s}' for v in row))
