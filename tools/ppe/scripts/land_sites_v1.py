#!/usr/bin/env python3
"""land_sites_v1.py L1 L2 [--sites NAME:LAT:LON,...] [--scratch DIR]

Land memory at single columns: for each site, the nearest land column (great-circle distance, land
fraction > 0) of the CLM history, and per year of the runs' common period the yearly mean of L2 - L1
(same ERA5 forcing, different starts) for the surface fluxes, soil water and temperature (layers 1-10 and
11+), the water table and snow.  The last line per site compares the last year's |L2 - L1| with the
column's own variability: the standard deviation of L1's monthly anomalies (seasonal cycle removed) over
the common period.  A ratio well below 1 means the start no longer matters at that column.
Default sites: SGP, Barrow, Darwin.
"""
import argparse, glob, re, sys
import numpy as np
from netCDF4 import Dataset

ap = argparse.ArgumentParser()
ap.add_argument('l1'); ap.add_argument('l2')
ap.add_argument('--sites', default='sgp:36.605:262.515,barrow:71.323:203.389,darwin:-12.425:130.892')
ap.add_argument('--scratch', default='/glade/derecho/scratch/jet')
a = ap.parse_args()

def files(case):
    out = {}
    for f in sorted(glob.glob(f'{a.scratch}/{case}/run/{case}.clm2.h0*.nc')):
        m = re.search(r'\.(\d{4}-\d{2})(-\d{5})?\.nc$', f)
        if m:
            out[m.group(1)] = f
    return out

f1, f2 = files(a.l1), files(a.l2)
months = sorted(set(f1) & set(f2))
if not months:
    sys.exit('no common months')
with Dataset(f1[months[0]]) as d:
    lat = np.asarray(d['lat'][:], dtype=float).ravel()
    lon = np.asarray(d['lon'][:], dtype=float).ravel()
    lf = np.asarray(d['landfrac'][:], dtype=float).ravel()
    nsoi = len(d.dimensions['levsoi']); ngrnd = len(d.dimensions['levgrnd'])

FIELDS = [('LH', 'EFLX_LH_TOT', None, 'W/m2'), ('SH', 'FSH', None, 'W/m2'),
          ('SW 0-10', 'H2OSOI', (0, 10), 'm3/m3'), ('SW 10+', 'H2OSOI', (10, nsoi), 'm3/m3'),
          ('T 0-10', 'TSOI', (0, 10), 'K'), ('T 10+', 'TSOI', (10, ngrnd), 'K'),
          ('ZWT', 'ZWT', None, 'm'), ('SNO', 'H2OSNO', None, 'mm')]

def colval(d, var, sl, i):
    x = np.asarray(d[var][:], dtype=float)
    x = x[0] if x.shape[0] == 1 else x
    x = x[..., i] if sl is None else x[sl[0]:sl[1], i]
    x = np.where(np.abs(x) > 1e30, np.nan, x)
    return float(np.nanmean(x)) if np.ndim(x) else float(x)

d2r = np.pi / 180
for s in a.sites.split(','):
    name, slat, slon = s.split(':'); slat, slon = float(slat), float(slon) % 360
    c = np.sin(lat * d2r) * np.sin(slat * d2r) + np.cos(lat * d2r) * np.cos(slat * d2r) * np.cos((lon - slon) * d2r)
    c = np.where(lf > 0, c, -2)
    i = int(np.argmax(c)); dist = np.arccos(min(1, c[i])) * 6371
    v1 = {n: [] for n, *_ in FIELDS}; v2 = {n: [] for n, *_ in FIELDS}
    for m in months:
        with Dataset(f1[m]) as d1, Dataset(f2[m]) as dd2:
            for n, var, sl, _ in FIELDS:
                v1[n].append(colval(d1, var, sl, i)); v2[n].append(colval(dd2, var, sl, i))
    print(f'\n== {name}: column {i} at {lat[i]:.3f} {lon[i]:.3f} ({dist:.0f} km), land fraction {lf[i]:.2f}')
    print('   year  ' + ''.join(f'{n:>11s}' for n, *_ in FIELDS) + '     (yearly mean L2 - L1)')
    years = sorted(set(m[:4] for m in months))
    for y in years:
        k = [j for j, m in enumerate(months) if m.startswith(y)]
        print(f'   {y}  ' + ''.join(f'{np.nanmean(np.array(v2[n])[k] - np.array(v1[n])[k]):11.3g}' for n, *_ in FIELDS))
    k = [j for j, m in enumerate(months) if m.startswith(years[-1])]
    row = []
    for n, *_ in FIELDS:
        x = np.array(v1[n]); mon = np.array([int(m[5:]) for m in months])
        anom = x - np.array([np.nanmean(x[mon == mm]) for mm in mon])
        sd = np.nanstd(anom)
        dl = np.nanmean(np.abs(np.array(v2[n])[k] - x[k]))
        row.append(dl / sd if sd > 0 else np.nan)
    print('   last/sd ' + ''.join(f'{r:11.2f}' for r in row) + '     |L2-L1| last year / sd of L1 monthly anomalies')
    print('   units   ' + ''.join(f'{u:>11s}' for *_, u in FIELDS))
