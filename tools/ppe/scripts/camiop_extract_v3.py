#!/usr/bin/env python3
"""camiop_extract_v3.py CASE OUTDIR [--sites NAME:LAT:LON,...] [--run RUNDIR]

Cut a PPE segment's global CAMIOP files (CASE.cam.h1i.<date>-00000.nc, one per model day) down to
single columns, one file per site for the whole segment: OUTDIR/<CASE>.<site>.camiop.nc.

For each site the nearest column is found separately on each horizontal dimension (ncol_d with
lat_d/lon_d, ncol with lat/lon), by great-circle distance; every variable keeps its dimensions with
the horizontal one reduced to 1, so SCAM reads the file like the global one (its reader accepts any
set of columns).  Variables without a horizontal dimension are copied (time-dependent ones
concatenated along time).  Output format: 64-bit offset netCDF.
Default sites: Manus, Nauru, Darwin, Barrow, SGP.
"""
import argparse, glob, math, os, sys
import numpy as np
from netCDF4 import Dataset

SITES = 'manus:-2.06:147.43,nauru:-0.521:166.916,darwin:-12.425:130.892,barrow:71.323:203.389,sgp:36.605:262.515'
ap = argparse.ArgumentParser()
ap.add_argument('case'); ap.add_argument('outdir')
ap.add_argument('--sites', default=SITES)
ap.add_argument('--run', default=None, help='run directory (default /glade/derecho/scratch/jet/CASE/run)')
a = ap.parse_args()
run = a.run or f'/glade/derecho/scratch/jet/{a.case}/run'
files = sorted(glob.glob(os.path.join(run, f'{a.case}.cam.h1i.*.nc')))
if not files:
    sys.exit(f'no CAMIOP files {a.case}.cam.h1i.*.nc in {run}')
sites = [(s.split(':')[0], float(s.split(':')[1]), float(s.split(':')[2])) for s in a.sites.split(',')]
os.makedirs(a.outdir, exist_ok=True)
HDIMS = {'ncol_d': ('lat_d', 'lon_d'), 'ncol': ('lat', 'lon')}

def nearest(lats, lons, tlat, tlon):
    d = math.pi / 180.
    h = np.sin(0.5*d*(lats - tlat))**2 + np.cos(d*tlat)*np.cos(d*lats)*np.sin(0.5*d*(lons - tlon))**2
    return int(np.argmin(h))

with Dataset(files[0]) as d0:
    cols = {}   # site -> {hdim: index}
    for name, tlat, tlon in sites:
        cols[name] = {}
        for hd, (vla, vlo) in HDIMS.items():
            if hd in d0.dimensions and vla in d0.variables:
                la = np.asarray(d0[vla][:], np.float64); lo = np.asarray(d0[vlo][:], np.float64)
                i = nearest(la, lo, tlat, tlon)
                cols[name][hd] = i
                print(f'{name:8s} {hd:7s} column {i+1:6d} at {la[i]:9.4f} {lo[i]:9.4f}')
    tdim = [d for d, v in d0.dimensions.items() if v.isunlimited()]
    tdim = tdim[0] if tdim else 'time'

# one pass over the daily files: each variable is read whole (large contiguous reads; a single column
# of a (time, lev, ncol) variable would be one small read per time and level) and every site's column
# is taken from it
outs = {}
# total number of time samples, so the output's time dimension can be fixed (not UNLIMITED): a
# record (unlimited) layout interleaves every time-dependent variable, and reading one variable's
# whole series (SCAM reads the time axis at startup) then touches the whole file
ntotal = 0
for f in files:
    with Dataset(f) as d:
        ntotal += len(d.dimensions[tdim])
with Dataset(files[0]) as d0:
    for name, _, _ in sites:
        out = os.path.join(a.outdir, f'{a.case}.{name}.camiop.nc')
        o = Dataset(out, 'w', format='NETCDF3_64BIT_OFFSET')
        o.setncatts({k: d0.getncattr(k) for k in d0.ncattrs()})
        o.setncattr('camiop_extract', f'{name}: columns {cols[name]} (0-based) from {len(files)} daily files of {a.case}')
        for dn, dm in d0.dimensions.items():
            if dn == tdim:
                o.createDimension(dn, ntotal)
            elif dn in HDIMS:
                o.createDimension(dn, 1)
            else:
                o.createDimension(dn, len(dm))
        for vn, v in d0.variables.items():
            nv = o.createVariable(vn, v.dtype, v.dimensions)
            nv.setncatts({k: v.getncattr(k) for k in v.ncattrs() if k != '_FillValue'})
        outs[name] = (out, o)
nt = 0
for k, f in enumerate(files):
    with Dataset(f) as d:
        d.set_auto_mask(False)
        n = len(d.dimensions[tdim])
        for vn, v in d.variables.items():
            dims = v.dimensions
            data = v[...] if dims else v[...]
            for name, (out, o) in outs.items():
                if any(dn in HDIMS for dn in dims):
                    sl = tuple(slice(cols[name][dn], cols[name][dn] + 1) if dn in HDIMS else slice(None) for dn in dims)
                    part = data[sl]
                else:
                    part = data
                if tdim in dims:
                    idx = [slice(None)] * len(dims); idx[dims.index(tdim)] = slice(nt, nt + n)
                    o[vn][tuple(idx)] = part
                elif k == 0:
                    o[vn][...] = part
    nt += n
    print(f'{k+1:3d}/{len(files)} {os.path.basename(f)}: {nt} time samples so far', flush=True)
for name, (out, o) in outs.items():
    o.close()
    print(f'wrote {out}: {nt} time samples')
