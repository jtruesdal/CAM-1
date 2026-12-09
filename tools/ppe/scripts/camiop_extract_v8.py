#!/usr/bin/env python3
"""camiop_extract_v8.py CASE OUTDIR [--sites NAME:LAT:LON,...] [--run RUNDIR]

Cut a PPE segment's global CAMIOP files (CASE.cam.h1i.<date>-00000.nc, one per model day) down to
single columns, one file per site for the whole segment: OUTDIR/<CASE>.<site>.camiop.nc.

For each site the nearest column is found separately on each horizontal dimension (ncol_d with
lat_d/lon_d, ncol with lat/lon), by great-circle distance; every variable keeps its dimensions with
the horizontal one reduced to 1, so SCAM reads the file like the global one (its reader accepts any
set of columns).  Variables without a horizontal dimension are copied (time-dependent ones
concatenated along time).  Output format: 64-bit offset netCDF.
Default sites: Manus, Nauru, Darwin, Barrow, SGP.

v8: --read records (default) reads each daily file record by record: all variables of one time sample,
then the next, i.e. sequentially through the file.  --read variables reads each variable over all
records (v7's order: 48 jumps through a 25 GB file per variable).  Same output either way.  Workers run
in a concurrent.futures pool: a worker killed by the system (e.g. out of memory) stops the run with an
error instead of hanging it.

v7: --workers N reads and cuts N daily files at once (one process each); the main process writes the
columns in day order, so the output is the same as with one worker.  The daily files are read whole, at
about 25 GB per day for ne30 CAMIOP; one worker took ~73 s per day on Derecho.  Memory: each worker
holds one variable of one day plus its columns, and up to 2N days of columns wait for the writer.
Checks first that no daily file is truncated (smaller than its records need, or than the other files with
the same number of samples): past its end a classic file reads as zeros, without an error, so v5/v6
would have copied zeros silently.  Also stops if an extracted value is netCDF's default fill.

v6: the output is written as netCDF-4 classic (contiguous variables) and converted to 64-bit offset
with nccopy at the end (must be on PATH).  v5 wrote netCDF-3 directly: with a fixed time dimension every
variable is allocated when defined, and each definition moved all the data already allocated (quadratic;
for the 101-column year, hours of I/O before any data).  Same output.  Prints the time per daily file.

--combined NAME writes one file instead, OUTDIR/<CASE>.<NAME>.camiop.nc, with all the sites' columns
(ncol = ncol_d = number of sites, in --sites order): SCAM picks the column nearest its PTS_LAT/PTS_LON,
so one file serves every site and a member's site is chosen by the case settings alone.
--sites-file FILE reads the sites from a file (NAME LAT LON per line, # comments) instead.
--ids LIST and --groups LIST select entries of the reference list by ID (e.g. 1-7,23,40-45) or group
(e.g. A,B) from --reference (default sites_reference_v2.txt next to this script: ID NAME LAT LON GROUP).
A combined file holds each column once (several IDs may share an ne30 column) and records, in its global
attribute site_columns, "ID:NAME:column" for every selected entry (column = 0-based position in the file).
--neighbors N takes the N nearest columns around each site (on each horizontal dimension), named
<site>.1 (nearest) .. <site>.N, e.g. N=9 for a block of ~300 km at ne30.
"""
import argparse, glob, math, multiprocessing, os, shutil, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from netCDF4 import Dataset, default_fillvals

SITES = 'manus:-2.06:147.43,nauru:-0.521:166.916,darwin:-12.425:130.892,barrow:71.323:203.389,sgp:36.605:262.515'
ap = argparse.ArgumentParser()
ap.add_argument('case'); ap.add_argument('outdir')
ap.add_argument('--sites', default=SITES)
ap.add_argument('--run', default=None, help='run directory (default /glade/derecho/scratch/jet/CASE/run)')
ap.add_argument('--combined', default=None, help='write one file with all the sites as columns')
ap.add_argument('--sites-file', default=None)
ap.add_argument('--neighbors', type=int, default=1)
ap.add_argument('--workers', type=int, default=1, help='processes reading daily files (default 1)')
ap.add_argument('--read', choices=('records', 'variables'), default='records',
                help='read order within a daily file (default records: sequential)')
ap.add_argument('--ids', default=None); ap.add_argument('--groups', default=None)
ap.add_argument('--reference', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sites_reference_v2.txt'))
a = ap.parse_args()
if not shutil.which('nccopy'):
    sys.exit('nccopy not on PATH (module load netcdf, or the scamppe environment)')
run = a.run or f'/glade/derecho/scratch/jet/{a.case}/run'
files = sorted(glob.glob(os.path.join(run, f'{a.case}.cam.h1i.*.nc')))
if not files:
    sys.exit(f'no CAMIOP files {a.case}.cam.h1i.*.nc in {run}')
ids_of = {}
if a.ids or a.groups:
    want = set()
    for part in (a.ids or '').split(','):
        if part.strip():
            lo, _, hi = part.partition('-')
            want |= set(range(int(lo), int(hi or lo) + 1))
    groups = set((a.groups or '').split(',')) - {''}
    sites = []
    for l in open(a.reference):
        if l.strip() and not l.lstrip().startswith('#'):
            i, n, la, lo, g = l.split()[:5]
            if int(i) in want or g in groups:
                sites.append((n, float(la), float(lo))); ids_of[n] = int(i)
    if not sites:
        sys.exit('no reference entries selected')
elif a.sites_file:
    sites = [(l.split()[0], float(l.split()[1]), float(l.split()[2])) for l in open(a.sites_file)
             if l.strip() and not l.lstrip().startswith('#')]
else:
    sites = [(s.split(':')[0], float(s.split(':')[1]), float(s.split(':')[2])) for s in a.sites.split(',')]
os.makedirs(a.outdir, exist_ok=True)
HDIMS = {'ncol_d': ('lat_d', 'lon_d'), 'ncol': ('lat', 'lon')}

def nearest(lats, lons, tlat, tlon, k=1):
    d = math.pi / 180.
    h = np.sin(0.5*d*(lats - tlat))**2 + np.cos(d*tlat)*np.cos(d*lats)*np.sin(0.5*d*(lons - tlon))**2
    return [int(i) for i in np.argsort(h, kind='stable')[:k]]

with Dataset(files[0]) as d0:
    cols = {}   # site -> {hdim: index}
    expanded = []
    for name, tlat, tlon in sites:
        names = [name] if a.neighbors == 1 else [f'{name}.{j+1}' for j in range(a.neighbors)]
        for nm in names:
            cols[nm] = {}
        for hd, (vla, vlo) in HDIMS.items():
            if hd in d0.dimensions and vla in d0.variables:
                la = np.asarray(d0[vla][:], np.float64); lo = np.asarray(d0[vlo][:], np.float64)
                for nm, i in zip(names, nearest(la, lo, tlat, tlon % 360, a.neighbors)):
                    cols[nm][hd] = i
                    print(f'{nm:10s} {hd:7s} column {i+1:6d} at {la[i]:9.4f} {lo[i]:9.4f}')
        expanded += [(nm, tlat, tlon) for nm in names]
    sites = expanded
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
# truncated classic files read as zeros past their end, without an error: check every file's size
# against what its records need, and files with the same number of samples against each other
sizes = {}
for f in files:
    with Dataset(f) as d:
        n = len(d.dimensions[tdim])
        ntotal += n
        if d.file_format.startswith('NETCDF3') and d.dimensions[tdim].isunlimited():
            rec = sum(-(-int(np.prod(v.shape[1:], dtype=np.int64)) * v.dtype.itemsize // 4) * 4
                      for v in d.variables.values() if v.dimensions[:1] == (tdim,))
            if os.path.getsize(f) < n * rec:
                sys.exit(f'{f}: {os.path.getsize(f)} bytes, its {n} records need at least {n * rec}: truncated')
            sizes.setdefault(n, []).append((os.path.getsize(f), f))
for n, fs in sizes.items():
    big = max(fs)[0]
    short = [f for z, f in fs if z < big]
    if short:
        sys.exit(f'smaller than the other files with {n} time samples ({big} bytes), probably truncated: '
                 + ', '.join(short))
# a combined file holds each column once: entries sharing a column are written once
if a.combined:
    uniq, pos = [], {}
    for n, _, _ in sites:
        key = tuple(sorted(cols[n].items()))
        if key not in pos:
            pos[key] = len(uniq); uniq.append(n)
    where = {n: pos[tuple(sorted(cols[n].items()))] for n, _, _ in sites}
    groups = {a.combined: uniq}
else:
    groups = {n: [n] for n, _, _ in sites}
    where = {n: 0 for n, _, _ in sites}
gmembers = {name: members for name, members in groups.items()}

def cut(data, dims, members):
    """The output's columns of an array with dimensions dims (whole if no horizontal dimension)."""
    if any(dn in HDIMS for dn in dims):
        hd = [dn for dn in dims if dn in HDIMS][0]
        sl = tuple([cols[m][hd] for m in members] if dn == hd else slice(None) for dn in dims)
        return np.ascontiguousarray(data[sl])
    return data

def extract(f):
    """Read one daily file; return its number of time samples and, for every output and variable,
    the output's columns (variables without a horizontal dimension whole)."""
    res = {}
    with Dataset(f) as d:
        d.set_auto_mask(False)
        n = len(d.dimensions[tdim])
        recvars = [vn for vn, v in d.variables.items() if a.read == 'records' and v.dimensions[:1] == (tdim,)]
        for vn, v in d.variables.items():
            if vn not in recvars:
                for name, members in gmembers.items():
                    res[(name, vn)] = cut(v[...], v.dimensions, members)
        if recvars:
            # record by record: the variables of one record lie together in the file, in definition order
            parts = {(name, vn): [] for name in gmembers for vn in recvars}
            for t in range(n):
                for vn in recvars:
                    v = d.variables[vn]
                    data = v[t]
                    for name, members in gmembers.items():
                        parts[(name, vn)].append(cut(data, v.dimensions[1:], members))
            for key, ps in parts.items():
                res[key] = np.stack(ps) if ps else np.empty((0,) + d.variables[key[1]].shape[1:], d.variables[key[1]].dtype)
        for vn, v in d.variables.items():
            for name in gmembers:
                # netCDF's default fill means never written; CAM's own missing value is 1e36, not this
                fv = default_fillvals.get(v.dtype.str[1:]) if v.dtype.kind in 'fiu' else None
                if fv is not None and np.any(res[(name, vn)] == fv):
                    raise RuntimeError(f'{f}: {vn} has unwritten (default fill) values in the extracted columns')
    return n, res

# start the workers before any output file is open (fork copies the parent)
pool = (ProcessPoolExecutor(a.workers, mp_context=multiprocessing.get_context('fork'))
        if a.workers > 1 else None)
with Dataset(files[0]) as d0:
    for name, members in groups.items():
        out = os.path.join(a.outdir, f'{a.case}.{name}.camiop.nc')
        o = Dataset(out + '.nc4.tmp', 'w', format='NETCDF4_CLASSIC')
        o.set_fill_off()
        o.setncatts({k: d0.getncattr(k) for k in d0.ncattrs()})
        o.setncattr('camiop_extract', '; '.join(f'{m}: columns {cols[m]} (0-based)' for m in members)
                    + f' from {len(files)} daily files of {a.case}')
        listed = [n for n, _, _ in sites if (a.combined or n == name)]
        o.setncattr('site_columns', ';'.join(f'{ids_of.get(n, 0)}:{n}:{where[n]}' for n in listed))
        for dn, dm in d0.dimensions.items():
            if dn == tdim:
                o.createDimension(dn, ntotal)
            elif dn in HDIMS:
                o.createDimension(dn, len(members))
            else:
                o.createDimension(dn, len(dm))
        for vn, v in d0.variables.items():
            nv = o.createVariable(vn, v.dtype, v.dimensions, contiguous=True)
            nv.setncatts({k: v.getncattr(k) for k in v.ncattrs() if k != '_FillValue'})
        outs[name] = (out, o, members)
nt = 0
t0 = time.time()
def in_order(depth):
    """Results of extract() for the files in order, with at most `depth` files in flight."""
    if not pool:
        for f in files:
            yield extract(f)
        return
    pending, nxt = [], 0
    while nxt < len(files) or pending:
        while nxt < len(files) and len(pending) < depth:
            pending.append(pool.submit(extract, files[nxt])); nxt += 1
        yield pending.pop(0).result()
results = in_order(2 * a.workers)
try:
    for k, (f, (n, res)) in enumerate(zip(files, results)):
        for name, (out, o, members) in outs.items():
            for vn, nv in o.variables.items():
                dims = nv.dimensions
                part = res[(name, vn)]
                if tdim in dims:
                    idx = [slice(None)] * len(dims); idx[dims.index(tdim)] = slice(nt, nt + n)
                    nv[tuple(idx)] = part
                elif k == 0:
                    nv[...] = part
        nt += n
        print(f'{k+1:3d}/{len(files)} {os.path.basename(f)}: {nt} time samples so far, {time.time() - t0:.0f} s', flush=True)
except BaseException:
    # stop the workers (otherwise Python waits for them at exit) and drop the unfinished outputs
    if pool:
        for pr in list(getattr(pool, '_processes', {}).values()):
            pr.terminate()
        pool.shutdown(wait=False, cancel_futures=True)
    for name, (out, o, members) in outs.items():
        o.close(); os.remove(out + '.nc4.tmp')
    if pool:
        # end now: Python's exit handler would wait for the pool's threads
        import traceback
        traceback.print_exc(); sys.stdout.flush(); sys.stderr.flush()
        os._exit(1)
    raise
if pool:
    pool.shutdown()
for name, (out, o, members) in outs.items():
    o.close()
    subprocess.run(['nccopy', '-k', '64-bit offset', out + '.nc4.tmp', out], check=True)
    os.remove(out + '.nc4.tmp')
    print(f'wrote {out}: {nt} time samples, {time.time() - t0:.0f} s')
