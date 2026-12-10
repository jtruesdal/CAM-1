#!/usr/bin/env python3
"""hist_bfb_v1.py DIR_A DIR_B

Compare every numeric variable of the CAM history files (*.cam.h*.nc) in DIR_A with the files of the same
name in DIR_B, exactly. Prints one line per file and == BFB or == NOT BFB. Used to check that a TOML
member m0000 reproduces its base case bit for bit.
"""
import glob, os, sys
import numpy as np
from netCDF4 import Dataset
a, b = sys.argv[1], sys.argv[2]
names = sorted(os.path.basename(f) for f in glob.glob(os.path.join(a, '*.cam.h*.nc')))
if not names:
    sys.exit('no CAM history files in ' + a)
bad = 0
for n in names:
    fb = os.path.join(b, n)
    if not os.path.exists(fb):
        print('missing in second dir:', n); bad += 1; continue
    da, db = Dataset(os.path.join(a, n)), Dataset(fb)
    da.set_auto_mask(False); db.set_auto_mask(False)
    nv, nd = 0, []
    for v in da.variables:
        if da[v].dtype.kind not in 'fiu' or v not in db.variables:
            continue
        x, y = da[v][...], db[v][...]
        nv += 1
        if not (x.shape == y.shape and np.array_equal(x, y)):
            nd.append(v)
    print(n, ':', nv, 'variables,', 'identical' if not nd else 'DIFFER: ' + ' '.join(nd[:12]))
    bad += len(nd) > 0
print('== BFB' if bad == 0 else '== NOT BFB in ' + str(bad) + ' file(s)')
