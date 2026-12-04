#!/usr/bin/env python3
"""ppe_land_streams_v1.py CASE YEAR0 YEAR1 -- trim the DATM stream file lists of a Betacast land case
(user_nl_datm_streams) to the forcing years YEAR0..YEAR1.

Betacast lists every monthly ERA5 file from 1950 to 2024.  To find the files bracketing the model date,
CDEPS reads time coordinates through the list, and each read of a 1 GB classic file with an UNLIMITED time
dimension on campaign storage touches all its records: hundreds of files before a 1990 start took 17
minutes (parallel reads) to over an hour (one I/O task).  With the list starting at the run's first month,
the first file already brackets the start.  The original is kept as user_nl_datm_streams.orig.
"""
import os, re, shutil, sys

CASES = '/glade/campaign/cgd/amp/jet/cases'
case, y0, y1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
d = case if os.path.isdir(case) else os.path.join(CASES, case)
f = os.path.join(d, 'user_nl_datm_streams')
lines = open(f).read().split('\n')
if not os.path.exists(f + '.orig'):
    shutil.copy2(f, f + '.orig')
out, i = [], 0
while i < len(lines):
    ln = lines[i]
    if re.match(r'^\s*[\w.]+:datafiles\s*=\s*\\\s*$', ln):
        head, files = ln, []
        i += 1
        while i < len(lines):
            entry = lines[i].strip()
            last = not entry.endswith('\\')
            path = entry.rstrip('\\').rstrip().rstrip(',').strip()
            if path:
                files.append(path)
            i += 1
            if last:
                break
        keep = [p for p in files
                if (m := re.search(r'\.(\d{4})-\d{2}\.nc$', p)) and y0 <= int(m.group(1)) <= y1]
        if not keep:
            sys.exit(f'no files for {y0}-{y1} in {head.strip()}')
        out.append(head)
        out += [p + ',\\' for p in keep[:-1]] + [keep[-1]]
        print(f'{head.split(":")[0].strip():24s} {len(files):4d} -> {len(keep):4d} files: '
              f'{os.path.basename(keep[0])} .. {os.path.basename(keep[-1])}')
        continue
    out.append(ln)
    i += 1
open(f, 'w').write('\n'.join(out))
