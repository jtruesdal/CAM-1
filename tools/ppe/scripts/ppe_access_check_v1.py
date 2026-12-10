#!/usr/bin/env python3
"""ppe_access_check_v1.py CASEDIR [CASEDIR ...] [--file PATH ...]

Can the current user run the PPE scripts with these cases' inputs? Run it as the new user, e.g. against an
existing SCAM base (it reads what a new base will read) and the forcing case:

    ppe_access_check_v1.py /glade/campaign/cgd/amp/jet/cases/PPE.smoke.004 \
        /glade/campaign/cgd/amp/jet/cases/PPE.prod.2002 --file FORCING.nc

Checks, for the current user:
- every absolute path in the cases' CaseDocs namelists and user_nl_* files (input data, initial files,
  forcing file, nudging directory; a path with a date template is checked through its directory);
- the cases' own files the scripts read (CaseDocs/atm_in, lnd_in, user_nl_cam, env_*.xml);
- the PPE_* locations of ppe_noise_v8.sh (checkout: readable, create_newcase executable; PPE_CASES and the
  scratch directory: writable).
Prints the paths that fail and a summary; exit status 1 if any fail.
"""
import glob, os, re, sys

args = sys.argv[1:]
files = []
while '--file' in args:
    i = args.index('--file'); files.append(args[i + 1]); del args[i:i + 2]
cases = args
user = os.environ.get('USER', '?')
env = {
    'PPE_CAMROOT': os.environ.get('PPE_CAMROOT', '/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726'),
    'PPE_CASES': os.environ.get('PPE_CASES', '/glade/campaign/cgd/amp/jet/cases'),
    'PPE_FAST': os.environ.get('PPE_FAST', '/glade/campaign/cgd/amp/jet/inputdata_fast'),
    'PPE_SCRATCH': os.environ.get('PPE_SCRATCH') or '/glade/derecho/scratch/' + user,
}
checks = []   # (path, mode, why)
for k in ('PPE_CAMROOT', 'PPE_FAST'):
    checks.append((env[k], 'r', k))
checks.append((os.path.join(env['PPE_CAMROOT'], 'cime/scripts/create_newcase'), 'x', 'PPE_CAMROOT'))
checks.append((env['PPE_CASES'], 'w', 'PPE_CASES (new cases go here)'))
checks.append((env['PPE_SCRATCH'], 'w', 'PPE_SCRATCH (runs and members)'))
pathre = re.compile(r"(/glade/[^\s'\",]+)")
for c in cases:
    for f in ('CaseDocs/atm_in', 'CaseDocs/lnd_in', 'user_nl_cam', 'env_run.xml', 'env_build.xml', 'env_case.xml'):
        checks.append((os.path.join(c, f), 'r', os.path.basename(c)))
    srcs = sorted(glob.glob(os.path.join(c, 'CaseDocs', '*'))) + sorted(glob.glob(os.path.join(c, 'user_nl_*')))
    for s in srcs:
        try:
            text = open(s).read()
        except OSError:
            continue
        for p in sorted(set(pathre.findall(text))):
            p = p.rstrip('/')
            if '%' in p or '*' in p or '$' in p:   # a date or other template: check its directory
                p = os.path.dirname(p.split('%')[0].split('*')[0].split('$')[0].rstrip('/') + '/x')
            checks.append((p, 'r', os.path.basename(c) + '/' + os.path.relpath(s, c)))
for f in files:
    checks.append((f, 'r', '--file'))

def ok(p, mode):
    if not os.path.exists(p):
        return 'missing'
    if mode == 'r':
        good = os.access(p, os.R_OK) and (not os.path.isdir(p) or os.access(p, os.X_OK))
    elif mode == 'w':
        good = os.path.isdir(p) and os.access(p, os.W_OK | os.X_OK)
    else:
        good = os.access(p, os.X_OK)
    return None if good else {'r': 'not readable', 'w': 'not writable', 'x': 'not executable'}[mode]

seen, bad = set(), []
for p, mode, why in checks:
    if (p, mode) in seen:
        continue
    seen.add((p, mode))
    r = ok(p, mode)
    if r:
        bad.append((p, r, why))
print(f'user {user}: {len(seen)} paths checked, {len(bad)} problems')
for p, r, why in bad:
    print(f'  {r:15s} {p}   ({why})')
sys.exit(1 if bad else 0)
