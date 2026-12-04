#!/bin/bash
# ppe_land_testcase_v2.sh BASE NAME -- a 1-node test copy of a Betacast land case for debugging: a full
# clone (own build), every component on the same 128 tasks of one node, 1 model day, no restarts, 20 min in main
# (CIME allows at most 63 tasks in develop on Derecho).  Inherits the stream lists, history and namelists of BASE.  Set up, not built: build with
#   qcmd -A P93300042 -l walltime=01:00:00 -- bash -c "cd <case> && ./case.build"
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
CASES=/glade/campaign/cgd/amp/jet/cases
base=${1:?BASE}; name=${2:?NAME}
C=$CASES/$name
[ -d "$C" ] && { echo "$C already exists"; exit 1; }
"$CAMROOT/cime/scripts/create_clone" --case "$C" --clone "$CASES/$base" \
    --project P93300042 > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
cd "$C"
./xmlchange NTASKS=128,ROOTPE=0,NTHRDS=1
./xmlchange STOP_OPTION=ndays,STOP_N=1,REST_OPTION=never,JOB_PRIORITY=premium
./xmlchange JOB_QUEUE=main,JOB_WALLCLOCK_TIME=00:20:00 --subgroup case.run
./case.setup --reset > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
echo "== $name"
./xmlquery NTASKS_ATM,NTASKS_LND,NTASKS_ROF,ROOTPE_ATM,ROOTPE_LND,STOP_OPTION,STOP_N,JOB_QUEUE,JOB_WALLCLOCK_TIME --subgroup case.run 2>/dev/null | grep -E '^\s+[A-Z_]+:' || true
grep -c "\.nc" user_nl_datm_streams | sed 's/^/stream files listed: /'
