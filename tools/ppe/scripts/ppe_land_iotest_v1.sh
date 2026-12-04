#!/bin/bash
# ppe_land_iotest_v1.sh BASE NAME DAYS [XMLCHANGE_SETTINGS] -- a short --keepexe clone of a built land
# case for forcing-I/O tests: STOP_N=DAYS days, no restarts, 1 h premium in main, plus any extra
# ./xmlchange settings (comma-separated, e.g. PIO_TYPENAME_ATM=netcdf,PIO_STRIDE_ATM=128); set up and
# submitted.  Its speed: model days per wall hour from the timing file, or the log write times.
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
CASES=/glade/campaign/cgd/amp/jet/cases
base=${1:?BASE}; name=${2:?NAME}; days=${3:?DAYS}; extra=$4
C=$CASES/$name
[ -d "$C" ] && { echo "$C already exists"; exit 1; }
"$CAMROOT/cime/scripts/create_clone" --case "$C" --clone "$CASES/$base" --keepexe \
    --project P93300042 > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
cd "$C"
./xmlchange STOP_OPTION=ndays,STOP_N=$days,REST_OPTION=never,JOB_PRIORITY=premium
./xmlchange JOB_WALLCLOCK_TIME=01:00:00 --subgroup case.run
[ -n "$extra" ] && ./xmlchange "$extra"
./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
echo "== $name"
./xmlquery RUN_STARTDATE,STOP_OPTION,STOP_N,PIO_TYPENAME_ATM,PIO_STRIDE_ATM,NTASKS_ATM,JOB_PRIORITY 2>/dev/null | grep -E '^\s+[A-Z_]+:' || true
./case.submit 2>&1 | tail -n 1
