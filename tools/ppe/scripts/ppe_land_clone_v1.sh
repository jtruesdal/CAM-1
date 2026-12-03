#!/bin/bash
# ppe_land_clone_v1.sh BASE NAME START_YEAR NMONTHS -- a --keepexe clone of a built Betacast land case
# (e.g. L1) with a different start: RUN_STARTDATE = START_YEAR-01-01, STOP_N = NMONTHS months, and the
# DATM years aligned to the same period.  Everything else (initial file, init_interp, tuning mode, land
# use, monthly restarts, priority, ERA5 streams) is inherited.  Set up, namelists previewed, not submitted.
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
CASES=/glade/campaign/cgd/amp/jet/cases
base=${1:?BASE}; name=${2:?NAME}; y0=${3:?START_YEAR}; nm=${4:?NMONTHS}
C=$CASES/$name
[ -d "$C" ] && { echo "$C already exists"; exit 1; }
y1=$(( y0 + nm / 12 ))
"$CAMROOT/cime/scripts/create_clone" --case "$C" --clone "$CASES/$base" --keepexe \
    --project P93300042 > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
cd "$C"
./xmlchange RUN_STARTDATE=$y0-01-01,STOP_OPTION=nmonths,STOP_N=$nm
./xmlchange DATM_YR_ALIGN=$y0,DATM_YR_START=$y0,DATM_YR_END=$y1
./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
echo "== $name"
./xmlquery RUN_STARTDATE,STOP_OPTION,STOP_N,DATM_YR_ALIGN,DATM_YR_START,DATM_YR_END,REST_OPTION,REST_N,LND_TUNING_MODE,JOB_PRIORITY,BUILD_COMPLETE | grep -E '^\s+[A-Z_]+:'
grep -h -i -E '^\s*(finidat|use_init_interp)\s*=' CaseDocs/lnd_in
echo "-- lnd_in differences from $base (expected: none apart from start_ymd):"
diff <(grep -v '^ *!' $CASES/$base/CaseDocs/lnd_in) <(grep -v '^ *!' CaseDocs/lnd_in) || true
