#!/bin/bash
# ppe_production_v1.sh NAME START MONTHS FINIDAT -- a continuous CAMIOP forcing run for the PPE:
# ppe_segment_v7.sh (FHIST_DARTC6 ne30, ERA5 nudging, -camiop, normal FHIST H2O forcing) with the land
# from FINIDAT, then: CAMIOP output every step (write_camiop) and an initial file (cam.i) on the 1st of
# every month (inithist = 'MONTHLY'), restarts every month, one month per job (RESUBMIT = MONTHS-1).
# Needs compassdev with the write_camiop namelist.  Not built: build through qcmd, then submit.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
CASES=/glade/campaign/cgd/amp/jet/cases
name=${1:?NAME}; start=${2:?START}; months=${3:?MONTHS}; fini=${4:?FINIDAT}
bash "$HERE/ppe_segment_v7.sh" "$name" "$start" 31 --finidat "$fini" > "$CASES/$name.v7.log" 2>&1 || { tail -20 "$CASES/$name.v7.log"; exit 1; }
cd "$CASES/$name"
sed -i -e '/^ *inithist *=/d' -e '/^ *write_camiop *=/d' user_nl_cam
printf "write_camiop = .true.\ninithist = 'MONTHLY'\n" >> user_nl_cam
./xmlchange STOP_OPTION=nmonths,STOP_N=1,REST_OPTION=nmonths,REST_N=1,RESUBMIT=$((months-1))
./xmlchange JOB_WALLCLOCK_TIME=01:30:00 --subgroup case.run
./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
echo "== $name"
./xmlquery CAM_CONFIG_OPTS,RUN_STARTDATE,STOP_OPTION,STOP_N,REST_OPTION,REST_N,RESUBMIT,JOB_WALLCLOCK_TIME --subgroup case.run 2>/dev/null | grep -E '^\s+[A-Z_]+:' || true
grep -h -i -E '^\s*(write_camiop|inithist|nhtfrq|mfilt|nudge_path|ext_frc_specifier)\s*=' CaseDocs/atm_in | cut -c1-140
grep -h -i -E '^\s*(finidat|use_init_interp)\s*=' CaseDocs/lnd_in
