#!/bin/bash
# ppe_landab_v2.sh NAME START DAYS FINIDAT [--keepexe-from CASE]
# Coupled land A/B test: a nudged 3-D FHIST_DARTC6 ne30 run (the forcing configuration of the PPE, without
# -camiop and without CAMIOP output) whose land starts from FINIDAT ("default" = CLM's default initial
# file, as in the forcing segments).  Two such runs from the same date, one from the Betacast/ERA5 land state
# (L1) and one from the default file, differ only in their land initial state; their day-by-day difference
# (spinup_compare_v2.py) shows how much the land state matters once coupled to CAM and how long the
# difference lasts.  Daily means of CAM's and CLM's default fields.  use_init_interp = .true. for both.
# Not built: build the first case through qcmd, then make the second with --keepexe-from.
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
CASES=/glade/campaign/cgd/amp/jet/cases
FAST=/glade/campaign/cgd/amp/jet/inputdata_fast
PROJECT=P93300042
name=${1:?usage: ppe_landab_v2.sh NAME START DAYS FINIDAT [--keepexe-from CASE]}
start=${2:?START}; ndays=${3:?DAYS}; fini=${4:?FINIDAT or default}; base=""
[ "$5" = --keepexe-from ] && base=${6:?CASE}
[ "$fini" = default ] || [ -f "$fini" ] || { echo "no file $fini"; exit 1; }
C=$CASES/$name
[ -d "$C" ] && { echo "$C already exists"; exit 1; }
if [ -n "$base" ]; then
    "$CAMROOT/cime/scripts/create_clone" --case "$C" --clone "$CASES/$base" --keepexe \
        --project $PROJECT > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
    cd "$C"
    sed -i -e '/^ *finidat *=/d' -e '/^ *use_init_interp *=/d' user_nl_clm
else
    "$CAMROOT/cime/scripts/create_newcase" --case "$C" --compset FHIST_DARTC6 \
        --res ne30_ne30_mg17 --project $PROJECT --run-unsupported \
        > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
    cd "$C"
    ncpl=$(./xmlquery --value ATM_NCPL)
    ./xmlchange ROF_NCPL=$ncpl,GLC_NCPL=$ncpl,BFBFLAG=TRUE,DIN_LOC_ROOT=$FAST
    cat > user_nl_cam << NL
! coupled land A/B test (ppe_landab_v2.sh): daily means, ERA5 nudging as in the PPE forcing runs
NDENS    = 1
MFILT    = 1
nhtfrq   = -24
Nudge_Model            =.true.
Nudge_Path             ='/glade/campaign/cesm/community/StormSPEED/ERA5_nudging_input_1h/2002-2008/ne30np4/L32/'
Nudge_File_Template    ='ERA5_x_ne30np4_L32_rgC2_WO.%y-%m-%d-%s.nc'
Nudge_Force_Opt        = 1
Nudge_Times_Per_Day    = 24
Model_Times_Per_Day    = 48
Nudge_Uprof  =1
Nudge_Ucoef  =0.1667
Nudge_Vprof  =1
Nudge_Vcoef  =0.1667
Nudge_Tprof  =1
Nudge_Tcoef  =0.1667
Nudge_Qprof  =1
Nudge_Qcoef  =0.1667
Nudge_PSprof =0
Nudge_PScoef =0
Nudge_Beg_Year =2002
Nudge_Beg_Month=1
Nudge_Beg_Day  =1
Nudge_End_Year =2008
Nudge_End_Month=12
Nudge_End_Day  =31
NL
    printf "hist_nhtfrq = -24\nhist_mfilt  = 1\n" > user_nl_clm
    printf "reprosum_diffmax=1.0e-14\nreprosum_recompute=.true.\n" > user_nl_cpl
fi
[ "$fini" = default ] || echo "finidat = '$fini'" >> user_nl_clm
echo "use_init_interp = .true." >> user_nl_clm
./xmlchange RUN_STARTDATE=$start,START_TOD=0,STOP_OPTION=ndays,STOP_N=$ndays
./xmlchange REST_OPTION=never,DOUT_S=FALSE,JOB_PRIORITY=premium
./xmlchange JOB_WALLCLOCK_TIME=02:00:00 --subgroup case.run
./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
echo "== $name"
./xmlquery COMPSET,CAM_NML_USE_CASE,CAM_CONFIG_OPTS,RUN_STARTDATE,STOP_N,NTASKS_ATM,JOB_PRIORITY | grep -E '^\s+[A-Z_]+:'
grep -h -i -E '^\s*(finidat|use_init_interp|hist_nhtfrq)\s*=' CaseDocs/lnd_in
grep -h -i -E '^\s*(nudge_model|model_times_per_day|nhtfrq)\s*=' CaseDocs/atm_in
