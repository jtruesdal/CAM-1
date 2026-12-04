#!/bin/bash
# ppe_segment_v7.sh NAME START STOP_DAYS [--compset C] [--keepexe-from CASE] [--debug]
#                   [--finidat FILE] [--rest-days N]
# v7: ERA5 nudging data at their new location; nudging through 2008-12-31 (the data end there).
# v6: --finidat FILE starts the land from FILE (with use_init_interp), e.g. a Betacast/ERA5 state;
#     --rest-days N writes restarts every N days (SCAM members starting mid-run need the state at their
#     start: CAM's from the CAMIOP file, CLM's from these restarts); the normal FHIST ext_frc_specifier
#     is added automatically (fix_camiop_h2o_v1.sh, next to this script).
#
# Create one 3-D CAMIOP forcing segment for the SCAM PPE (no build, no submit):
#   FHIST_DARTC6 (historical CAM6: observed SST/sea ice, transient forcings; stub river) at
#   ne30_ne30_mg17 with CAM's standard namelist use case (hist_cam6), ERA5 nudging, -camiop
#   (global CAMIOP every step),
#   optimized unless --debug, default initial files (ncdata/finidat), fast input-data mirror,
#   premium priority.
# History: tape 1 = daily means (CAM default fields) for the spin-up
#   comparison; tape 2 = CAMIOP every step, one file per model day (h1i); CLM daily means.
# START is YYYY-MM-DD; the segment runs STOP_DAYS days.  With --keepexe-from, the case is a
#   create_clone --keepexe of an existing segment (same executable, new dates).
# Example: ppe_segment_v7.sh PPE.seg.A 2002-08-25 37
#          ppe_segment_v7.sh PPE.seg.B 2002-09-01 30 --keepexe-from PPE.seg.A
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
CASES=/glade/campaign/cgd/amp/jet/cases
FAST=/glade/campaign/cgd/amp/jet/inputdata_fast
PROJECT=P93300042
name=${1:?usage: ppe_segment_v7.sh NAME START STOP_DAYS [--compset C] [--keepexe-from CASE] [--debug]}
start=${2:?START (YYYY-MM-DD)}; ndays=${3:?STOP_DAYS}; shift 3
base=""; debug=FALSE; compset=FHIST_DARTC6; fini=""; rdays=""
while [ $# -gt 0 ]; do
    case "$1" in
        --compset) compset=$2; shift 2 ;;
        --keepexe-from) base=$2; shift 2 ;;
        --debug) debug=TRUE; shift ;;
        --finidat) fini=$2; shift 2 ;;
        --rest-days) rdays=$2; shift 2 ;;
        *) echo "unknown option $1"; exit 1 ;;
    esac
done
C=$CASES/$name
[ -d "$C" ] && { echo "$C already exists"; exit 1; }
[ -z "$fini" ] || [ -f "$fini" ] || { echo "no file $fini"; exit 1; }
HERE=$(cd "$(dirname "$0")" && pwd)

if [ -n "$base" ]; then
    "$CAMROOT/cime/scripts/create_clone" --case "$C" --clone "$CASES/$base" --keepexe \
        --project $PROJECT > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
    cd "$C"
else
    "$CAMROOT/cime/scripts/create_newcase" --case "$C" --compset $compset \
        --res ne30_ne30_mg17 --project $PROJECT --run-unsupported \
        > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
    cd "$C"
    ./xmlchange --append CAM_CONFIG_OPTS="-camiop"
    ./xmlchange DEBUG=$debug
    ncpl=$(./xmlquery --value ATM_NCPL)
    ./xmlchange ROF_NCPL=$ncpl,GLC_NCPL=$ncpl,BFBFLAG=TRUE
    ./xmlchange DIN_LOC_ROOT=$FAST
    cat > user_nl_cam << NL
! PPE CAMIOP forcing segment (ppe_segment_v7.sh)
inithist             = 'CAMIOP'
inithist_all         = .true.
scale_dry_air_mass   = 0.0D0
write_nstep0         = .true.
! tape 1: daily means (default fields) for the spin-up comparison; tape 2: CAMIOP every step,
! one file per day.  No num_a* on any tape: their history write aborts this 3-D run
! ("NetCDF: Index exceeds dimension bound"), as seen before with fincl3.
NDENS    = 1,1
MFILT    = 1,48
nhtfrq   = -24,1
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

if [ -n "$fini" ]; then
    sed -i -e '/^ *finidat *=/d' -e '/^ *use_init_interp *=/d' user_nl_clm
    printf "finidat = '%s'\nuse_init_interp = .true.\n" "$fini" >> user_nl_clm
fi
./xmlchange RUN_STARTDATE=$start,START_TOD=0,STOP_OPTION=ndays,STOP_N=$ndays
./xmlchange REST_OPTION=never,DOUT_S=FALSE,JOB_PRIORITY=premium
[ -n "$rdays" ] && ./xmlchange REST_OPTION=ndays,REST_N=$rdays
./xmlchange JOB_WALLCLOCK_TIME=06:00:00 --subgroup case.run
./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
[ -z "$base" ] && bash "$HERE/fix_camiop_h2o_v1.sh" "$name" | sed 's/^/   /'
cd "$C"

echo "== $name"
./xmlquery COMPSET,CAM_NML_USE_CASE,CAM_CONFIG_OPTS,DEBUG,RUN_STARTDATE,STOP_OPTION,STOP_N,REST_OPTION,REST_N,DIN_LOC_ROOT,NTASKS_ATM,DOUT_S | grep -E '^\s+[A-Z_]+:'
grep -h -i -E '^\s*(inithist|ncdata|nhtfrq|mfilt|nudge_model|flbc_type|scenario_ghg|tracer_cnst_type|tracer_cnst_file|prescribed_strataero_type)\s*=' CaseDocs/atm_in
grep -h -i -E '^\s*(srf_emis_specifier|ext_frc_specifier)' CaseDocs/atm_in | head -2
echo "   DOCN SST: $(grep -h -i -o '[^/<> ]*sst[^/<> ]*\.nc' CaseDocs/docn.streams.xml 2>/dev/null | sort -u | head -2 | tr '\n' ' ')"
grep -h -i -E '^\s*(finidat|use_init_interp|hist_nhtfrq)\s*=' CaseDocs/lnd_in
