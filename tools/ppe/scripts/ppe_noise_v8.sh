#!/bin/bash
# ppe_noise_v8.sh -- SCAM cases for the PPE (noise floor, controls, TOML bases), historical configuration
#
#   v8: paths and account from the environment, so anyone can use it (defaults: the original user's):
#         PPE_CAMROOT        CAM checkout to build from
#         PPE_CASES          where cases are created (and where member mode finds the base)
#         PPE_FORCING_CASES  where the forcing run's case is (its namelists are copied and compared)
#         PPE_FAST           DIN_LOC_ROOT (the fast input-data mirror)
#         PPE_PROJECT        account for the jobs
#       tape 3 (h2a): hourly means of the fields that observations measure (ARM, CERES, IMERG, VARANAL;
#       PPE_GUIDE.md 7.6). Output only: the run is unchanged.
#   v7: tape 2 (every step) also holds Nudge_T and Nudge_Q, so a base works with the TOML workflow
#       (ppe_sample/setup/run/analyze.py; set [analysis] tape = "h1i"). Same run otherwise (output only).
#   ppe_noise_v8.sh base   NAME FORCING FORCING_CASE START STOP_DAYS [--debug] [--pts LAT:LON]
#                          [--ncdata FILE] [--finidat FILE]
#   v6: --site ID picks the column of reference entry ID in a combined forcing file (its site_columns
#       attribute, from camiop_extract_v5.py): PTS_LAT/PTS_LON = that column's lat_d/lon_d; also for members.
#   v5: --pts picks the column of a multi-column forcing file (default: the file's first column);
#       --ncdata/--finidat start the member from another state than the forcing case's initial files,
#       e.g. mid-run: ncdata = the forcing run's global CAMIOP file of the start day, finidat = its CLM
#       restart of that date (read with the forcing case's interpolation settings).
#       SCAM base case from the standard compset HIST_CAM60%SCAMCAMFRC_..._SESP at ne30 (CAM's files
#       give -scam camfrc, one task, PTS_DOMAINFILE=mesh and the ne3 container), replaying FORCING (a
#       site file from camiop_extract) at that file's column.  Copied from FORCING_CASE (the 3-D run
#       that wrote the forcing) so the column reads the same inputs: ncdata, CLM finidat,
#       ext_frc_specifier, the ERA5 nudging settings, ROF/GLC coupling.  Fast input data, premium,
#       no archiving.  History: tape 1 daily means (PPE metrics), tape 2 every step (T, Q, TDIFF,
#       QDIFF).  After setup it compares the case's atm_in and lnd_in with FORCING_CASE's and prints
#       every difference other than the expected ones.  Optimized unless --debug.  Not built.
#   ppe_noise_v8.sh member BASE NAME PERTLIM [--pts LAT:LON | --site ID]
#       (--pts: the same member at another column of the forcing file: only PTS_LAT/PTS_LON change)
#       --keepexe clone of BASE with pertlim = PERTLIM (0 = unperturbed).
#
# Example: ppe_noise_v8.sh base PPE.nf.manus /glade/derecho/scratch/jet/ppe_camiop_sites/PPE.hist.2002-08-25.A.manus.camiop.nc PPE.hist.2002-08-25.A 2002-08-25 30
#          ppe_noise_v8.sh member PPE.nf.manus PPE.nf.manus.p01 1.0e-14
set -e
CAMROOT=${PPE_CAMROOT:-/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726}
CASES=${PPE_CASES:-/glade/campaign/cgd/amp/jet/cases}
FCASES=${PPE_FORCING_CASES:-/glade/campaign/cgd/amp/jet/cases}
FAST=${PPE_FAST:-/glade/campaign/cgd/amp/jet/inputdata_fast}
PROJECT=${PPE_PROJECT:-P93300042}
COMPSET=HIST_CAM60%SCAMCAMFRC_CLM50%SP_CICE%PRES_DOCN%DOM_SROF_SGLC_SWAV_SESP
mode=${1:?usage: ppe_noise_v8.sh base NAME FORCING FORCING_CASE START STOP_DAYS [--debug] | member BASE NAME PERTLIM}
shift

# one line per namelist variable (list values joined), sorted; expected differences left out
norm() {
    awk '/^[[:space:]]*!/{next} /^[[:space:]]*&/{next} /^[[:space:]]*\//{next} /=/{if (l!="") print l; l=$0; next} {l=l" "$0} END{if (l!="") print l}' "$1" |
    sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*=[[:space:]]*/ = /' -e 's/[[:space:]][[:space:]]*/ /g' |
    grep -v -i -E "^(${2}) " | sort
}
# PTS_LAT:PTS_LON of reference entry ID in a combined forcing file
site_pts() {
    python3 -c "
import sys
from netCDF4 import Dataset
d = Dataset('$1'); sc = getattr(d, 'site_columns', '')
m = [e.split(':') for e in sc.split(';') if e.split(':')[0] == '$2']
if not m: sys.exit('ID $2 not in site_columns of $1')
k = int(m[0][2]); v = 'lat_d' if 'lat_d' in d.variables else 'lat'; w = 'lon_d' if 'lon_d' in d.variables else 'lon'
print(repr(float(d[v][k])) + ':' + repr(float(d[w][k])))"
}
# a namelist variable's entry (all its lines) from a namelist file
entry() {
    awk -v n="$2" 'tolower($0) ~ "^[[:space:]]*"n"[[:space:]]*=" {p=1; print; next} p && /^[[:space:]]*[a-z_0-9]+[[:space:]]*=/{p=0} p && /^[[:space:]]*\//{p=0} p{print}' "$1"
}
show() {
    echo "== $(basename $PWD)"
    ./xmlquery COMPSET,CAM_CONFIG_OPTS,CAM_NML_USE_CASE,DEBUG,RUN_STARTDATE,STOP_N,PTS_LAT,PTS_LON,PTS_DOMAINFILE,NTASKS_ATM,JOB_PRIORITY \
        --subgroup case.run 2>/dev/null | grep -E '^\s+[A-Z_]+:' || true
    grep -h -i -E '^\s*(iopfile|pertlim|nudge_model|scm_use_3dfrc|scm_relaxation|ncdata)\s*=' CaseDocs/atm_in
    grep -h -i -E '^\s*(finidat|use_init_interp|init_interp_method)\s*=' CaseDocs/lnd_in
}

if [ "$mode" = base ]; then
    name=${1:?NAME}; forcing=${2:?FORCING}; fcase=${3:?FORCING_CASE}; start=${4:?START}; ndays=${5:?STOP_DAYS}; debug=FALSE
    shift 5; pts=""; nc=""; fini=""
    while [ $# -gt 0 ]; do
        case "$1" in
            --debug) debug=TRUE; shift ;;
            --pts) pts=$2; shift 2 ;;
            --site) pts=$(site_pts "$forcing" "$2") || exit 1; shift 2 ;;
            --ncdata) nc=$2; shift 2 ;;
            --finidat) fini=$2; shift 2 ;;
            *) echo "unknown option $1"; exit 1 ;;
        esac
    done
    for f in $nc $fini; do [ -f "$f" ] || { echo "no file $f"; exit 1; }; done
    F=$FCASES/$fcase
    [ -f "$forcing" ] || { echo "no forcing file $forcing"; exit 1; }
    [ -f "$F/CaseDocs/atm_in" ] || { echo "no forcing case namelist $F/CaseDocs/atm_in"; exit 1; }
    read plat plon < <(python3 -c "
from netCDF4 import Dataset
d = Dataset('$forcing')
v = 'lat_d' if 'lat_d' in d.variables else 'lat'
w = 'lon_d' if 'lon_d' in d.variables else 'lon'
print(repr(float(d[v][:].ravel()[0])), repr(float(d[w][:].ravel()[0])))")
    [ -n "$pts" ] && { plat=${pts%%:*}; plon=${pts#*:}; }
    C=$CASES/$name
    [ -d "$C" ] && { echo "$C already exists"; exit 1; }
    "$CAMROOT/cime/scripts/create_newcase" --case "$C" --compset $COMPSET \
        --res ne30_ne30_mg17 --project $PROJECT --run-unsupported \
        > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
    cd "$C"
    ./xmlchange DEBUG=$debug,DIN_LOC_ROOT=$FAST
    ./xmlchange ROF_NCPL=$(cd $F && ./xmlquery --value ROF_NCPL),GLC_NCPL=$(cd $F && ./xmlquery --value GLC_NCPL)
    ./xmlchange PTS_LAT=$plat,PTS_LON=$plon
    ./xmlchange RUN_STARTDATE=$start,START_TOD=0,STOP_OPTION=ndays,STOP_N=$ndays
    ./xmlchange REST_OPTION=never,DOUT_S=FALSE,JOB_PRIORITY=premium
    ./xmlchange JOB_WALLCLOCK_TIME=02:00:00 --subgroup case.run
    {
    echo "! PPE SCAM case (ppe_noise_v8.sh), replaying $fcase"
    echo "iopfile              = '$forcing'"
    echo "scm_cambfb_mode      = .true."
    echo "scm_use_obs_uv       = .true."
    echo "scm_relaxation       = .false."
    echo "scm_use_3dfrc        = .true."
    echo "scale_dry_air_mass   = 0.0D0"
    echo "pertlim              = 0.0"
    echo "! inputs of the forcing case"
    if [ -n "$nc" ]; then echo "ncdata = '$nc'"; else entry "$F/CaseDocs/atm_in" ncdata; fi
    entry "$F/CaseDocs/atm_in" ext_frc_specifier
    echo "! tape 1: daily means of the PPE metrics and the state; tape 2: every step;"
    echo "! tape 3: hourly means of what observations measure (PPE_GUIDE.md 7.6)"
    echo "NDENS    = 1,1,1"
    echo "MFILT    = 1000,10000,744"
    echo "nhtfrq   = -24,1,-1"
    echo "fincl1   = 'Nudge_U','Nudge_V','Nudge_T','Nudge_Q','T','Q','U','V','CLOUD','PRECT','CLDTOT','LHFLX','SHFLX','FLNT','FSNT'"
    echo "fincl2   = 'T','Q','TDIFF','QDIFF','Nudge_T','Nudge_Q'"
    obs="'PRECT','PRECC','PRECL','TMQ','TGCLDLWP','TGCLDIWP','CLDTOT','CLDLOW','CLDMED','CLDHGH'"
    obs="$obs,'CLOUD','CLDLIQ','CLDICE','RELHUM','T','Q'"
    obs="$obs,'FSDS','FLDS','FSNS','FLNS','FSDSC','FLDSC','FSUTOA','FLUT','FSNT','FLNT','FSNTC','FLUTC','SWCF','LWCF'"
    obs="$obs,'LHFLX','SHFLX','TS','TREFHT','QREFHT','PS','PTTEND','PTEQ','QRL','QRS','Nudge_T','Nudge_Q'"
    echo "fincl3   = $obs"
    echo "! ERA5 nudging, as in the forcing case"
    grep -i -E '^\s*(nudge_|model_times_per_day)' "$F/user_nl_cam"
    } > user_nl_cam
    # the land initial state: the forcing case's file, read the same way (CLM interpolates an initial
    # file from another grid; setting finidat by hand would otherwise turn that off)
    { if [ -n "$fini" ]; then echo "finidat = '$fini'"; else entry "$F/CaseDocs/lnd_in" finidat; fi
      entry "$F/CaseDocs/lnd_in" use_init_interp
      entry "$F/CaseDocs/lnd_in" init_interp_method
      printf "hist_nhtfrq = -24\nhist_mfilt  = 1000\n"; } > user_nl_clm
    ./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
    ./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
    show
    skip='scm_[a-z_0-9]*|iopfile|inithist[a-z_]*|mfilt|nhtfrq|ndens|fincl[0-9a-z_]*|write_nstep0|scale_dry_air_mass|pertlim|se_[a-z_0-9]*|interpolate_[a-z_]*|cam_physics_mesh|bnd_topo|ncdata|history_[a-z_]*|avgflag_pertape'
    echo "== atm_in differences from $fcase other than the expected ones (< $fcase, > $name):"
    diff <(norm "$F/CaseDocs/atm_in" "$skip") <(norm CaseDocs/atm_in "$skip") || true
    echo "== lnd_in differences (< $fcase, > $name):"
    lskip='hist_[a-z_]*'; [ -n "$fini" ] && lskip='hist_[a-z_]*|finidat'
    diff <(norm "$F/CaseDocs/lnd_in" "$lskip") <(norm CaseDocs/lnd_in "$lskip") || true
elif [ "$mode" = member ]; then
    base=${1:?BASE}; name=${2:?NAME}; pert=${3:?PERTLIM}; pts=""
    [ "$4" = --pts ] && pts=${5:?LAT:LON}
    if [ "$4" = --site ]; then
        f=$(sed -n "s/^ *iopfile *= *'\(.*\)'.*/\1/p" "$CASES/$base/user_nl_cam")
        pts=$(site_pts "$f" "${5:?ID}") || exit 1
    fi
    C=$CASES/$name
    [ -d "$C" ] && { echo "$C already exists"; exit 1; }
    "$CAMROOT/cime/scripts/create_clone" --case "$C" --clone "$CASES/$base" --keepexe \
        --project $PROJECT > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
    cd "$C"
    sed -i "s/^pertlim *=.*/pertlim              = $pert/" user_nl_cam
    [ -n "$pts" ] && ./xmlchange PTS_LAT=${pts%%:*},PTS_LON=${pts#*:}
    ./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
    ./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
    show
else
    echo "mode must be base or member"; exit 1
fi
