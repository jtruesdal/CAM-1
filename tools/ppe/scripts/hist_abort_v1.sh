#!/bin/bash
# hist_abort_v1.sh -- small ne3 cases to find what makes a 3-D CAMIOP run abort at its first history
# write ("NetCDF: Index exceeds dimension bound") when tape 1 holds num_a1..num_a4.
#
#   hist_abort_v1.sh base NAME [--no-camiop]
#       ne3 F2000climo_SROF, debug, -camiop (unless --no-camiop), 2 days, 36 tasks (ne3 has 54 elements), develop queue,
#       the PPE segment's history settings (variant a): inithist CAMIOP + inithist_all,
#       write_nstep0, tape 1 daily means mfilt 1 with fincl1 num_a1..4, tape 2 every step.
#       Not built.
#   hist_abort_v1.sh variant BASE NAME KEY      (--keepexe clone of BASE, one change)
#       b  write_nstep0 = .false.
#       c  MFILT = 30,48 (several daily samples per file)
#       d  inithist_all = .false.
#       e  fincl1 = 'num_a1' only
# Then for each case: ./case.submit; afterwards hist_abort_v1.sh check NAME...
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
CASES=/glade/campaign/cgd/amp/jet/cases
PROJECT=P93300042
mode=${1:?usage: hist_abort_v1.sh base NAME [--no-camiop] | variant BASE NAME KEY | check NAME...}
shift

show() {
    echo "== $(basename $PWD): queue $(./xmlquery --value JOB_QUEUE --subgroup case.run), $(./xmlquery --value TOTALPES) tasks"
    grep -h -i -E '^\s*(inithist|inithist_all|write_nstep0|mfilt|nhtfrq|fincl1)\s*=' CaseDocs/atm_in
}

case "$mode" in
base)
    name=${1:?NAME}; camiop=yes; [ "$2" = --no-camiop ] && camiop=no
    C=$CASES/$name
    [ -d "$C" ] && { echo "$C already exists"; exit 1; }
    "$CAMROOT/cime/scripts/create_newcase" --case "$C" --compset F2000climo_SROF \
        --res ne3_ne3_mg37 --project $PROJECT --run-unsupported \
        > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
    cd "$C"
    [ $camiop = yes ] && ./xmlchange --append CAM_CONFIG_OPTS="-camiop"
    ncpl=$(./xmlquery --value ATM_NCPL)
    ./xmlchange DEBUG=TRUE,ROF_NCPL=$ncpl,GLC_NCPL=$ncpl,CAM_NML_USE_CASE=UNSET
    ./xmlchange NTASKS=36,NTHRDS=1,ROOTPE=0
    ./xmlchange STOP_OPTION=ndays,STOP_N=2,REST_OPTION=never,DOUT_S=FALSE
    ./xmlchange JOB_QUEUE=develop,JOB_WALLCLOCK_TIME=00:30:00 --subgroup case.run
    if [ $camiop = yes ]; then
        printf "inithist             = 'CAMIOP'\ninithist_all         = .true.\nscale_dry_air_mass   = 0.0D0\n" > user_nl_cam
    else
        : > user_nl_cam
    fi
    cat >> user_nl_cam << NL
write_nstep0         = .true.
NDENS    = 1,1
MFILT    = 1,48
nhtfrq   = -24,1
fincl1   = 'num_a1','num_a2','num_a3','num_a4'
NL
    ./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
    ./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
    show ;;
variant)
    base=${1:?BASE}; name=${2:?NAME}; key=${3:?KEY}
    C=$CASES/$name
    [ -d "$C" ] && { echo "$C already exists"; exit 1; }
    "$CAMROOT/cime/scripts/create_clone" --case "$C" --clone "$CASES/$base" --keepexe \
        --project $PROJECT > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
    cd "$C"
    case "$key" in
        b) sed -i 's/^write_nstep0 .*/write_nstep0         = .false./' user_nl_cam ;;
        c) sed -i 's/^MFILT .*/MFILT    = 30,48/' user_nl_cam ;;
        d) sed -i 's/^inithist_all .*/inithist_all         = .false./' user_nl_cam ;;
        e) sed -i "s/^fincl1 .*/fincl1   = 'num_a1'/" user_nl_cam ;;
        *) echo "unknown variant $key"; exit 1 ;;
    esac
    ./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
    ./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
    show ;;
check)
    for name in "$@"; do
        r=/glade/derecho/scratch/jet/$name/run
        st=$(grep -h 'case.run' $CASES/$name/CaseStatus 2>/dev/null | tail -1 | awk '{print $3, $4}')
        log=$(ls -t $r/cesm.log.* 2>/dev/null | head -1)
        err=""
        [ -n "$log" ] && err=$(zgrep -h -m1 -o 'Abort with message.*' "$log" | cut -c1-90)
        nh=$(ls $r/$name.cam.h0*.nc 2>/dev/null | wc -l)
        printf '%-28s %-18s h0 files: %-3s %s\n' "$name" "$st" "$nh" "$err"
    done ;;
*) echo "mode must be base, variant or check"; exit 1 ;;
esac
