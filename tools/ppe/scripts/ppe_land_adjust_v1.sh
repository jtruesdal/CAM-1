#!/bin/bash
# ppe_land_adjust_v1.sh CASE [REFCASE] -- adjust a Betacast land spin-up case (built with BUILD_ONLY)
# to the CLM of our F configuration, then compare its lnd_in with the F case's.
#   - LND_TUNING_MODE as in the F case (clm5_0_cam6.0)
#   - historical land use kept (remove Betacast's flanduse_timeseries='' lines)
#   - use_init_interp = .true. (the initial file is on 0.9x1.25)
#   - a restart every month (REST_OPTION=nmonths, REST_N=1)
# REFCASE (default PPE.hist.2002-08-25.A) is the F case whose lnd_in it must match.
set -e
CASES=/glade/campaign/cgd/amp/jet/cases
C=${1:?usage: ppe_land_adjust_v1.sh CASE [REFCASE]}; R=${2:-PPE.hist.2002-08-25.A}
[ -d "$C" ] || C=$CASES/$C
[ -d "$C" ] || { echo "no case $1"; exit 1; }
cd "$C"
tune=$(cd $CASES/$R && ./xmlquery --value LND_TUNING_MODE)
./xmlchange LND_TUNING_MODE=$tune,REST_OPTION=nmonths,REST_N=1
sed -i "/^ *flanduse_timeseries *= *'' *$/d" user_nl_clm
grep -q "^ *use_init_interp" user_nl_clm || echo "use_init_interp = .true." >> user_nl_clm
./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
echo "== $(basename $C)"
./xmlquery COMPSET,LND_TUNING_MODE,RUN_STARTDATE,STOP_OPTION,STOP_N,REST_OPTION,REST_N,DATM_YR_START,DATM_YR_END | grep -E '^\s+[A-Z_]+:' || true
echo "-- user_nl_clm:"; grep -v '^ *!' user_nl_clm | grep -v '^ *$'
norm() {
    awk '/^[[:space:]]*[!&\/]/{next} /=/{if (l!="") print l; l=$0; next} {l=l" "$0} END{if (l!="") print l}' "$1" |
    sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*=[[:space:]]*/ = /' -e 's/[[:space:]][[:space:]]*/ /g' \
        -e 's#/glade/campaign/cgd/amp/jet/inputdata_fast#DIN#g' -e 's#/glade/campaign/cesm/cesmdata/inputdata#DIN#g' |
    grep -v -i -E '^(hist_[a-z_]*|finidat|use_init_interp|init_interp_[a-z_]*|start_ymd) ' | sort
}
echo "== lnd_in differences from $R other than finidat, interpolation, history and dates (< $R, > this case):"
diff <(norm $CASES/$R/CaseDocs/lnd_in) <(norm CaseDocs/lnd_in) || true
