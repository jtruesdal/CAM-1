#!/bin/bash
# ppe_nudgepath_v1.sh CASE... -- point existing cases at the moved ERA5 nudging data
# (/glade/campaign/cesm/stormspeed/ERA5_nudging_input_1h -> /glade/campaign/cesm/community/StormSPEED/
# ERA5_nudging_input_1h, same layout below), regenerate the namelists and check the first file exists.
set -e
CASES=/glade/campaign/cgd/amp/jet/cases
OLD=/glade/campaign/cesm/stormspeed/ERA5_nudging_input_1h/
NEW=/glade/campaign/cesm/community/StormSPEED/ERA5_nudging_input_1h/
for c in "$@"; do
    C=$c; [ -d "$C" ] || C=$CASES/$c
    [ -d "$C" ] || { echo "no case $c"; exit 1; }
    cd "$C"
    sed -i "s#$OLD#$NEW#" user_nl_cam
    ./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
    p=$(grep -h -i -E '^\s*nudge_path\s*=' CaseDocs/atm_in | sed -e "s/.*= *'//" -e "s/'.*//")
    d=$(./xmlquery --value RUN_STARTDATE)
    f=${p}ERA5_x_ne30np4_L32_rgC2_WO.$d-00000.nc
    echo "== $(basename $C): nudge_path = $p; first file $( [ -f $f ] && echo present || echo MISSING)"
done
