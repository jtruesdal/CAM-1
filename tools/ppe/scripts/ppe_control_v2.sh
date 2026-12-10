#!/bin/bash
# ppe_control_v2.sh PREFIX FORCING FORCING_CASE START MONTHS ID [ID ...]
#
# One SCAM control run per reference column ID: from START (the forcing run's start, so the replay
# is exact) for MONTHS months in one job, with a restart on the 1st of every month. Members branch
# from these restarts (SCAM restarts are bit-for-bit). Cases are PREFIX.<ID, 3 digits>.
#
# v2: cases from ppe_noise_v7.sh (Nudge_T/Nudge_Q every step on tape 2), so a control can also serve as
# the base of a TOML ensemble.
#
# The first ID's case is the base (ppe_noise_v7.sh base, --site ID); build it through qcmd. The
# others are keepexe clones of it (ppe_noise_v7.sh member, pertlim 0, --site ID).
#
#   ppe_control_v2.sh PPE.ctl2002 /glade/.../PPE.prod.2002.ref2002.camiop.nc PPE.prod.2002 2002-01-01 12 4 1 6
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
CASES=/glade/campaign/cgd/amp/jet/cases
prefix=${1:?PREFIX}; forcing=${2:?FORCING}; fcase=${3:?FORCING_CASE}; start=${4:?START}
months=${5:?MONTHS}; shift 5
[ $# -gt 0 ] || { echo "ppe_control_v2.sh: no IDs" >&2; exit 1; }

name() { printf '%s.%03d' "$prefix" "$1"; }
base=$(name "$1")
bash "$HERE/ppe_noise_v7.sh" base "$base" "$forcing" "$fcase" "$start" 1 --site "$1"
cd "$CASES/$base"
wall=$(printf '%02d:00:00' $(( (months * 20 + 59) / 60 + 1 )))
./xmlchange STOP_OPTION=nmonths,STOP_N="$months",REST_OPTION=nmonths,REST_N=1,RESUBMIT=0
./xmlchange JOB_WALLCLOCK_TIME="$wall" --subgroup case.run
shift
for id in "$@"; do
    bash "$HERE/ppe_noise_v7.sh" member "$base" "$(name "$id")" 0.0 --site "$id"
done
echo "== controls: $base (build it) $(for id in "$@"; do printf '%s ' "$(name "$id")"; done)"
echo "== each: STOP_N=$months months, monthly restarts, wallclock $wall"
