#!/bin/bash
# nf_trial_v1.sh BASE NAME IOPFILE BFBFLAG DAYS -- a --keepexe clone of a noise-floor SCAM case with a
# different forcing file and BFBFLAG, for short replay-fidelity trials; set up and submitted.
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
CASES=/glade/campaign/cgd/amp/jet/cases
base=${1:?BASE}; name=${2:?NAME}; iop=${3:?IOPFILE}; bfb=${4:?BFBFLAG}; ndays=${5:?DAYS}
[ -f "$iop" ] || { echo "no file $iop"; exit 1; }
C=$CASES/$name
[ -d "$C" ] && { echo "$C already exists"; exit 1; }
"$CAMROOT/cime/scripts/create_clone" --case "$C" --clone "$CASES/$base" --keepexe --project P93300042 \
    > "$C.create.log" 2>&1 || { tail -20 "$C.create.log"; exit 1; }
cd "$C"
sed -i "s#^iopfile *=.*#iopfile              = '$iop'#" user_nl_cam
./xmlchange BFBFLAG=$bfb,STOP_N=$ndays
./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
echo "== $name: $(./xmlquery --value BFBFLAG) BFBFLAG, $(./xmlquery --value STOP_N) days"
grep -h -i "^ *iopfile" CaseDocs/atm_in
./case.submit 2>&1 | tail -n 1
