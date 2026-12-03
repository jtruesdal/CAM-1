#!/bin/bash
# camiop_nml_diff_v1.sh -- what does -camiop change in CAM's namelist?  Creates (once) a reference
# FHIST_DARTC6 ne30 case WITHOUT -camiop (not built), previews its namelists, and compares its atm_in
# with the PPE forcing segment's (which has -camiop), ignoring the settings the segment sets on
# purpose (CAMIOP output, nudging, history) and the input-data root.
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
CASES=/glade/campaign/cgd/amp/jet/cases
REF=$CASES/PPE.ref.fhist.nocamiop
SEG=$CASES/PPE.hist.2002-08-25.A
if [ ! -d "$REF" ]; then
    "$CAMROOT/cime/scripts/create_newcase" --case "$REF" --compset FHIST_DARTC6 --res ne30_ne30_mg17 \
        --project P93300042 --run-unsupported > "$REF.create.log" 2>&1 || { tail -20 "$REF.create.log"; exit 1; }
    cd "$REF"
    ./xmlchange RUN_STARTDATE=2002-08-25,DIN_LOC_ROOT=/glade/campaign/cgd/amp/jet/inputdata_fast > /dev/null
    ./case.setup > setup.log 2>&1 || { tail -20 setup.log; exit 1; }
    ./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
fi
norm() {
    # one line per variable (continuation lines of list values joined), sorted
    awk '/^ *&/{next} /^ *\//{next} /=/{if (l!="") print l; l=$0; next} {l=l" "$0} END{if (l!="") print l}' "$1" |
    sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*=[[:space:]]*/ = /' -e 's/[[:space:]][[:space:]]*/ /g' |
    grep -v -i -E '^(inithist|nudge_|model_times|mfilt|nhtfrq|ndens|fincl|write_nstep0|scale_dry)' | sort
}
echo "== atm_in differences: < without -camiop (normal FHIST)    > with -camiop (PPE segment)"
diff <(norm "$REF/CaseDocs/atm_in") <(norm "$SEG/CaseDocs/atm_in") || true
