#!/bin/bash
# fix_camiop_h2o_v1.sh CASE...  -- give -camiop cases the normal FHIST run's external forcings.
# CAM's camiop="1" namelist defaults replace the transient H2O-from-CH4-oxidation forcing with a
# year-2000 climatology file, which a historical run (ext_frc_type INTERP_MISSING_MONTHS) cannot use
# beyond 2000.  This copies ext_frc_specifier from the reference case without -camiop
# (PPE.ref.fhist.nocamiop, made by camiop_nml_diff_v1) into each CASE's user_nl_cam, regenerates
# the namelists, and checks every file it names exists in the case's input root.
set -e
CASES=/glade/campaign/cgd/amp/jet/cases
REF=$CASES/PPE.ref.fhist.nocamiop/CaseDocs/atm_in
[ -f "$REF" ] || { echo "no reference namelist $REF (run camiop_nml_diff_v1 first)"; exit 1; }
# the ext_frc_specifier entry (it spans several lines, up to the next "name =" line)
spec=$(awk '/^[[:space:]]*ext_frc_specifier[[:space:]]*=/{p=1; print; next} p && /^[[:space:]]*[a-z_0-9]+[[:space:]]*=/{p=0} p && /^[[:space:]]*\//{p=0} p{print}' "$REF")
[ -n "$spec" ] || { echo "no ext_frc_specifier in $REF"; exit 1; }
for name in "$@"; do
    C=$CASES/$name
    [ -d "$C" ] || { echo "no case $C"; exit 1; }
    cd "$C"
    if grep -q "^ *ext_frc_specifier" user_nl_cam; then
        echo "== $name: user_nl_cam already sets ext_frc_specifier, left as is"
    else
        printf '\n! external forcings of the normal (no -camiop) FHIST run: -camiop defaults would\n! give a 2000-climatology H2O forcing that a historical run cannot read past 2000\n%s\n' "$spec" >> user_nl_cam
        echo "== $name: ext_frc_specifier added to user_nl_cam"
    fi
    ./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
    grep -h -o "H2O -> [^']*" CaseDocs/atm_in
    for f in $(grep -o "'[A-Za-z0-9_]* -> [^']*'" CaseDocs/atm_in | sed -e "s/'//g" -e 's/.* -> //'); do
        [ -e "$f" ] || echo "   MISSING: $f"
    done
done
