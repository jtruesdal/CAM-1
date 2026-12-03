#!/bin/bash
# make_hist_testmod_v1.sh -- local (uncommitted) SCT testmod for the historical configuration at Manus:
# cam/scm_prep_ERAnudge_hist_manus = the Manus ERA5-nudging testmod, with the hist_cam6 use case
# instead of UNSET, and the normal FHIST ext_frc_specifier (the -camiop namelist defaults would give a
# 2000-climatology H2O forcing that a historical run cannot read past 2000).  The ext_frc_specifier is
# taken from the reference case without -camiop (PPE.ref.fhist.nocamiop).
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
REF=/glade/campaign/cgd/amp/jet/cases/PPE.ref.fhist.nocamiop/CaseDocs/atm_in
T=$CAMROOT/cime_config/testdefs/testmods_dirs/cam/scm_prep_ERAnudge_hist_manus
[ -f "$REF" ] || { echo "no reference namelist $REF"; exit 1; }
[ -d "$T" ] && { echo "$T already exists"; exit 1; }
mkdir -p "$T"
echo "../scm_prep_ERAnudge_derecho_mesh_manus" > "$T/include_user_mods"
cat > "$T/shell_commands" << 'EOC'
# historical configuration (the included testmods set UNSET)
./xmlchange CAM_NML_USE_CASE=hist_cam6
EOC
{ echo "! external forcings of the normal (no -camiop) FHIST run"
  awk '/^[[:space:]]*ext_frc_specifier[[:space:]]*=/{p=1; print; next} p && /^[[:space:]]*[a-z_0-9]+[[:space:]]*=/{p=0} p && /^[[:space:]]*\//{p=0} p{print}' "$REF"
} > "$T/user_nl_cam"
echo "== $T"; for f in "$T"/*; do echo "-- $(basename $f)"; cat "$f"; done
