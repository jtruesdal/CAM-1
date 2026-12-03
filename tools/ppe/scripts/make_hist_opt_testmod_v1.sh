#!/bin/bash
# make_hist_opt_testmod_v1.sh -- local (uncommitted) SCT testmod: the historical Manus testmod
# (scm_prep_ERAnudge_hist_manus) without CAM's -debug configure option, for an optimized SCT test
# (test name without _D).  Tells whether optimized 3-D and SCAM builds still replay exactly.
set -e
CAMROOT=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726
D=$CAMROOT/cime_config/testdefs/testmods_dirs/cam
T=$D/scm_prep_ERAnudge_hist_manus_opt
[ -d "$D/scm_prep_ERAnudge_hist_manus" ] || { echo "run make_hist_testmod_v1 first"; exit 1; }
[ -d "$T" ] && { echo "$T already exists"; exit 1; }
mkdir -p "$T"
echo "../scm_prep_ERAnudge_hist_manus" > "$T/include_user_mods"
cat > "$T/shell_commands" << 'EOC'
# optimized: drop CAM's -debug configure option set by the included testmods
./xmlchange CAM_CONFIG_OPTS="$(./xmlquery --value CAM_CONFIG_OPTS | sed -e 's/ *-debug//g')"
EOC
echo "== $T"; for f in "$T"/*; do echo "-- $(basename $f)"; cat "$f"; done
grep -h "debug\|CAM_CONFIG_OPTS" $D/scm_prep_ERAnudge_derecho/shell_commands $D/scm_prep/shell_commands 2>/dev/null | head -4
