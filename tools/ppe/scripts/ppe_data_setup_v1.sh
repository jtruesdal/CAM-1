#!/bin/bash
# ppe_data_setup_v1.sh -- create the PPE data tree (PPE_DATA.md) on Derecho and install what exists so far:
# the E05 site forcing files, and frozen copies of the scripts behind each experiment's results
# (analysis/<ID>/scripts, from tools/ppe/scripts in the compassdev checkout).  Safe to rerun: existing files
# are not overwritten.
set -e
PPE=/glade/campaign/cgd/amp/jet/ppe
CFG=$PPE/FHIST_DARTC6.ne30_ne30_mg17
SRC=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726/tools/ppe/scripts
SITES=/glade/derecho/scratch/jet/ppe_camiop_sites
[ -d "$SRC" ] || { echo "no $SRC (apply the tools/ppe patch first)"; exit 1; }
COMMIT=$(git -C "$SRC" rev-parse --short HEAD)
mkdir -p $CFG/initial/clm/ERA5_L1 $CFG/initial/cam $CFG/initial/restarts \
         $CFG/camiop/sites $CFG/camiop/columns $CFG/nudging $CFG/analysis $PPE/land_spinup
[ -e $PPE/inputdata_fast ] || ln -s /glade/campaign/cgd/amp/jet/inputdata_fast $PPE/inputdata_fast
[ -f $PPE/README.md ] || printf '%s\n' "# SCAM PPE data" "" \
    "Layout, rules and provenance: tools/ppe/PPE_DATA.md and PPE_RUNS.md on the compassdev branch of" \
    "jtruesdal/CAM-1. Each configuration directory has a MANIFEST.md." > $PPE/README.md
M=$CFG/MANIFEST.md
[ -f $M ] || printf '%s\n' "# FHIST_DARTC6.ne30_ne30_mg17 manifest" "" \
    "| Path | What | From (run ID, case) | Script | compassdev |" "|---|---|---|---|---|" > $M
# E05: site forcing files (fixed time dimension)
D=$CFG/camiop/sites/2002-08-25_2002-10-01
mkdir -p $D
for f in $SITES/PPE.hist.2002-08-25.A.*.camiop.nc; do
    b=$(basename $f)
    [ -e $D/$b ] && continue
    ncdump -h $f | grep -q "time = UNLIMITED" && { echo "STOP: $b still has an UNLIMITED time dimension"; exit 1; }
    cp -p $f $D/
    echo "| camiop/sites/2002-08-25_2002-10-01/$b | single-column CAMIOP forcing, 1777 steps | E05, PPE.hist.2002-08-25.A | camiop_extract_v2.py + nccopy -u | $COMMIT |" >> $M
done
# frozen script copies per experiment
copy() { id=$1; shift; mkdir -p $CFG/analysis/$id/scripts
         for s in "$@"; do [ -e $CFG/analysis/$id/scripts/$s ] || cp -p $SRC/$s $CFG/analysis/$id/scripts/; done
         (cd $CFG/analysis/$id/scripts && md5sum $(ls | grep -v "^MD5SUMS$") > MD5SUMS); }
copy E02 hist_abort_v1.sh
copy E03 camiop_nml_diff_v1.sh
copy E04 ppe_segment_v5.sh fix_camiop_h2o_v1.sh fastroot_hist_v1.sh fast_install_cdf5_v1.sh spinup_compare_v2.py
copy E05 camiop_extract_v2.py camiop_extract_v3.py
copy E06 ppe_noise_v4.sh scam_diffs_v3.py atmlog_diff_v2.sh
copy E07 nf_trial_v1.sh scam_diffs_v3.py
copy E08 make_hist_testmod_v1.sh make_hist_opt_testmod_v1.sh
copy E09 ppe_noise_v4.sh scam_diffs_v3.py noise_floor_v1.py
copy E10 nl.landspinup.derecho.ppe ppe_land_adjust_v1.sh
echo "== $PPE (compassdev $COMMIT)"
find $PPE -maxdepth 3 -type d | sed "s#$PPE#  ppe#" | sort
echo "== $(ls $D | wc -l) site files; $(grep -c '^| camiop' $M) manifest entries"
