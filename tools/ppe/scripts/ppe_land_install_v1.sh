#!/bin/bash
# ppe_land_install_v1.sh -- install the E10 land products in the PPE data tree (PPE_DATA.md):
#   - L1's CLM restarts from 2001-11-01 to 2009-01-01 (the PPE period plus ~2 months of lead for the
#     aerosol spin-up), ~1 GB each, into FHIST_DARTC6.ne30_ne30_mg17/initial/clm/ERA5_L1/ (copied, not
#     moved; existing files are skipped), with a MANIFEST.md line each;
#   - the E10 analysis outputs (land_memory_v1.py, land_sites_v1.py) into analysis/E10/, with frozen copies
#     of the scripts and their MD5SUMS.
# Run in an environment with python3 + netCDF4 (e.g. conda activate scamppe).  Safe to rerun.
set -e
PPE=/glade/campaign/cgd/amp/jet/ppe
CFG=$PPE/FHIST_DARTC6.ne30_ne30_mg17
SRC=/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726/tools/ppe/scripts
L1=PPE.land.ERA5_20090101_228_01; L2=PPE.land.ERA5_20030101_096_01
RUN=/glade/derecho/scratch/jet/$L1/run
python3 -c "import netCDF4" 2>/dev/null || { echo "python3 has no netCDF4: activate the scamppe environment first"; exit 1; }
COMMIT=$(git -C "$SRC" rev-parse --short HEAD)
D=$CFG/initial/clm/ERA5_L1; A=$CFG/analysis/E10
mkdir -p $D $A/scripts
M=$CFG/MANIFEST.md
[ -f $M ] || printf '%s\n' "# FHIST_DARTC6.ne30_ne30_mg17 manifest" "" \
    "| Path | What | From (run ID, case) | Script | compassdev |" "|---|---|---|---|---|" > $M
n=0
for f in $RUN/$L1.clm2.r.2001-1[12]-01-00000.nc $RUN/$L1.clm2.r.200[2-8]-*-01-00000.nc $RUN/$L1.clm2.r.2009-01-01-00000.nc; do
    b=$(basename $f)
    [ -e $D/$b ] && continue
    cp -p $f $D/
    echo "| initial/clm/ERA5_L1/$b | CLM restart (finidat), ERA5-forced HIST CLM50 SP, clm5_0_cam6.0, ne30np4 | E10, $L1 | Betacast auto-script + ppe_land_adjust/streams/hist | $COMMIT |" >> $M
    n=$((n+1))
done
echo "== $n restarts copied; $(ls $D | wc -l) in $D ($(du -sh $D | cut -f1))"
for s in nl.landspinup.derecho.ppe ppe_land_adjust_v1.sh ppe_land_clone_v1.sh ppe_land_hist_v1.sh \
         ppe_land_streams_v1.py ppe_land_iotest_v1.sh ppe_land_testcase_v1.sh land_memory_v1.py land_sites_v1.py; do
    [ -e $A/scripts/$s ] || cp -p $SRC/$s $A/scripts/
done
(cd $A/scripts && md5sum $(ls | grep -v '^MD5SUMS$') > MD5SUMS)
[ -s $A/land_memory_v1.txt ] || python3 $SRC/land_memory_v1.py $L1 $L2 > $A/land_memory_v1.txt 2>/dev/null
[ -s $A/land_sites_v1.txt ] || python3 $SRC/land_sites_v1.py $L1 $L2 > $A/land_sites_v1.txt
echo "== analysis/E10: $(ls $A | tr '\n' ' ')"
echo "   $(grep -c '' $A/land_memory_v1.txt) + $(grep -c '' $A/land_sites_v1.txt) lines of results"
