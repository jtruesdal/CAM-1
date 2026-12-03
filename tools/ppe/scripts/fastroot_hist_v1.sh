#!/bin/bash
# fastroot_hist_v1.sh -- extend the Derecho fast input-data mirror to the input files of the
# historical PPE forcing segment (PPE.hist.2002-08-25.A, FHIST_DARTC6, use case hist_cam6).
# Lists the files its atm_in reads (through the mirror), maps them back to the central input
# data, and runs mk_fastroot.sh on the list (converts only what is new).  Run through qcmd.
set -e
A=/glade/campaign/cgd/amp/jet/cases/PPE.hist.2002-08-25.A/CaseDocs/atm_in
L=$HOME/ss_tools/atm_files_hist.txt
FAST=/glade/campaign/cgd/amp/jet/inputdata_fast
CENTRAL=/glade/campaign/cesm/cesmdata/inputdata
sed "s/'/ /g" "$A" | grep -o "$FAST/[^ ]*\.nc" | sed "s#$FAST#$CENTRAL#" | sort -u > "$L"
echo "== $(wc -l < "$L") input files listed in $L"
PAR=4 bash $HOME/ss_tools/fastroot/mk_fastroot.sh "$L" "$CENTRAL" "$FAST" 2>&1 | tail -8
