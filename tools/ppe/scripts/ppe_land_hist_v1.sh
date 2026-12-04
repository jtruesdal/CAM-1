#!/bin/bash
# ppe_land_hist_v1.sh CASE... -- trim the history of Betacast land spin-up cases to what the PPE needs:
# one monthly tape with the fields of the convergence analysis, no hourly tape 2 (Betacast's forcing
# diagnostics, an ne30 write every model hour).  Restarts are not affected.  Namelists previewed.
set -e
CASES=/glade/campaign/cgd/amp/jet/cases
FIELDS="'TWS','H2OSOI','SOILWATER_10CM','TSOI','ZWT','H2OSNO','SNOWDP','FSNO','EFLX_LH_TOT','FSH','QRUNOFF','TSA'"
for c in "$@"; do
    C=$c; [ -d "$C" ] || C=$CASES/$c
    [ -d "$C" ] || { echo "no case $c"; exit 1; }
    cd "$C"
    sed -i -e '/^ *hist_avgflag_pertape *=/d' -e '/^ *hist_nhtfrq *=/d' -e '/^ *hist_mfilt *=/d' \
           -e '/^ *hist_fincl[0-9]* *=/d' -e '/^ *hist_empty_htapes *=/d' user_nl_clm
    printf '%s\n' "hist_empty_htapes = .true." "hist_fincl1 = $FIELDS" "hist_nhtfrq = 0" "hist_mfilt = 1" >> user_nl_clm
    ./preview_namelists > preview.log 2>&1 || { tail -20 preview.log; exit 1; }
    echo "== $(basename $C)"
    grep -h -i -E '^\s*hist_' CaseDocs/lnd_in
done
