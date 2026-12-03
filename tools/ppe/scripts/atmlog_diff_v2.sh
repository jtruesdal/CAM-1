#!/bin/bash
# atmlog_diff_v2.sh A B   (each a case name or an atm.log file) -- compare what two runs' atm.log files say about their setup
# (newest atm.log in each case's run directory; .gz is fine):
#   1. input files: every *.nc name each log mentions, compared as sets (directory paths stripped,
#      so the input-data root does not matter)
#   2. reported settings: "name = value" / "name: value" lines, whitespace normalized, without the
#      per-step diagnostics, decomposition, timing and path-only lines
# Differences expected between a 3-D run and SCAM (grid sizes, task counts) will show too.
SCR=/glade/derecho/scratch/jet
log() { if [ -f "$1" ]; then echo "$1"; else ls -t $SCR/$1/run/atm.log.* 2>/dev/null | head -1; fi; }
A=$(log "$1"); B=$(log "$2")
[ -n "$A" ] && [ -n "$B" ] || { echo "atm.log not found for $1 or $2"; exit 1; }
echo "< $A"; echo "> $B"
files() { zcat -f "$1" | grep -o "[A-Za-z0-9_.+-]*\.nc" | sort -u; }
sets() {
    zcat -f "$1" | grep -E "^[^=:]{2,60}(=|:)" |
    grep -v -i -E "nstep|^ *te,|time ?step|timing|wall|seconds|memory|mpi|task|pe |chunk|decomp|block|proc|\bcol(umn)?s?\b|opened|opening|reading|read |write|writing|nc *$|/" |
    sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*\([=:]\)[[:space:]]*/ \1 /' -e 's/[[:space:]][[:space:]]*/ /g' | sort -u
}
echo "== input files only in one log (< $1, > $2)"
diff <(files "$A") <(files "$B") | grep '^[<>]'
echo "== reported settings only in one log (< $1, > $2), all"
diff <(sets "$A") <(sets "$B") | grep '^[<>]'
