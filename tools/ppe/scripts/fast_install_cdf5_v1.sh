#!/bin/bash
# fast_install_cdf5_v1.sh RELPATH [PREBUILT]
# Install a CDF5 fixed-dimension copy (nccopy -u -k cdf5) of one input file into the Derecho fast
# input-data mirror, replacing its symbolic link.  For classic files whose variables exceed the
# classic-format limits once the unlimited dimension is fixed (mk_fastroot.sh's plain nccopy -u fails).
# PREBUILT: an already converted copy to install (it is checked and moved into place).
set -e
CENTRAL=/glade/campaign/cesm/cesmdata/inputdata
FAST=/glade/campaign/cgd/amp/jet/inputdata_fast
rel=${1:?usage: fast_install_cdf5_v1.sh RELPATH [PREBUILT]}
src=$CENTRAL/$rel; dst=$FAST/$rel; dir=$(dirname "$dst")
[ -f "$src" ] || { echo "no such central file: $src"; exit 1; }
# the mirror directory must be a real directory: a linked directory is the central input data
[ -L "$dir" ] && { echo "STOP: $dir is a link into the central input data"; exit 1; }
[ -d "$dir" ] || { echo "STOP: $dir does not exist in the mirror"; exit 1; }
[ -L "$dst" ] || { echo "STOP: $dst is not a link (already converted?)"; ls -l "$dst"; exit 1; }
tmp=$dir/.$(basename "$rel").cdf5.tmp
if [ -n "$2" ]; then
    mv "$2" "$tmp"
else
    nccopy -u -k cdf5 "$src" "$tmp"
fi
# same header apart from the format and the unlimited marker
diff <(ncdump -h "$src" | sed '1d;s/UNLIMITED ; \/\/ (\([0-9]*\) currently)/\1 ;/') \
     <(ncdump -h "$tmp" | sed '1d') > /dev/null || { echo "STOP: headers differ"; rm -f "$tmp"; exit 1; }
[ "$(ncdump -k "$tmp")" = cdf5 ] || { echo "STOP: not cdf5"; rm -f "$tmp"; exit 1; }
rm "$dst" && mv "$tmp" "$dst"
echo "INSTALLED (cdf5, $(du -m "$dst" | cut -f1) MB): $rel"
