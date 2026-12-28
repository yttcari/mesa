#!/usr/bin/env bash
# usage: ./set_paths.sh
# From paths.env, writes
#   inlist_paths      read by MESA through inlist*: spectra dir and the grid list
#   pbh_spectra.list  every folder PBH_SPECTRA_DIR/<PBH_GRID_PREFIX><mass>/ with primary
#                     and secondary spectra, ascending ("mass folder" per line)
# rn, re, run_population.sh and observables/run_observables.sh run it for you.
set -e
cd "$(dirname "$0")"
if [ ! -f paths.env ]; then
    echo "paths.env not found: cp paths.env.example paths.env, then edit it" >&2
    exit 1
fi
. ./paths.env

prefix=${PBH_GRID_PREFIX:-M}
grid=$(for d in "$PBH_SPECTRA_DIR/$prefix"*/; do
    d=${d%/}; f=${d##*/}
    [ -f "$d/instantaneous_primary_spectra.txt" ] && [ -f "$d/instantaneous_secondary_spectra.txt" ] && echo "${f#"$prefix"} $f"
done | sort -g)
{ printf '%s\n' "$grid" | grep -c .; printf '%s\n' "$grid"; } > pbh_spectra.list

cat > inlist_paths <<END
! Written by set_paths.sh from paths.env. Edit paths.env, not this file.
&controls
x_character_ctrl(1) = '$PBH_SPECTRA_DIR' ! BlackHawk results, <dir>/$prefix<mass>/
x_character_ctrl(2) = '$PWD/pbh_spectra.list' ! PBH mass grid
/
END
echo "inlist_paths: spectra = $PBH_SPECTRA_DIR ($(head -1 pbh_spectra.list) masses:$(tail -n +2 pbh_spectra.list | awk '{printf " %s", $1}'))"
