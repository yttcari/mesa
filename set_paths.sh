#!/usr/bin/env bash
# usage: ./set_paths.sh
# Writes inlist_paths (read by MESA through inlist*) from paths.env.
# rn, re, run_population.sh and observables/run_observables.sh run it for you.
set -e
cd "$(dirname "$0")"
if [ ! -f paths.env ]; then
    echo "paths.env not found: cp paths.env.example paths.env, then edit it" >&2
    exit 1
fi
. ./paths.env
if [ -z "${PBH_SPECTRA_DIR:-}" ]; then
    echo "PBH_SPECTRA_DIR is not set in paths.env" >&2
    exit 1
fi
[ -d "$PBH_SPECTRA_DIR" ] || echo "warning: PBH_SPECTRA_DIR does not exist here: $PBH_SPECTRA_DIR" >&2
cat > inlist_paths <<END
! Written by set_paths.sh from paths.env. Edit paths.env, not this file.
&controls
x_character_ctrl(1) = '$PBH_SPECTRA_DIR' ! BlackHawk Hazma results, <dir>/M<mass>/
/
END
echo "inlist_paths: spectra = $PBH_SPECTRA_DIR"
