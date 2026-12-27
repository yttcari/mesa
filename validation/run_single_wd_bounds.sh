#!/usr/bin/env bash
# Single-WD validation of the PBH heating: N_max(M_pbh) from the luminosity floor
# and from the G117-B15A period drift.  Usage:  ./validation/run_single_wd_bounds.sh
set -euo pipefail
cd "$(dirname "$0")/.."

if [ -f paths.env ]; then . ./paths.env; fi   # machine-specific paths
SPECTRA="${SPECTRA:-${PBH_SPECTRA_DIR:?set PBH_SPECTRA_DIR in paths.env}}"
read_ctrl() { awk -F'=' -v k="$1" '$1 ~ "^[ \t]*"k"[ \t]*$" {split($2,a,"!"); gsub(/[ \t]/,"",a[1]); sub(/d/,"e",a[1]); print a[1]; exit}' inlist_project; }
PBH_MASS="$(read_ctrl 'x_ctrl\\(1\\)')"
PBH_N="$(read_ctrl 'x_ctrl\\(2\\)')"

echo "spectra : $SPECTRA"
echo "MESA run: M_pbh=$PBH_MASS g, N=$PBH_N (from inlist_project)"
python3 validation/single_wd_bounds.py \
    --spectra "$SPECTRA" \
    --history LOGS_nopbh/history.data \
    --pbh-history LOGS/history.data \
    --pbh-mass "$PBH_MASS" --pbh-N "$PBH_N" \
    --targets validation/targets.csv \
    --nsigma 2 \
    --out validation/out "$@"
