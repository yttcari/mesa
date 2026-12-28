#!/usr/bin/env bash
# usage: ./blackhawk_grid.sh [M1 M2 ...]      (PBH masses in g; default 10 per decade, 5e13-3e15)
#
# Instantaneous BlackHawk spectra (Hazma, 500 energies 1e-6-5 GeV) for the PBH mass grid,
# written to $PBH_SPECTRA_DIR/<PBH_GRID_PREFIX><mass>/ (under $BLACKHAWK_DIR/results), with
# $BLACKHAWK_DIR/parameters.txt as the template.
# Masses that already have both spectra are skipped. Hazma needs the spectrum to fall off
# below 5 GeV, so masses below ~5e13 g (k T_H > 200 MeV) are not reliable.
set -e
here=$(cd "$(dirname "$0")" && pwd)
. "$here/paths.env"
cd "$BLACKHAWK_DIR"

masses=${*:-$(awk 'BEGIN { for (x = 13.7; x < 15.55; x += 0.1) printf "%.2g ", 10^x }')}
sub=${PBH_SPECTRA_DIR#"$BLACKHAWK_DIR"/results/}   # destination_folder is relative to results/
for M in $masses; do
    f=${PBH_GRID_PREFIX:-M}$(printf '%g' "$M")
    d="$PBH_SPECTRA_DIR/$f"
    [ -f "$d/instantaneous_primary_spectra.txt" ] && [ -f "$d/instantaneous_secondary_spectra.txt" ] && continue
    sed -e "s|^destination_folder *=[^#]*|destination_folder = $sub/$f |" \
        -e "s|^Mmin *=[^#]*|Mmin = $M |" -e "s|^Mmax *=[^#]*|Mmax = $M |" \
        -e "s|^BH_number *=[^#]*|BH_number = 1 |" -e "s|^spectrum_choice *=[^#]*|spectrum_choice = 0 |" \
        -e "s|^E_number *=[^#]*|E_number = 500 |" -e "s|^Emin *=[^#]*|Emin = 1e-6 |" -e "s|^Emax *=[^#]*|Emax = 5 |" \
        -e "s|^primary_only *=[^#]*|primary_only = 0 |" -e "s|^hadronization_choice *=[^#]*|hadronization_choice = 3 |" \
        parameters.txt > "parameters_$f.txt"
    echo "BlackHawk: $f"
    echo y | ./BlackHawk_inst.x "parameters_$f.txt" > "$d.log" 2>&1 || :   # it exits with 1 on success
    rm "parameters_$f.txt"
done
"$here/set_paths.sh"
