#!/usr/bin/env bash
# usage: ./blackhawk_grid.sh [-o folder] [-p prefix] [-j jobs] [-f] [M1 M2 ...]
here=$(cd "$(dirname "$0")" && pwd)
. "$here/paths.env"
sub=PBH_grid; prefix=M; jobs=4; force=0
while getopts o:p:j:f opt; do
    case $opt in o) sub=$OPTARG ;; p) prefix=$OPTARG ;; j) jobs=$OPTARG ;; f) force=1 ;; esac
done
shift $((OPTIND-1))
masses=${*:-$(awk 'BEGIN { for (x = 13.7; x < 16.05; x += 0.1) printf "%.2g ", 10^x }')}
out="$BLACKHAWK_DIR/results/$sub"
mkdir -p "$out"
cd "$BLACKHAWK_DIR"

run () {   # mass folder
    sed -e "s|^destination_folder *=[^#]*|destination_folder = $sub/$2 |" \
        -e "s|^metric *=[^#]*|metric = 0 |" \
        -e "s|^BH_number *=[^#]*|BH_number = 1 |" -e "s|^Mmin *=[^#]*|Mmin = $1 |" -e "s|^Mmax *=[^#]*|Mmax = $1 |" \
        -e "s|^param_number *=[^#]*|param_number = 1 |" -e "s|^amin *=[^#]*|amin = 0 |" -e "s|^amax *=[^#]*|amax = 0 |" \
        -e "s|^spectrum_choice *=[^#]*|spectrum_choice = 0 |" -e "s|^spectrum_choice_param *=[^#]*|spectrum_choice_param = 0 |" \
        -e "s|^E_number *=[^#]*|E_number = 500 |" -e "s|^Emin *=[^#]*|Emin = 1e-6 |" -e "s|^Emax *=[^#]*|Emax = 5 |" \
        -e "s|^add_DM *=[^#]*|add_DM = 0 |" -e "s|^primary_only *=[^#]*|primary_only = 0 |" \
        -e "s|^hadronization_choice *=[^#]*|hadronization_choice = 3 |" \
        parameters.txt > "parameters_grid_$2.txt"
    echo y | ./BlackHawk_inst.x "parameters_grid_$2.txt" > "$out/$2.log" 2>&1   # exits with 1 on success
    rm "parameters_grid_$2.txt"
    n=$(awk 'NR > 3 && NF == 2 { print $2 }' "$out/$2/BH_spectrum.txt" 2>/dev/null)
    if [ -s "$out/$2/instantaneous_secondary_spectra.txt" ]; then echo "  $2  n_BH = $n"; else echo "  $2  FAILED, see $out/$2.log"; fi
}

echo "BlackHawk grid in $out, $jobs at a time  $(date '+%F %T')"
k=0
for M in $masses; do
    f=$prefix$(printf '%g' "$M")
    [ $force = 0 ] && [ -s "$out/$f/instantaneous_secondary_spectra.txt" ] && continue
    run "$M" "$f" &
    k=$((k+1)); [ $((k % jobs)) = 0 ] && wait
done
wait

cd "$here"
cp paths.env paths.env.bak
sed -i.tmp -e "s|^export PBH_SPECTRA_DIR=.*|export PBH_SPECTRA_DIR=$out|" \
           -e "s|^export PBH_GRID_PREFIX=.*|export PBH_GRID_PREFIX=$prefix|" paths.env && rm -f paths.env.tmp
grep -q '^export PBH_GRID_PREFIX=' paths.env || echo "export PBH_GRID_PREFIX=$prefix" >> paths.env
./set_paths.sh
echo "done  $(date '+%F %T')"
