#!/usr/bin/env bash
# usage: nohup ./quick_zzceti.sh [threads per run] > quick_zzceti.log 2>&1 &
#
# ZZ Ceti seismology of PBHs that evaporate around the pulsating phase. Builds, runs a
# 5-minute smoke test, then six 1-Gyr runs in parallel in sibling folders ../zz_<name>/:
#   N0             N = 0                        reference
#   5e14           N = 1e13, M = 5e14 g         slow heating
#   1.5e14         N = 1e11, M = 1.5e14 g       evaporates before the ZZ Ceti window
#   1.7e14         N = 1e11, M = 1.7e14 g       evaporates inside it
#   2e14           N = 1e11, M = 2e14 g         evaporates after it
#   1.7e14_N1e12   N = 1e12, M = 1.7e14 g       stronger signal
# Then analyze_modes.py on all of them. Results in ../zz_results/:
#   modes.txt, modes.png, pbh_summary.txt, status.txt
cd "$(dirname "$0")"
here=$PWD
threads=${1:-2}
out="$here/../zz_results"
runs=("N0 0 5d14" "5e14 1d13 5d14" "1.5e14 1d11 1.5d14" "1.7e14 1d11 1.7d14" "2e14 1d11 2d14" "1.7e14_N1e12 1d12 1.7d14")

. ./paths.env
[ -n "$MESASDK_ROOT" ] && . "$MESASDK_ROOT/bin/mesasdk_init.sh"
./set_paths.sh
echo "build  $(date '+%F %T')"
./mk > mk.log 2>&1 || { echo "build failed, see mk.log"; exit 1; }

setup () {   # name N M
    d="$here/../zz_$1"
    rm -rf "$d"; mkdir -p "$d"
    cp star inlist inlist_paths inlist_pgstar history_columns.list profile_columns.list gyre.in co_wd_settled.mod "$d"/
    sed -e "s|^max_age *=.*|max_age = 1d9|" \
        -e "s|^x_ctrl(2) *=[^!]*|x_ctrl(2) = $2 |" \
        -e "s|^x_ctrl(1) *=[^!]*|x_ctrl(1) = $3 |" \
        -e "s|^x_integer_ctrl(7) *=.*|x_integer_ctrl(7) = 0|" \
        -e "s|^pgstar_flag *=.*|pgstar_flag = .false.|" \
        inlist_project > "$d/inlist_project"
}

echo "smoke test  $(date '+%F %T')"
setup smoke 1d13 5d14
(cd "$here/../zz_smoke" && OMP_NUM_THREADS=$threads timeout 300 ./star > run.log 2>&1)
if ! grep -q 'PBH populations' "$here/../zz_smoke/run.log" || [ "$(grep -c . "$here/../zz_smoke/LOGS/history.data" 2>/dev/null)" -lt 9 ]; then
    echo "smoke test failed, see ../zz_smoke/run.log"; tail -n 30 "$here/../zz_smoke/run.log"; exit 1
fi
grep -A16 'PBH populations' "$here/../zz_smoke/run.log"
rm -rf "$here/../zz_smoke"

echo "runs  $(date '+%F %T')  ($threads threads each)"
for r in "${runs[@]}"; do
    set -- $r
    setup "$1" "$2" "$3"
    (cd "$here/../zz_$1" && OMP_NUM_THREADS=$threads ./star > run.log 2>&1) &
    echo "  zz_$1  N = $2  M = $3 g  pid $!"
done
wait
echo "runs done  $(date '+%F %T')"

mkdir -p "$out"
for r in "${runs[@]}"; do
    set -- $r
    printf '%-14s %s\n' "$1" "$(grep -h 'termination code' "$here/../zz_$1/run.log" | tail -n 1)"
done | tee "$out/status.txt"

cd "$out"
logs=""
for r in "${runs[@]}"; do set -- $r; logs="$logs ../zz_$1/LOGS"; done
MPLBACKEND=Agg python "$here/analyze_modes.py" $logs > modes.txt 2>&1
cat modes.txt

python - $logs > pbh_summary.txt <<'EOF'
import sys
import mesa_reader as mr
for d in sys.argv[2:]:
    h = mr.MesaData(f"{d}/history.data")
    i = h.extra_L.argmax()
    gone = h.star_age[h.pbh_mass <= 0]
    fate = f"evaporated at {gone[0]:.3e} yr" if len(gone) else f"alive, M = {h.pbh_mass[-1]:.3e} g"
    print(f"{d:24s} max PBH heat {h.extra_L[i]:.3e} Lsun at {h.star_age[i]:.3e} yr "
          f"(Teff {10**h.log_Teff[i]:.0f} K, star {10**h.log_L[i]:.3e} Lsun); {fate}")
EOF
cat pbh_summary.txt
echo "done  $(date '+%F %T')  results in $out"
