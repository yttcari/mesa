#!/usr/bin/env bash
# usage: nohup ./zz_scan.sh [threads per run] [robust] [mass] [nscan] > zz_scan.log 2>&1 &
cd "$(dirname "$0")"
here=$PWD
threads=${1:-2}; shift
sets=${*:-robust mass nscan}
out=runs/zz_results
common="max_age=1d9 x_integer_ctrl(7)=0 pgstar_flag=.false."

runs=("N0 x_ctrl(2)=0d0" "1.7e14 x_ctrl(2)=1d11 x_ctrl(1)=1.7d14")
for s in $sets; do
    case $s in
        robust) runs+=("1.7e14_spread x_ctrl(2)=1d11 x_ctrl(1)=1.7d14 x_ctrl(3)=1d-2"
                       "1.7e14_dt x_ctrl(2)=1d11 x_ctrl(1)=1.7d14 x_ctrl(9)=3d-2") ;;
        mass)   for M in 1.6 1.65 1.75 1.8 1.9; do runs+=("${M}e14 x_ctrl(2)=1d11 x_ctrl(1)=${M}d14"); done ;;
        nscan)  runs+=("1.7e14_N1e10 x_ctrl(2)=1d10 x_ctrl(1)=1.7d14"
                       "1.7e14_N3e10 x_ctrl(2)=3d10 x_ctrl(1)=1.7d14") ;;
    esac
done

. ./paths.env
[ -n "$MESASDK_ROOT" ] && . "$MESASDK_ROOT/bin/mesasdk_init.sh"
./set_paths.sh
[ star -nt src/run_star_extras.f90 ] || ./mk > mk.log 2>&1 || { echo "build failed, see mk.log"; exit 1; }

echo "runs  $(date '+%F %T')  ($threads threads each)"
for r in "${runs[@]}"; do
    set -- $r
    name=$1; shift
    d=runs/zz_$name
    if grep -q 'termination code: max_age' "$d/run.log" 2>/dev/null; then echo "  zz_$name  done already"; continue; fi
    rm -rf "$d"; mkdir -p "$d"
    cp star inlist inlist_paths inlist_pgstar history_columns.list profile_columns.list gyre.in co_wd_settled.mod "$d"/
    args=()
    for kv in $common "$@"; do args+=(-e "s|^${kv%%=*} *=[^!]*|${kv%%=*} = ${kv#*=} |"); done
    sed "${args[@]}" inlist_project > "$d/inlist_project"
    (cd "$d" && OMP_NUM_THREADS=$threads ./star > run.log 2>&1) &
    echo "  zz_$name  $*  pid $!"
done
wait
echo "runs done  $(date '+%F %T')"

mkdir -p "$out"
for r in "${runs[@]}"; do
    set -- $r
    printf '%-16s %s\n' "$1" "$(grep -h 'termination code' "runs/zz_$1/run.log" | tail -n 1)"
done | tee "$out/scan_status.txt"

cd runs
analyse () {   # tag run ...
    tag=$1; shift
    logs=""
    for n in N0 "$@"; do logs="$logs ./zz_$n/LOGS"; done
    MPLBACKEND=Agg python "$here/analyze_modes.py" $logs > "zz_results/$tag.txt" 2>&1
    mv modes.png "zz_results/modes_$tag.png"
    echo "== $tag"; cat "zz_results/$tag.txt"
}
for s in $sets; do
    case $s in
        robust) analyse robust 1.7e14 1.7e14_spread 1.7e14_dt ;;
        mass)   analyse mass_scan 1.6e14 1.65e14 1.7e14 1.75e14 1.8e14 1.9e14 ;;
        nscan)  analyse N_scan 1.7e14_N1e10 1.7e14_N3e10 1.7e14 ;;
    esac
done
echo "done  $(date '+%F %T')  results in runs/zz_results"
