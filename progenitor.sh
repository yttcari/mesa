#!/usr/bin/env bash
# usage: nohup ./progenitor.sh [-t threads per run] [M1 M2 ...] > progenitor.log 2>&1 &
cd "$(dirname "$0")"
threads=2
while getopts t: o; do case $o in t) threads=$OPTARG ;; esac; done
shift $((OPTIND-1))
masses=${*:-2.5 3 3.5 4 5}

. ./paths.env
[ -n "$MESASDK_ROOT" ] && . "$MESASDK_ROOT/bin/mesasdk_init.sh"
(cd wd_creation && ./mk > mk.log 2>&1) || { echo "build failed, see wd_creation/mk.log"; exit 1; }

echo "progenitors: $masses Msun  $(date '+%F %T')  ($threads threads each)"
for M in $masses; do
    if [ -f "co_wd_M$M.mod" ]; then echo "  M$M  done already"; continue; fi
    OMP_NUM_THREADS=$threads wd_creation/make_wd.sh "$M" > "wd_creation/make_M$M.log" 2>&1 &
    echo "  M$M  pid $!  log wd_creation/M$M/run.log"
done
wait
echo "finished  $(date '+%F %T')"

for M in $masses; do
    f=co_wd_M$M.mod
    if [ -f "$f" ]; then
        printf '%-5s M_WD = %-24s t_prog = %-24s yr\n' "$M" "$(awk '/ M\/Msun /{print $2; exit}' "$f")" "$(awk '/ star_age /{print $2; exit}' "$f")"
    else
        printf '%-5s failed: %s\n' "$M" "$(grep -E '^\*\*\*' "wd_creation/M$M/run.log" | tail -n 1)"
    fi
done | tee progenitor_summary.txt
