#!/usr/bin/env bash
# usage: nohup ./run_pair.sh > run_pair.log 2>&1 &
cd "$(dirname "$0")"
. ./paths.env

echo "job 1 (PBHs) started  $(date '+%F %T')"
./rn > run.log 2>&1
echo "job 1 ended           $(date '+%F %T'): $(grep -m1 'termination code' run.log)"

echo "job 2 (N = 0) started $(date '+%F %T')"
MESA_INLIST=inlist_nopbh ./rn > run_nopbh.log 2>&1
echo "job 2 ended           $(date '+%F %T'): $(grep -m1 'termination code' run_nopbh.log)"

MPLBACKEND=Agg python analyze_modes.py LOGS_nopbh LOGS > modes.txt 2>&1
echo "analysis: modes.txt, modes.png"
