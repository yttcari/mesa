#!/usr/bin/env bash
# usage: nohup ./run_pair.sh > run_pair.log 2>&1 &
#
# Job 1: the heated star            (inlist       -> LOGS/,       run.log)
# Job 2: the N = 0 reference star   (inlist_nopbh -> LOGS_nopbh/, run_nopbh.log)
#        starts as soon as job 1 ends, whatever ended it
# Then:  python analyze_modes.py LOGS_nopbh LOGS  -> modes.txt, modes.png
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
