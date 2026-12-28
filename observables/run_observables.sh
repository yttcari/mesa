#!/usr/bin/env bash
# usage: ./observables/run_observables.sh [-n "0 1e10 1e11 1e12 1e13"] [-j 5] [-t 1] [-f] [-a]
#
# Single white dwarf, PBHs vs no PBHs: which observables change and which do not.
#   1. runs one cooling track per PBH number N, all from co_wd_settled.mod and the
#      PBH mass in inlist_project (x_ctrl(1)), into runs/obs_N<N>/
#      (no luminosity-floor stop: every track is followed to 13.8 Gyr or log L = -6)
#   2. runs observables/analyze_observables.py -> observables/out/
#
#   -n  PBH numbers (0 = no PBHs)        default "0 1e10 1e11 1e12 1e13"
#   -j  MESA runs at the same time        default 5
#   -t  OpenMP threads per run            default 1
#   -f  redo runs that already finished
#   -a  analysis only (skip MESA)
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
cd "$here"
# machine-specific paths (spectra dir, optionally MESA_DIR)
if [ -f paths.env ]; then . ./paths.env; fi

Ns="0 1e10 1e11 1e12 1e13"; jobs=5; threads=1; force=0; analyze_only=0
while getopts "n:j:t:fa" o; do
    case $o in n) Ns=$OPTARG;; j) jobs=$OPTARG;; t) threads=$OPTARG;; f) force=1;; a) analyze_only=1;;
               *) sed -n '2,15p' "$0"; exit 1;; esac
done

# ---------------------------------------------------------------- one run (called by xargs)
run_one () {
    N=$1; d="$here/runs/obs_N$N"
    if [ "$force" != 1 ] && [ "$(cat "$d/status" 2>/dev/null)" = done ]; then echo "[skip]  obs_N$N (done)"; return; fi
    rm -rf "$d/LOGS" "$d/photos" "$d/wd_final.mod"; echo running > "$d/status"
    t0=$(date +%s); echo "[start] obs_N$N  $(date '+%H:%M:%S')"
    if (cd "$d" && OMP_NUM_THREADS=$threads ./star > run.log 2>&1) && [ -s "$d/LOGS/history.data" ]; then
        echo done > "$d/status"
        echo "[done]  obs_N$N  $(( ($(date +%s)-t0)/60 )) min, stop: $(grep -m1 'termination code' "$d/run.log" | sed 's/.*termination code: *//')"
    else
        echo failed > "$d/status"; echo "[FAIL]  obs_N$N, see $d/run.log"; tail -3 "$d/run.log" | sed 's/^/        /'
    fi
}

if [ "$analyze_only" = 0 ]; then
    ./set_paths.sh   # paths.env -> inlist_paths
    [ -n "${MESA_DIR:-}" ] || { echo "MESA_DIR is not set"; exit 1; }
    # rebuild if the Fortran is newer than the executable
    if [ ! -x star ] || [ src/run_star_extras.f90 -nt star ]; then echo "building ./star ..."; ./mk > observables/mk.log 2>&1 || { echo "./mk failed, see observables/mk.log"; exit 1; }; fi
    busy=$(ps -axo pid=,command= | awk '$2=="./star" || $2 ~ /\/star$/ {printf "%s ", $1}')
    [ -z "$busy" ] || { echo "A MESA star is already running (PID $busy). Wait or stop it first."; exit 1; }
    bh=$(sed -n "s/^x_character_ctrl(1) *= *'\([^']*\)'.*/\1/p" inlist_paths)
    [ -d "$bh" ] || { echo "BlackHawk directory not found: $bh"; exit 1; }

    echo "=== setting up runs/obs_N*   (M_pbh from inlist_project: $(sed -n 's/^x_ctrl(1) *= *\([^ !]*\).*/\1/p' inlist_project) g)"
    for N in $Ns; do
        d="runs/obs_N$N"; mkdir -p "$d"
        Nf=$(echo "$N" | tr 'eE' 'dd'); case $Nf in *d*) ;; *) Nf="${Nf}d0";; esac
        sed -e "s|^load_model_filename *=.*|load_model_filename = '../../co_wd_settled.mod'|" \
            -e "s|^save_model_filename *=.*|save_model_filename = 'wd_final.mod'|" \
            -e "s|^pgstar_flag *=.*|pgstar_flag = .false.|" \
            -e "s|^x_ctrl(2) *=[^!]*|x_ctrl(2) = $Nf |" \
            -e "s|^x_logical_ctrl(1) *=.*|x_logical_ctrl(1) = .false. ! follow the whole track, no floor stop|" \
            -e "s|^max_years_for_timestep *=[^!]*|max_years_for_timestep = 1d7 |" \
            -e "s|^profile_interval *=.*|profile_interval = 100|" \
            inlist_project > "$d/inlist_project"
        cp inlist inlist_paths inlist_pgstar profile_columns.list gyre.in "$d"/
        { cat history_columns.list; printf '\n      delta_Pg ! asymptotic l=1 g-mode period spacing [s]\n      log_Lneu\n'; } > "$d/history_columns.list"
        ln -sf "$here/star" "$d/star"
        [ "$(cat "$d/status" 2>/dev/null)" = running ] && rm -f "$d/status"
        echo "    $d  (N = $Nf)"
    done

    echo "=== running $jobs at a time x $threads threads; MESA output in runs/obs_N*/run.log"
    export -f run_one; export here force threads
    printf '%s\n' $Ns | xargs -P "$jobs" -I{} bash -c 'run_one {}' &
    xpid=$!
    trap 'echo; echo "interrupted: stopping runs"; kill 0' INT TERM
    while kill -0 $xpid 2>/dev/null; do
        sleep 60
        kill -0 $xpid 2>/dev/null || break
        echo "--- $(date '+%H:%M:%S')"
        for N in $Ns; do
            h="runs/obs_N$N/LOGS/history.data"
            [ "$(cat runs/obs_N$N/status 2>/dev/null)" = running ] && [ -s "$h" ] && [ "$(wc -l < "$h")" -gt 6 ] || continue
            awk -v n="$N" 'NR==6{for(i=1;i<=NF;i++)c[$i]=i} NR>6{l=$0} END{split(l,v);
                printf "    N=%-6s age %9.3e yr  logL %7.3f  Teff %6.0f K\n", n, v[c["star_age"]], v[c["log_L"]], 10^v[c["log_Teff"]]}' "$h"
        done
    done
    wait $xpid || true
fi

echo "=== analysis"
dirs=""; for N in $Ns; do [ -s "runs/obs_N$N/LOGS/history.data" ] && dirs="$dirs runs/obs_N$N"; done
[ -n "$dirs" ] || { echo "no finished runs found"; exit 1; }
python3 observables/analyze_observables.py --out observables/out $dirs
