#!/usr/bin/env bash
# usage: ./run_population.sh [-m "1.5 2 3 4 5 6"] [-n "0 1e11 1e12 1e13"] [-b 3e9]
#                            [-j 4] [-t 2] [-p 60] [-f] [-s]
#
# Runs a grid of white dwarf cooling tracks for the population synthesis:
#   every progenitor mass (-m) x every PBH number N (-n).
#
#   -m  initial (progenitor) masses in Msun      default "1.5 2 3 4 5 6"
#   -n  PBH numbers N (0 = no PBHs)              default "0 1e11 1e12 1e13"
#   -b  cosmic age at progenitor birth [yr]; sets x_ctrl(6) = b + progenitor lifetime
#       (star_age stored in the WD model), so x_ctrl(1) is the PBH mass at formation.
#       Without -b, x_ctrl(6) stays as in inlist_project.
#   -j  MESA runs at the same time                default 4
#   -t  OpenMP threads per run                    default 2   (j*t <= cores)
#   -p  seconds between progress reports          default 60
#   -f  redo runs that already finished
#   -s  set up directories only, do not run
#
# Step 1: a progenitor with no co_wd_M<M>.mod is evolved with wd_creation/make_wd.sh.
# Step 2: each cooling run gets its own directory  runs/M<M>_N<N>/
#         (own inlist, LOGS, photos, run.log; the star executable is linked).
# Step 3: runs/summary.txt lists the model, M_WD, N, status, final age and log L.
#
# While running, a progress table is printed every -p seconds.
# Safe to rerun: finished runs are skipped unless -f is given.
# Keep the Mac awake for long grids:  caffeinate -i ./run_population.sh
# Only one copy can run at a time; a second copy refuses to start.

set -e
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
# machine-specific paths (spectra dir, optionally MESA_DIR)
if [ -f paths.env ]; then . ./paths.env; fi
rundir="$here/runs"

# ---------------------------------------------------------------- helpers
fmt_time () {   # seconds -> 1h02m / 5m10s
    s=$1
    if [ "$s" -ge 3600 ]; then printf '%dh%02dm' $((s/3600)) $((s%3600/60))
    else printf '%dm%02ds' $((s/60)) $((s%60)); fi
}

last_row () {   # LOGS/history.data -> one line with the newest model
    h=$1
    [ -s "$h" ] || { echo "starting up (no history yet)"; return; }
    hdr=$(sed -n 6p "$h"); row=$(tail -1 "$h")
    [ "$row" != "$hdr" ] || { echo "starting up (no models yet)"; return; }
    printf '%s\n%s\n' "$hdr" "$row" | awk '
        NR==1 { for (i=1;i<=NF;i++) c[$i]=i; next }
        {
            printf "model %6d  age %9.3e yr  logL %7.3f  Teff %6.0f K",
                $c["model_number"], $c["star_age"], $c["log_L"], 10^$c["log_Teff"]
            if (c["log_extra_L"] && $c["log_extra_L"] > -50)
                printf "  L/L_pbh %8.3f", 10^($c["log_L"] - $c["log_extra_L"])
        }'
}

# ---------------------------------------------------------------- one progenitor
# Called by xargs as:  run_population.sh --wd <M>     (threads from OMP_NUM_THREADS)
if [ "$1" = "--wd" ]; then
    M=$2; start=$(date +%s)
    echo "[start] progenitor M$M  $(date '+%H:%M:%S')"
    [ -n "$RUN_T0" ] && echo "$RUN_T0" > "$here/wd_creation/M$M.started"   # tells the progress table this mass started in the current run
    "$here/wd_creation/make_wd.sh" "$M" > "$here/wd_creation/make_M$M.log" 2>&1 || true
    if [ -f "$here/co_wd_M$M.mod" ]; then
        echo "[done]  progenitor M$M  after $(fmt_time $(( $(date +%s) - start )))  $(grep -m1 'M/Msun' "$here/co_wd_M$M.mod")"
    else
        echo "[FAIL]  progenitor M$M  after $(fmt_time $(( $(date +%s) - start ))), see wd_creation/M$M/run.log"
    fi
    exit 0
fi

# ---------------------------------------------------------------- one run
# Called by xargs as:  run_population.sh --one <model tag> <N> <threads> <force>
if [ "$1" = "--one" ]; then
    T=$2; N=$3; threads=$4; force=$5
    tag="${T}_N${N}"
    d="$rundir/$tag"
    if [ "$force" != 1 ] && [ "$(cat "$d/status" 2>/dev/null)" = done ]; then
        echo "[skip]  $tag (already done)"
        exit 0
    fi
    rm -rf "$d/LOGS" "$d/photos" "$d/wd_final.mod"
    start=$(date +%s); echo "$start" > "$d/start_time"
    echo "[start] $tag  $(date '+%H:%M:%S')"
    echo running > "$d/status"
    if (cd "$d" && OMP_NUM_THREADS=$threads ./star > run.log 2>&1) && [ -f "$d/wd_final.mod" ]; then
        echo done > "$d/status"
        why=$(grep -m1 'termination code' "$d/run.log" | sed 's/.*termination code: *//')
        echo "[done]  $tag  after $(fmt_time $(( $(date +%s) - start ))), stop: ${why:-?}  | $(last_row "$d/LOGS/history.data")"
    else
        echo failed > "$d/status"
        printf '%s\n%s\n' "[FAIL]  $tag  after $(fmt_time $(( $(date +%s) - start ))), see $d/run.log" \
               "$(tail -3 "$d/run.log" | sed 's/^/        /')"
    fi
    exit 0
fi

# ---------------------------------------------------------------- options
masses="1.5 2 3 4 5 6"
Ns="0 1e11 1e12 1e13"
birth=""
jobs=4; threads=2; every=60; force=0; setup_only=0
while getopts "m:n:b:j:t:p:fs" opt; do
    case $opt in
        m) masses=$OPTARG ;;
        n) Ns=$OPTARG ;;
        b) birth=$OPTARG ;;
        j) jobs=$OPTARG ;;
        t) threads=$OPTARG ;;
        p) every=$OPTARG ;;
        f) force=1 ;;
        s) setup_only=1 ;;
        *) sed -n '2,27p' "$0"; exit 1 ;;
    esac
done

# ---------------------------------------------------------------- one copy only
# A lock directory stops a second run_population.sh from starting while one is
# running (two copies would write into the same wd_creation/M*/ and runs/ folders).
# A lock left by a killed copy is removed automatically.
lock="$here/.run_population.lock"
if ! mkdir "$lock" 2>/dev/null; then
    other=$(cat "$lock/pid" 2>/dev/null || true)
    if [ -n "$other" ] && kill -0 "$other" 2>/dev/null; then
        echo "run_population.sh is already running (PID $other, started $(cat "$lock/started" 2>/dev/null))."
        echo "Wait for it to finish, or stop it first with:  kill $other"
        exit 1
    fi
    echo "(removing old lock left by PID ${other:-?}, which is no longer running)"
    rm -rf "$lock"
    mkdir "$lock"
fi
echo $$ > "$lock/pid"
date '+%Y-%m-%d %H:%M:%S' > "$lock/started"
trap 'rm -rf "$lock"' EXIT
# also refuse if MESA is already running (e.g. a copy started before this lock existed)
busy=$(ps -axo pid=,command= | awk '$2=="./star" || $2 ~ /\/star$/ {printf "%s ", $1}')
if [ -n "$busy" ]; then
    echo "A MESA star is already running (PID $busy). Stop it or wait, then start again."
    exit 1
fi

t0=$(date +%s)
trap 'trap - INT TERM; echo; echo "interrupted: stopping all runs"; kill 0' INT TERM

# progress table for the progenitor phase
progress_wd () {
    echo "--- $(date '+%H:%M:%S')  progenitors, $(fmt_time $(( $(date +%s) - t0 ))) since start"
    for M in $todo; do
        dir="$here/wd_creation/M$M"
        if [ -f "$here/co_wd_M$M.mod" ]; then
            printf '    M%-5s done\n' "$M"; continue
        fi
        k=0; stage=""
        for s in zams end_he_core_burn co_core co_wd final; do
            k=$((k+1))
            [ -f "$dir/$s.mod" ] || { stage=$s; break; }
        done
        if [ ! -d "$dir/LOGS" ] || [ "$(cat "$here/wd_creation/M$M.started" 2>/dev/null)" != "$t0" ]; then   # not started in this run (old LOGS from an earlier run are ignored)
            printf '    M%-5s waiting\n' "$M"
        else
            printf '    M%-5s stage %d/5 (%s) | %s\n' "$M" "$k" "$stage" "$(last_row "$dir/LOGS/history.data")"
        fi
    done
}

# progress table for the cooling phase
progress_cool () {
    nd=0; nf=0; nr=0; nw=0; lines=""
    set -- $list
    while [ $# -ge 2 ]; do
        tag="${1}_N${2}"; d="$rundir/$tag"; shift 2
        case $(cat "$d/status" 2>/dev/null) in
            done)    nd=$((nd+1)) ;;
            failed)  nf=$((nf+1)) ;;
            running) nr=$((nr+1))
                     el=$(( $(date +%s) - $(cat "$d/start_time" 2>/dev/null || date +%s) ))
                     lines="$lines$(printf '    %-14s %8s | %s' "$tag" "$(fmt_time $el)" "$(last_row "$d/LOGS/history.data")")
" ;;
            *)       nw=$((nw+1)) ;;
        esac
    done
    echo "--- $(date '+%H:%M:%S')  cooling, $(fmt_time $(( $(date +%s) - t0 ))) since start:" \
         "$nd done, $nr running, $nw waiting, $nf failed"
    printf '%s' "$lines"
}

# run a command in the background and print a report every $every seconds
with_progress () {   # report_function command...
    report=$1; shift
    "$@" &
    pid=$!
    while kill -0 $pid 2>/dev/null; do
        waited=0
        while [ $waited -lt "$every" ] && kill -0 $pid 2>/dev/null; do
            sleep 5; waited=$((waited+5))
        done
        kill -0 $pid 2>/dev/null && $report
    done
    wait $pid || true
}

# ---------------------------------------------------------------- checks
./set_paths.sh   # paths.env -> inlist_paths
[ -n "$MESA_DIR" ] || { echo "MESA_DIR is not set"; exit 1; }
[ -x star ] || ./mk
for N in $Ns; do
    if [ "$N" != 0 ]; then
        bh=$(sed -n "s/^x_character_ctrl(1) *= *'\([^']*\)'.*/\1/p" inlist_paths)
        [ -d "$bh" ] || { echo "BlackHawk directory not found: $bh"; exit 1; }
        break
    fi
done
echo "started $(date '+%Y-%m-%d %H:%M:%S')"
echo "masses: $masses"
echo "N:      $Ns"
echo "jobs:   $jobs x $threads threads   (cores: $(sysctl -n hw.ncpu 2>/dev/null || nproc)),  report every ${every}s"

# ---------------------------------------------------------------- step 1: progenitors
todo=""
for M in $masses; do
    [ -f "co_wd_M$M.mod" ] || todo="$todo $M"
done
if [ -n "$todo" ]; then
    echo "=== step 1: making white dwarfs for M_i =$todo"
    if [ "$setup_only" = 1 ]; then
        echo "    (-s given: skipped; cooling runs for these masses will not start)"
    else
        # each progenitor runs in its own wd_creation/M<M>/ directory
        run_wd () {
            printf '%s\n' $todo | xargs -P "$jobs" -n 1 "$here/$(basename "$0")" --wd
        }
        export OMP_NUM_THREADS=$threads RUN_T0=$t0
        with_progress progress_wd run_wd
    fi
fi

# ---------------------------------------------------------------- step 2: cooling runs
echo "=== step 2: setting up $rundir"
mkdir -p "$rundir"
tags=""
for M in $masses; do tags="$tags M$M"; done
list=""
for T in $tags; do
    if [ ! -f "co_wd_$T.mod" ]; then
        echo "    no co_wd_$T.mod, skipping $T"
        continue
    fi
    # cosmic age at WD birth = progenitor birth + progenitor lifetime (star_age of the model)
    clock=()
    if [ -n "$birth" ]; then
        tform=$(awk -v b="$birth" '$1 == "star_age" {gsub(/D/, "e", $2); printf "%.6e", b + $2; exit}' "co_wd_$T.mod")
        clock=(-e "s|^x_ctrl(6) *=[^!]*|x_ctrl(6) = $tform |")
    fi
    for N in $Ns; do
        d="$rundir/${T}_N${N}"
        mkdir -p "$d"
        # Fortran wants 1d13, not 1e13
        Nf=$(echo "$N" | tr 'eE' 'dd'); case $Nf in *d*) ;; *) Nf="${Nf}d0" ;; esac
        sed -e "s|^load_model_filename *=.*|load_model_filename = '../../co_wd_$T.mod'|" \
            -e "s|^save_model_filename *=.*|save_model_filename = 'wd_final.mod'|" \
            -e "s|^x_ctrl(2) *=[^!]*|x_ctrl(2) = $Nf |" \
            -e "s|^pgstar_flag *=.*|pgstar_flag = .false. ! no windows for batch runs|" \
            "${clock[@]}" inlist_project > "$d/inlist_project"
        cp inlist inlist_paths inlist_pgstar history_columns.list profile_columns.list gyre.in "$d"/
        ln -sf "$here/star" "$d/star"
        # a run left 'running' by an interrupted earlier call counts as not started
        [ "$(cat "$d/status" 2>/dev/null)" = running ] && rm -f "$d/status"
        list="$list $T $N"
        echo "    $(basename "$d")  (N = $Nf${tform:+, cosmic age at WD birth $tform yr})"
    done
done

if [ "$setup_only" = 0 ] && [ -n "$list" ]; then
    echo "=== running ($jobs at a time); full MESA output in runs/*/run.log"
    run_cool () {
        printf '%s %s\n' $list | xargs -P "$jobs" -n 2 sh -c "'$here/$(basename "$0")' --one \"\$1\" \"\$2\" $threads $force" _
    }
    with_progress progress_cool run_cool
    progress_cool
fi

# ---------------------------------------------------------------- step 3: summary
out="$rundir/summary.txt"
printf '%-16s %6s %7s %8s %8s %12s %8s\n' run model M_WD N status age_end logL_end > "$out"
for T in $tags; do
    for N in $Ns; do
        d="$rundir/${T}_N${N}"
        [ -d "$d" ] || continue
        st=$(cat "$d/status" 2>/dev/null || echo "not_run")
        h="$d/LOGS/history.data"
        if [ -f "$h" ]; then
            vals=$(awk 'NR==6 { for (i=1;i<=NF;i++) c[$i]=i }
                        NR==7 { m=$c["star_mass"] }
                        NR>6  { a=$c["star_age"]; l=$c["log_L"] }
                        END   { printf "%.4f %.3e %.3f", m, a, l }' "$h")
        else
            vals="- - -"
        fi
        set -- $vals
        printf '%-16s %6s %7s %8s %8s %12s %8s\n' "${T}_N${N}" "$T" "$1" "$N" "$st" "$2" "$3" >> "$out"
    done
done
echo "=== summary: $out   (total time $(fmt_time $(( $(date +%s) - t0 ))))"
cat "$out"
