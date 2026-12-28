#!/usr/bin/env bash
# usage: ./make_wd.sh 2.0 [4.0 ...]   (initial mass in Msun, ~1.0-6.5)
#
# Runs the 5 stages  zams -> end_he_core_burn -> co_core -> co_wd -> final
# in wd_creation/M<M>/.
#   - Resumes: stages whose model already exists in M<M>/ are skipped, so a
#     crashed or interrupted run continues where it stopped.
#     FRESH=1 ./make_wd.sh 2   starts that mass from scratch.
#   - Rescue: if a stage fails, it is run once more with inlist_rescue added
#     (coarser mesh, looser step control, more tolerant solver).
#     NO_RESCUE=1 turns this off.

set -e
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"

if [ $# -eq 0 ]; then
    sed -n '2,12p' "$0"
    exit 1
fi
[ -x star ] || ./mk

stages="zams to_end_he_core_burn co_core remove_env settle"
model_of () {
    case $1 in
        zams) echo zams.mod ;;
        to_end_he_core_burn) echo end_he_core_burn.mod ;;
        co_core) echo co_core.mod ;;
        remove_env) echo co_wd.mod ;;
        settle) echo final.mod ;;
    esac
}

run_stage () {   # stage [rescue]
    st=$1; out=$(model_of "$st")
    cp "inlist_${st}_header" inlist
    if [ -n "$2" ]; then   # add inlist_rescue as 3rd controls inlist
        awk '{print}
             /extra_controls_inlist_name\(2\)/ {
                 print "   read_extra_controls_inlist(3) = .true."
                 print "   extra_controls_inlist_name(3) = '"'"'inlist_rescue'"'"'"
             }' "inlist_${st}_header" > inlist
    fi
    rm -f "$out" restart_photo
    echo "run inlist_${st}_header${2:+ (rescue settings)}  $(date '+%Y-%m-%d %H:%M:%S')"
    ./star || true
    [ -r "$out" ]
}

for M in "$@"; do
    tag="M$M"
    dir="$here/$tag"
    echo "=== initial mass $M Msun -> $dir"
    [ "$FRESH" = 1 ] && rm -rf "$dir"
    mkdir -p "$dir"
    cp inlist_* rn rn1 history_columns.list profile_columns.list "$dir"/
    ln -sf ../star "$dir/star"
    sed -i.tmp "s/^\( *initial_mass *= *\)[0-9.dDeE+-]*/\1${M}d0/" "$dir/inlist_common" && rm -f "$dir/inlist_common.tmp"
    grep -m1 "initial_mass" "$dir/inlist_common"

    # resume after the last stage whose model exists
    start=""
    for st in $stages; do
        [ -f "$dir/$(model_of "$st")" ] && start=$st
    done
    todo=""; seen=${start:+no}
    for st in $stages; do
        if [ "$seen" = no ]; then [ "$st" = "$start" ] && seen=yes; continue; fi
        todo="$todo $st"
    done
    [ -n "$start" ] && echo "resuming after $start ($(model_of "$start") exists)"

    for st in $todo; do
        if (cd "$dir" && run_stage "$st"); then
            echo "finished $st"
        elif [ "$NO_RESCUE" != 1 ] && (cd "$dir" && run_stage "$st" rescue); then
            echo "finished $st (with rescue settings)"
        else
            echo "*** $tag failed at stage $st (see $dir/run.log)"
            break
        fi
    done 2>&1 | tee -a "$dir/run.log"

    if [ ! -f "$dir/final.mod" ]; then
        echo "*** $tag failed: no final.mod (see $dir/run.log)"
        continue
    fi
    cp "$dir/final.mod" "$here/../co_wd_$tag.mod"
    echo "WD mass: $(grep -m1 'M/Msun' "$dir/final.mod")"
    (cd "$here/.." && ./setup_cooling.sh "$tag")
done
