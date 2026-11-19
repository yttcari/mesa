#!/usr/bin/env bash
# usage: ./make_wd.sh 2.0 [4.0 ...]   (initial mass in Msun, ~1.0-6.5)

set -e
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"

if [ $# -eq 0 ]; then
    sed -n '2p' "$0"
    exit 1
fi
[ -x star ] || ./mk

for M in "$@"; do
    tag="M$M"
    dir="$here/$tag"
    echo "=== initial mass $M Msun -> $dir"
    mkdir -p "$dir"
    cp inlist_* rn rn1 history_columns.list profile_columns.list "$dir"/
    ln -sf ../star "$dir/star"
    sed -i '' "s/^\( *initial_mass *= *\)[0-9.dDeE+-]*/\1${M}d0/" "$dir/inlist_common"
    grep -m1 "initial_mass" "$dir/inlist_common"

    (cd "$dir" && ./rn) 2>&1 | tee "$dir/run.log"

    if [ ! -f "$dir/final.mod" ]; then
        echo "*** $tag failed: no final.mod (see $dir/run.log)"
        continue
    fi
    cp "$dir/final.mod" "$here/../co_wd_$tag.mod"
    echo "WD mass: $(grep -m1 'M/Msun' "$dir/final.mod")"
    (cd "$here/.." && ./setup_cooling.sh "$tag")
done
