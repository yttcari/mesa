#!/usr/bin/env bash
# usage: ./setup_cooling.sh M4.0   (copies inlist_project, needs co_wd_M4.0.mod)

set -e
cd "$(dirname "$0")"
tag=$1
[ -n "$tag" ] || { sed -n '2p' "$0"; exit 1; }
[ -f "co_wd_$tag.mod" ] || echo "warning: co_wd_$tag.mod does not exist yet"

make_pair () {   # suffix, project inlist, N
    sed -e "s/^load_model_filename *=.*/load_model_filename = 'co_wd_$tag.mod'/" \
        -e "s/^save_model_filename *=.*/save_model_filename = 'wd_final_$tag$1.mod'/" \
        -e "s/^x_ctrl(2) *=[^!]*/x_ctrl(2) = $3 /" \
        -e "/^x_ctrl(2)/a\\
log_directory = 'LOGS_$tag$1'\\
photo_directory = 'photos_$tag$1'
" inlist_project > "$2"
    sed "s/'inlist_project'/'$2'/" inlist > "inlist_$tag$1"
    echo "wrote inlist_$tag$1 -> $2"
}

N=$(sed -n "s/^x_ctrl(2) *= *\([^ !]*\).*/\1/p" inlist_project)
make_pair ""       "inlist_project_$tag"       "$N"
make_pair "_nopbh" "inlist_project_${tag}_noPBH" "0d0"
