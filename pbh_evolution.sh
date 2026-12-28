#!/usr/bin/env bash
# usage: nohup ./pbh_evolution.sh [threads per run] [max_age yr] > pbh_evolution.log 2>&1 &
#        defaults: 2 threads, 1.38d10 yr
#
# Time evolution of the PBH mass in a cooling 0.611 Msun WD. Seven runs in parallel in
# sibling folders ../ev_<name>/, N = 1e12 PBHs of 5e14 g at the centre unless stated:
#   N0                 no PBHs (reference)
#   fixed              mass held at 5e14 g (old model)
#   hawking            Hawking evaporation, WD born at cosmic time 0
#   hawking_born10Gyr  same PBHs, WD born 1e10 yr after formation (lighter at birth)
#   hawking_3e14       3e14 g: evaporates during the cooling (~2.4 Gyr)
#   bondi              Hawking + Bondi accretion (lambda = 1), no accretion heat
#   bondi_heat         Hawking + Bondi, accretion heat eps = 0.1
# Floor stop and GYRE off, heat spread over the inner 0.01 Msun. Results in ../ev_results/:
#   status.txt, summary.txt, evolution.png
cd "$(dirname "$0")"
here=$PWD
threads=${1:-2}
max_age=${2:-1.38d10}
out="$here/../ev_results"
common="max_age=$max_age x_logical_ctrl(1)=.false. x_logical_ctrl(3)=.false. x_ctrl(3)=1d-2 x_ctrl(1)=5d14 x_ctrl(2)=1d12 x_ctrl(6)=0d0 x_ctrl(7)=0d0 x_ctrl(8)=0d0 x_integer_ctrl(2)=0 x_integer_ctrl(5)=0 x_integer_ctrl(7)=0 x_logical_ctrl(2)=.true. pgstar_flag=.false."
runs=("N0 x_ctrl(2)=0d0"
      "fixed x_logical_ctrl(2)=.false."
      "hawking"
      "hawking_born10Gyr x_ctrl(6)=1d10"
      "hawking_3e14 x_ctrl(1)=3d14"
      "bondi x_ctrl(7)=1d0"
      "bondi_heat x_ctrl(7)=1d0 x_ctrl(8)=1d-1")

. ./paths.env
[ -n "$MESASDK_ROOT" ] && . "$MESASDK_ROOT/bin/mesasdk_init.sh"
./set_paths.sh
[ star -nt src/run_star_extras.f90 ] || ./mk > mk.log 2>&1 || { echo "build failed, see mk.log"; exit 1; }

echo "runs  $(date '+%F %T')  ($threads threads each, max_age $max_age)"
for r in "${runs[@]}"; do
    set -- $r
    name=$1; shift
    d="$here/../ev_$name"
    rm -rf "$d"; mkdir -p "$d"
    cp star inlist inlist_paths inlist_pgstar history_columns.list profile_columns.list gyre.in co_wd_settled.mod "$d"/
    args=()
    for kv in $common "$@"; do
        args+=(-e "s|^${kv%%=*} *=[^!]*|${kv%%=*} = ${kv#*=} |")
    done
    sed "${args[@]}" inlist_project > "$d/inlist_project"
    (cd "$d" && OMP_NUM_THREADS=$threads ./star > run.log 2>&1) &
    echo "  ev_$name  $*  pid $!"
done
wait
echo "runs done  $(date '+%F %T')"

mkdir -p "$out"
cd "$out"
logs=""
for r in "${runs[@]}"; do
    set -- $r
    printf '%-18s %s\n' "$1" "$(grep -h 'termination code' "$here/../ev_$1/run.log" | tail -n 1)"
done | tee status.txt
for r in "${runs[@]}"; do set -- $r; logs="$logs ../ev_$1/LOGS"; done

MPLBACKEND=Agg python - $logs > summary.txt <<'EOF'
import sys
import matplotlib.pyplot as plt
import mesa_reader as mr
import numpy as np

runs = sys.argv[1:]
h = {r: mr.MesaData(f"{r}/history.data") for r in runs}
ref = h[runs[0]]
name = lambda r: r.split("/")[-2].replace("ev_", "", 1)

print(f"{'run':18s} {'age_end':>10s} {'Teff_end':>9s} {'logL_end':>9s} {'M_pbh_end':>10s} "
      f"{'evaporated':>11s} {'max heat':>10s} {'at age':>10s} {'dTeff@1Gyr':>10s} {'dTeff@5Gyr':>10s}")
for r in runs:
    d = h[r]
    T = 10**d.log_Teff
    Tref = lambda t: np.interp(t, ref.star_age, 10**ref.log_Teff, right=np.nan)
    gone = d.star_age[(d.pbh_mass <= 0) & (d.star_age > d.star_age[0])] if r != runs[0] else []
    i = d.extra_L.argmax()
    dT = [np.interp(t, d.star_age, T, right=np.nan) - Tref(t) for t in (1e9, 5e9)]
    print(f"{name(r):18s} {d.star_age[-1]:10.3e} {T[-1]:9.0f} {d.log_L[-1]:9.3f} {d.pbh_mass[-1]:10.3e} "
          f"{(f'{gone[0]:.3e}' if len(gone) else '-'):>11s} {d.extra_L[i]:10.3e} {d.star_age[i]:10.3e} "
          f"{dT[0]:10.0f} {dT[1]:10.0f}")

fig, ax = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
for c, r in enumerate(runs):
    d = h[r]
    kw = dict(color=f"C{c}", label=name(r))
    ax[0, 0].plot(d.star_age, 10**d.log_L, **kw)
    ax[0, 0].plot(d.star_age, np.where(d.extra_L > 0, d.extra_L, np.nan), color=f"C{c}", ls="--", lw=0.8)
    ax[1, 0].plot(d.star_age, 10**d.log_Teff, **kw)
    if r != runs[0]:
        ax[0, 1].plot(d.star_age, np.where(d.pbh_mass > 0, d.pbh_mass, np.nan), **kw)
        ax[1, 1].plot(d.star_age, 10**d.log_Teff - np.interp(d.star_age, ref.star_age, 10**ref.log_Teff), **kw)
ax[0, 0].set(xscale="log", yscale="log", xlabel="cooling age [yr]", ylabel=r"$L$ [$L_\odot$]",
             title="star (solid), PBH heat (dashed)")
ax[0, 1].set(xscale="log", yscale="log", xlabel="cooling age [yr]", ylabel="PBH mass [g]", title="PBH mass")
ax[1, 0].set(xscale="log", xlabel="cooling age [yr]", ylabel=r"$T_\mathrm{eff}$ [K]", title="cooling track")
ax[1, 1].axhline(0, color="grey", lw=0.8)
ax[1, 1].set(xscale="log", xlabel="cooling age [yr]", ylabel=r"$\Delta T_\mathrm{eff}$ [K]",
             title=f"difference from {name(runs[0])} at the same age")
for a in ax.flat:
    a.legend(fontsize=7)
fig.savefig("evolution.png", dpi=150)
EOF
cat summary.txt
echo "done  $(date '+%F %T')  results in $out"
