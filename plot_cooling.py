"""
$  python plot_cooling.py [LOGS_dir ...]
"""
import os
import sys

import matplotlib.pyplot as plt
import mesa_reader as mr
import numpy as np

runs = sys.argv[1:] or ["LOGS", "LOGS_nopbh"]
runs = [d for d in runs if os.path.exists(f"{d}/history.data")]


def load(log_dir):
    h = mr.MesaData(f"{log_dir}/history.data")
    pbh = "log_extra_L" in h.bulk_names and np.any(h.log_extra_L > -50)
    return h, round(h.star_mass[0], 2), pbh


data = [(d, *load(d)) for d in runs]
masses = sorted({m for _, _, m, _ in data})
colour = {m: f"C{i}" for i, m in enumerate(masses)}

fig_L, ax_L = plt.subplots(figsize=(6, 4.5), constrained_layout=True)
fig_T, ax_T = plt.subplots(figsize=(6, 4.5), constrained_layout=True)
fig_Tc, ax_Tc = plt.subplots(figsize=(6, 4.5), constrained_layout=True)
fig_HR, ax_HR = plt.subplots(figsize=(6, 4.5), constrained_layout=True)
floor_drawn = False

for log_dir, h, M, pbh in data:
    c, ls = colour[M], "-" if pbh else "--"
    label = f"{M:.2f} $M_\\odot$, " + ("PBHs" if pbh else "no PBHs")
    age = np.where(h.star_age > 0, h.star_age, np.nan)

    ax_L.plot(age, h.log_L, ls, color=c, label=label)
    ax_T.plot(age, 10**h.log_Teff, ls, color=c, label=label)
    ax_Tc.plot(age, h.log_center_T, ls, color=c, label=label)
    ax_HR.plot(h.log_Teff, h.log_L, ls, color=c, label=label)

    for t, tag in [(1e8, "0.1"), (1e9, "1"), (3e9, "3"), (1e10, "10 Gyr")]:
        if t <= h.star_age[-1]:
            x = np.interp(t, h.star_age, h.log_Teff)
            y = np.interp(t, h.star_age, h.log_L)
            ax_HR.plot(x, y, "o" if pbh else "s", ms=5, color=c, mec="k", zorder=3)
            if len(data) <= 2:
                ax_HR.annotate(tag, (x, y), fontsize=7, color=c,
                               xytext=(5, -10 if pbh else 5), textcoords="offset points")

    if pbh and not floor_drawn:
        ax_L.plot(age, h.log_extra_L, ":", color="k", label=r"$L_\mathrm{PBH}$")
        floor_drawn = True

for ax in (ax_L, ax_T, ax_Tc):
    ax.set_xscale("log")
    ax.set_xlabel("Cooling age [yr]")

for ax in (ax_L, ax_T, ax_Tc, ax_HR):
    ax.legend(fontsize=8)

ax_L.set_ylabel(r"$\log_{10}(L/L_\odot)$")
ax_L.set_title("White dwarf luminosity")

ax_T.set_yscale("log")
ax_T.set_ylabel(r"$T_\mathrm{eff}$ [K]")
ax_T.set_title("White dwarf effective temperature")

ax_Tc.set_ylabel(r"$\log_{10}(T_c$ / K$)$")
ax_Tc.set_title("White dwarf central temperature")

ax_HR.invert_xaxis()
ax_HR.set_xlabel(r"$\log_{10}(T_\mathrm{eff}$ / K$)$")
ax_HR.set_ylabel(r"$\log_{10}(L/L_\odot)$")
ax_HR.set_title("White dwarf HR track (markers: 0.1, 1, 3, 10 Gyr)")

fig_L.savefig("img/cooling_luminosity.png", dpi=150)
fig_L.savefig("img/cooling_luminosity.pgf", dpi=150)
fig_T.savefig("img/cooling_teff.png", dpi=150)
fig_T.savefig("img/cooling_teff.pgf", dpi=150)
fig_Tc.savefig("img/cooling_tcenter.png", dpi=150)
fig_Tc.savefig("img/cooling_tcenter.pgf", dpi=150)
fig_HR.savefig("img/cooling_hr.png", dpi=150)
fig_HR.savefig("img/cooling_hr.pgf", dpi=150)
plt.show()