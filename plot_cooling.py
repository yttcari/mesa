"""
$  python plot_cooling.py [LOGS_with_pbh] [LOGS_without_pbh]
"""
import os
import sys

import matplotlib.pyplot as plt
import mesa_reader as mr
import numpy as np

runs = sys.argv[1:] or ["LOGS", "LOGS_nopbh"]
runs = [d for d in runs if os.path.exists(f"{d}/history.data")]
labels = ["with PBHs", "no PBHs"]

fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
ax_L, ax_T, ax_Tc, ax_HR = axes.flat

for log_dir, label, color in zip(runs, labels, ["C3", "C0"]):
    h = mr.MesaData(f"{log_dir}/history.data")
    age = np.where(h.star_age > 0, h.star_age, np.nan)  # avoid log(0)

    ax_L.plot(age, h.log_L, color=color, label=label)
    ax_T.plot(age, 10**h.log_Teff, color=color, label=label)
    ax_Tc.plot(age, h.log_center_T, color=color, label=label)
    ax_HR.plot(h.log_Teff, h.log_L, color=color, label=label)

    # same-age markers
    for t, tag in [(1e8, "0.1 Gyr"), (1e9, "1 Gyr"), (3e9, "3 Gyr"), (1e10, "10 Gyr")]:
        if t <= h.star_age[-1]:
            x = np.interp(t, h.star_age, h.log_Teff)
            y = np.interp(t, h.star_age, h.log_L)
            ax_HR.plot(x, y, "o", ms=6, color=color, mec="k", zorder=3)
            ax_HR.annotate(tag, (x, y), fontsize=7,
                           xytext=(5, -10 if color == "C3" else 5), textcoords="offset points",
                           color=color)

    # PBH heating level (MESA's extra_L; older runs used log_L_pbh_Lsun)
    for col in ("log_extra_L", "log_L_pbh_Lsun"):
        if col in h.bulk_names and np.any(h.data(col) > -50):
            ax_L.plot(age, h.data(col), "--", color=color, label=r"$L_\mathrm{PBH}$")
            break

for ax in (ax_L, ax_T, ax_Tc):
    ax.set_xscale("log")
    ax.set_xlabel("Cooling age [yr]")
    ax.legend()

ax_L.set_ylabel(r"$\log_{10}(L/L_\odot)$")
ax_L.set_title("Luminosity")
ax_T.set_yscale("log")
ax_T.set_ylabel(r"$T_\mathrm{eff}$ [K]")
ax_T.set_title("Effective temperature")
ax_Tc.set_ylabel(r"$\log_{10}(T_c$ / K$)$")
ax_Tc.set_title("Central temperature")
ax_HR.invert_xaxis()
ax_HR.set_xlabel(r"$\log_{10}(T_\mathrm{eff}$ / K$)$")
ax_HR.set_ylabel(r"$\log_{10}(L/L_\odot)$")
ax_HR.set_title("HR track")
ax_HR.legend()

fig.suptitle("White dwarf cooling history")
fig.savefig("cooling_history.png", dpi=150)
plt.show()
