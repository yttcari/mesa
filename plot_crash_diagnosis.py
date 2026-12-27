"""Why low-N PBH runs crash: central coupling Gamma and central T vs age for every run.
$  python plot_crash_diagnosis.py      ->  crash_diagnosis.png
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = [  # (dir, label, colour, linestyle)
    ("LOGS_nopbh",           "N=0",                         "k",   "-"),
    ("runs/obs_N1e10/LOGS",  "N=1e10, point deposition",    "C0",  "-"),
    ("runs/obs_N1e11/LOGS",  "N=1e11, point deposition",    "C1",  "-"),
    ("LOGS_N7e11_pointdep",  "N=7e11, point deposition",    "C2",  "-"),
    ("runs/obs_N1e12/LOGS",  "N=1e12, point deposition",    "C3",  "-"),
    ("LOGS",                 "N=1e13, point deposition",    "C4",  "-"),
    ("LOGS_N7e11",           "N=7e11, spread over 0.01 Msun", "C2", "--"),
]

fig, ax = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
for d, lbl, c, ls in RUNS:
    f = os.path.join(HERE, d, "history.data")
    if not os.path.exists(f):
        continue
    h = np.genfromtxt(f, skip_header=5, names=True)
    t = h["star_age"]
    m = t > 1e7
    crashed = h["star_age"][-1] < 1.3e10 and d != "LOGS_N7e11"
    running = d == "LOGS_N7e11" and h["star_age"][-1] < 1.3e10
    lab = lbl + (" — CRASHED" if crashed else " (still running)" if running else "")
    lw = 2.5 if ls == "--" else 1.6
    ax[0].plot(t[m], h["center_gamma"][m], ls, color=c, lw=lw, label=lab)
    ax[1].plot(t[m], h["log_center_T"][m], ls, color=c, lw=lw, label=lab)
    if crashed:
        ax[0].plot(t[-1], h["center_gamma"][-1], "x", color=c, ms=11, mew=2.5)
        ax[1].plot(t[-1], h["log_center_T"][-1], "x", color=c, ms=11, mew=2.5)

ax[0].axhspan(175, 230, color="0.85", zorder=0, label=r"C/O freezing range, $\Gamma\approx175$–230")
ax[0].axhline(209, color="r", ls=":", lw=1.2, label=r"all point-deposition crashes, $\Gamma_c\approx209$")
ax[0].set(xscale="log", yscale="log", ylim=(20, 3000), xlabel="Age (yr)",
          ylabel=r"Central coupling $\Gamma_c$", title="Central $\\Gamma$: crashes happen at onset of crystallization")
ax[1].axhline(6.583, color="r", ls=":", lw=1.2, label=r"crash point, $\log T_c=6.583$")
ax[1].set(xscale="log", xlabel="Age (yr)", ylabel=r"$\log T_c$ (K)",
          title="Central temperature: N=1e13 never cools to the crash point")
ax[0].legend(fontsize=7.5, loc="upper left")
ax[1].legend(fontsize=7.5, loc="lower left")
out = os.path.join(HERE, "crash_diagnosis.png")
fig.savefig(out, dpi=150)
print("saved", out)
