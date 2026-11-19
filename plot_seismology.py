"""
$ python plot_seismology.py LOGS_with_pbh LOGS_without_pbh
"""
import sys

import matplotlib.pyplot as plt
import mesa_reader as mr
import numpy as np

YR = 3.15576e7

# (Bergeron et al. 2004)
OBSERVED = {
    "G117-B15A": dict(P=215.2, Pdot=5.12e-15, err=0.82e-15, Teff=11630, dTeff=200),  # Kepler+ 2021
    "R548":      dict(P=213.1, Pdot=3.3e-15,  err=1.1e-15,  Teff=11990, dTeff=200),  # Mukadam+ 2013
}


def pdot_track(log_dir, P, a):
    h = mr.MesaData(f"{log_dir}/history.data")
    t = h.star_age * YR
    lnT = h.log_center_T * np.log(10)
    lnR = h.log_R * np.log(10)
    keep = np.r_[True, np.diff(t) > 0]
    t, lnT, lnR = t[keep], lnT[keep], lnR[keep]
    dlnP = -a * np.gradient(lnT, t) + np.gradient(lnR, t)
    return 10**h.log_Teff[keep], P * dlnP


runs = sys.argv[1:] or ["LOGS"]
labels = ["with PBHs", "no PBHs"]
P = 215.0

fig, ax = plt.subplots(figsize=(7, 5), constrained_layout=True)
for log_dir, label, color in zip(runs, labels, ["C3", "C0"]):
    teff, lo = pdot_track(log_dir, P, a=0.5)
    _, hi = pdot_track(log_dir, P, a=1.0)
    ax.fill_between(teff, lo, hi, color=color, alpha=0.3, label=f"model, {label}")

for (name, o), marker in zip(OBSERVED.items(), ["o", "s"]):
    ax.errorbar(o["Teff"], o["Pdot"], xerr=o["dTeff"], yerr=o["err"],
                fmt=marker, color="k", capsize=3, label=name)

ax.set_xlim(13000, 10500)
ax.set_yscale("log")
ax.set_xlabel(r"$T_\mathrm{eff}$ [K]")
ax.set_ylabel(r"$\dot P$ [s/s]  for $P \approx 215$ s")
ax.set_title("ZZ Ceti period drift: model vs observed")
ax.legend()
fig.savefig("seismology.png", dpi=150)
plt.show()
