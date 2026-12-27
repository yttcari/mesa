"""
$ python plot_seismology.py [LOGS_dir ...]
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


runs = sys.argv[1:] or ["LOGS", "LOGS_nopbh"]
P = 215.0

info = {}
for log_dir in runs:
    h = mr.MesaData(f"{log_dir}/history.data")
    pbh = "log_extra_L" in h.bulk_names and np.any(h.log_extra_L > -50)
    info[log_dir] = (round(h.star_mass[0], 2), pbh)
colour = {m: f"C{i}" for i, m in enumerate(sorted({m for m, _ in info.values()}))}

fig, ax = plt.subplots(figsize=(7, 5), constrained_layout=True)
for log_dir, (M, pbh) in info.items():
    teff, lo = pdot_track(log_dir, P, a=0.5)
    _, hi = pdot_track(log_dir, P, a=1.0)
    label = f"{M:.2f} $M_\\odot$, " + ("PBHs" if pbh else "no PBHs")
    ax.fill_between(teff, lo, hi, color=colour[M], alpha=0.35 if pbh else 0.15,
                    hatch=None if pbh else "//", label=label)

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
