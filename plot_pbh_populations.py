"""
$ python plot_pbh_populations.py LOGS [LOGS_other ...]

PBH populations (LOGS/pbh_populations.data, written every x_integer_ctrl(7) models):
  1. dN/dlnM of the PBHs alive at several ages
  2. heat by formation mass at the same ages
  3. heat by location q = m/M at the same ages
  4. total PBH heat (MESA extra_L) against age for every LOGS given; with two runs that
     differ only in the node counts, the bottom panel is their relative difference
     (the quadrature is converged when it stays below ~1%)
Writes pbh_populations.png.
"""
import sys

import matplotlib.pyplot as plt
import mesa_reader as mr
import numpy as np

LSUN = 3.828e33
runs = sys.argv[1:] or ["LOGS"]

d = np.genfromtxt(f"{runs[0]}/pbh_populations.data", names=True)
models = np.unique(d["model"])
snaps = models[np.unique(np.linspace(0, len(models) - 1, 5).astype(int))]

fig, ax = plt.subplots(2, 3, figsize=(16, 9), constrained_layout=True)
for c, m in enumerate(snaps):
    s = d[d["model"] == m]
    label = f"{s['star_age'][0]:.2e} yr"
    nodes = np.unique(s["i"])
    M = np.array([s["M"][s["i"] == i][0] for i in nodes])
    Mf = np.array([s["M_form"][s["i"] == i][0] for i in nodes])
    N = np.array([s["N"][s["i"] == i].sum() for i in nodes])
    L = np.array([s["L"][s["i"] == i].sum() for i in nodes])
    alive = M > 0
    if alive.sum() > 1:
        o = np.argsort(M[alive])
        lnM = np.log(M[alive][o])
        ax[0, 0].plot(M[alive][o], N[alive][o] / np.gradient(lnM), f"C{c}", label=label)
    ax[0, 1].plot(Mf, L / LSUN, f"C{c}", label=label)
    locs = np.unique(s["j"])
    q = np.array([s["q"][s["j"] == j][0] for j in locs])
    ax[0, 2].plot(q, [s["L"][s["j"] == j].sum() / LSUN for j in locs], "o-", color=f"C{c}", ms=3, label=label)

ax[0, 0].set(xscale="log", yscale="log", xlabel="M [g]", ylabel="dN/dlnM", title="PBHs alive")
ax[0, 1].set(xscale="log", yscale="log", xlabel="formation mass [g]", ylabel=r"heat [$L_\odot$]",
             title="heat by formation mass")
ax[0, 2].set(yscale="log", xlabel="q = m/M", ylabel=r"heat [$L_\odot$]", title="heat by location")

hs = [mr.MesaData(f"{r}/history.data") for r in runs]
for c, (r, h) in enumerate(zip(runs, hs)):
    ax[1, 0].plot(h.star_age, h.extra_L, f"C{c}", label=r)
    ax[1, 0].plot(h.star_age, 10**h.log_L, f"C{c}", ls=":", lw=0.8)
ax[1, 0].set(xscale="log", yscale="log", xlabel="age [yr]", ylabel=r"[$L_\odot$]",
             title="PBH heat (solid), star L (dotted)")
if len(hs) > 1:
    t = hs[0].star_age
    for c, (r, h) in enumerate(zip(runs[1:], hs[1:]), start=1):
        ax[1, 1].plot(t, np.interp(t, h.star_age, h.extra_L) / hs[0].extra_L - 1, f"C{c}", label=f"{r} / {runs[0]} - 1")
    ax[1, 1].axhspan(-0.01, 0.01, color="grey", alpha=0.2)
    ax[1, 1].set(xscale="log", xlabel="age [yr]", ylabel="relative difference", title="node convergence")
else:
    ax[1, 1].axis("off")
h = hs[0]
ax[1, 2].plot(h.star_age, h.pbh_number_alive, "C0")
ax[1, 2].set(xscale="log", yscale="log", xlabel="age [yr]", ylabel="PBHs alive", title=runs[0])

for a in ax.flat:
    if a.has_data():
        a.legend(fontsize=7)
fig.savefig("pbh_populations.png", dpi=150)
print("wrote pbh_populations.png")
