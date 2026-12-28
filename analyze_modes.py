"""
$ python analyze_modes.py [LOGS_ref LOGS_dir ...]      (default: LOGS_nopbh LOGS)

g-mode period drift from LOGS/gyre_modes.data (written when x_logical_ctrl(3) = .true.).
The first directory is the reference (N = 0); the others are compared with it mode by
mode (same l and radial order n_pg) at the same Teff.

  Pdot_k = dP_k/dt along each run, at the Teff of each ZZ Ceti with a measured Pdot,
           for the l = 1 mode closest to the observed period
  ratio  = Pdot_k / Pdot_k,ref, against the energy-budget estimate 1 - L_PBH/L
  DPi_1  = slope of P_k against k for l = 1, k = 10-25 (asymptotic period spacing; a fixed
           range, so modes leaving the gyre.in window do not move it)

Writes modes.png and prints the table.
"""
import sys

import matplotlib.pyplot as plt
import mesa_reader as mr
import numpy as np

YR = 3.15576e7
OBSERVED = {
    "G117-B15A": dict(P=215.2, Pdot=5.12e-15, err=0.82e-15, Teff=11630),  # Kepler+ 2021
    "R548":      dict(P=213.1, Pdot=3.3e-15,  err=1.1e-15,  Teff=11990),  # Mukadam+ 2013
}
K_ASYMP = (10, 25)


def load(log_dir):
    d = np.genfromtxt(f"{log_dir}/gyre_modes.data", names=True)
    modes = {}
    for l, n in sorted({(int(a), int(b)) for a, b in zip(d["l"], d["n_pg"])}):
        m = d[(d["l"] == l) & (d["n_pg"] == n)]
        m = m[np.argsort(m["star_age"])]
        if len(m) < 3:
            continue
        modes[l, -n] = dict(Teff=m["Teff"], age=m["star_age"], P=m["period"],
                            Pdot=np.gradient(m["period"], m["star_age"] * YR))
    return modes


def at_teff(mode, key, teff):
    return np.interp(teff, mode["Teff"][::-1], mode[key][::-1], left=np.nan, right=np.nan)


def closest(modes, P, teff):
    ks = [k for l, k in modes if l == 1]
    return ks[np.nanargmin([abs(at_teff(modes[1, k], "P", teff) - P) for k in ks])]


def spacing(modes, teff):
    ks = sorted(k for l, k in modes if l == 1 and K_ASYMP[0] <= k <= K_ASYMP[1])
    P = [at_teff(modes[1, k], "P", teff) for k in ks]
    ok = np.isfinite(P)
    return np.polyfit(np.array(ks)[ok], np.array(P)[ok], 1)[0]


def lpbh_over_l(log_dir, teff):
    h = mr.MesaData(f"{log_dir}/history.data")
    T = 10**h.log_Teff
    return np.interp(teff, T[::-1], (h.extra_L / 10**h.log_L)[::-1])


runs = sys.argv[1:] or ["LOGS_nopbh", "LOGS"]
ref = runs[0]
data = {r: load(r) for r in runs}

print(f"reference: {ref}")
for name, o in OBSERVED.items():
    k = closest(data[ref], o["P"], o["Teff"])
    print(f"\n{name}: Teff = {o['Teff']} K, P = {o['P']} s, Pdot = {o['Pdot']:.2e} +- {o['err']:.1e}"
          f"  ->  l = 1, k = {k}")
    print(f"  {'run':28s} {'P [s]':>8s} {'Pdot [s/s]':>11s} {'ratio':>7s} {'1-Lpbh/L':>9s} "
          f"{'DPi_1 [s]':>9s} {'(Pdot-obs)/err':>15s}")
    Pdot_ref = at_teff(data[ref][1, k], "Pdot", o["Teff"])
    for r in runs:
        P = at_teff(data[r][1, k], "P", o["Teff"])
        Pdot = at_teff(data[r][1, k], "Pdot", o["Teff"])
        print(f"  {r:28s} {P:8.2f} {Pdot:11.3e} {Pdot / Pdot_ref:7.3f} "
              f"{1 - lpbh_over_l(r, o['Teff']):9.3f} {spacing(data[r], o['Teff']):9.3f} "
              f"{(Pdot - o['Pdot']) / o['err']:15.2f}")

fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), constrained_layout=True)
o = OBSERVED["G117-B15A"]
for i, r in enumerate(runs):
    c = f"C{i}"
    k = closest(data[r], o["P"], o["Teff"])
    m = data[r][1, k]
    ax[0].plot(m["Teff"], m["Pdot"], c, label=f"{r} (l=1, k={k})")
    ks = sorted(k for l, k in data[r] if l == 1)
    ratio = [at_teff(data[r][1, k], "Pdot", o["Teff"]) / at_teff(data[ref][1, k], "Pdot", o["Teff"])
             if (1, k) in data[ref] else np.nan for k in ks]
    ax[1].plot([at_teff(data[r][1, k], "P", o["Teff"]) for k in ks], ratio, "o-", color=c, ms=3, label=r)
    teff = np.linspace(min(m["Teff"]), max(m["Teff"]), 40)
    ax[2].plot(teff, [spacing(data[r], t) for t in teff], c, label=r)
for (name, ob), mk in zip(OBSERVED.items(), ["o", "s"]):
    ax[0].errorbar(ob["Teff"], ob["Pdot"], yerr=ob["err"], fmt=mk, color="k", capsize=3, label=name)

ax[0].set(xlim=(13000, 10000), yscale="log", xlabel=r"$T_\mathrm{eff}$ [K]",
          ylabel=r"$\dot P$ [s/s]", title="mode closest to 215 s")
ax[1].axhline(1, color="grey", lw=0.8)
ax[1].set(xlabel=f"P [s] at {o['Teff']} K", ylabel=r"$\dot P_k/\dot P_{k,\mathrm{ref}}$",
          title=f"l = 1, mode by mode at {o['Teff']} K")
ax[2].set(xlim=(13000, 10000), xlabel=r"$T_\mathrm{eff}$ [K]", ylabel=r"$\Delta\Pi_1$ [s]",
          title=f"asymptotic spacing (k = {K_ASYMP[0]}–{K_ASYMP[1]})")
for a in ax:
    a.legend(fontsize=8)
fig.savefig("modes.png", dpi=150)
print("\nwrote modes.png")
