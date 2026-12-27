"""Compare the MESA cooling track(s) with MWDD white dwarfs of the same mass.

$  python plot_vs_data.py [LOGS_dir[:label] ...]   (default: LOGS, LOGS_nopbh if present)
   e.g. python plot_vs_data.py LOGS_nopbh:"N=0" LOGS:"N=1e13" LOGS_N7e11:"N=7e11"

The MESA model starts from a pre-cooled settled WD (co_wd_settled.mod), so its
star_age has an arbitrary zero point. We shift it so the first MESA model sits on
the Montreal (Bedard+2020) track of the same mass at the same Teff.
Only catalog stars with |M - M_MESA| < DM are plotted.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DM = 0.03  # mass window [Msun]
SEQ_MASSES = np.arange(20, 135, 5) / 100

args = sys.argv[1:] or ["LOGS", "LOGS_nopbh"]
labels = {a.split(":", 1)[0]: (a.split(":", 1)[1] if ":" in a else None) for a in args}
runs = [d for d in labels if os.path.exists(os.path.join(HERE, d, "history.data"))]
T_COOLEST = 4112  # coolest well-measured MWDD WD within 0.03 Msun of 0.61 (Gaia DR2 3259405227298444544)


def read_seq(m, env="thick"):
    fn = os.path.join(ROOT, "seq", f"seq_{int(round(m * 100)):03d}_{env}.txt")
    lines = [l for l in open(fn) if l.strip() and not l.startswith("=")]
    cols = lines[0].lstrip().lstrip("#").split() + lines[1].split() + lines[2].split()
    vals = np.array(" ".join(lines[3:]).split(), float).reshape(-1, len(cols))
    s = pd.DataFrame(vals, columns=cols)
    return s[s.Age > 0]


def montreal_track(M, env="thick"):
    """Montreal track interpolated in mass: returns (age [yr], Teff) on a common log-Teff grid."""
    j = np.clip(np.searchsorted(SEQ_MASSES, M), 1, len(SEQ_MASSES) - 1)
    m0, m1 = SEQ_MASSES[j - 1], SEQ_MASSES[j]
    w = (M - m0) / (m1 - m0)
    s0, s1 = read_seq(m0, env), read_seq(m1, env)
    lo = max(s0.Teff.min(), s1.Teff.min())
    hi = min(s0.Teff.max(), s1.Teff.max())
    lt = np.linspace(np.log10(lo), np.log10(hi), 600)

    def la(s):  # log age as function of log Teff (Teff decreasing with age)
        x, y = np.log10(s.Teff.values)[::-1], np.log10(s.Age.values)[::-1]
        keep = np.r_[True, np.diff(x) > 0]
        return np.interp(lt, x[keep], y[keep])

    return 10 ** ((1 - w) * la(s0) + w * la(s1)), 10 ** lt


def load_mesa(d):
    h = np.genfromtxt(os.path.join(HERE, d, "history.data"), skip_header=5, names=True)
    pbh = "log_extra_L" in h.dtype.names and np.any(h["log_extra_L"] > -50)
    return h, float(h["star_mass"][0]), pbh


cat = pd.read_csv(os.path.join(ROOT, "MWDD-export.csv")).dropna(subset=["teff", "mass", "age"])
cat = cat[cat.age > 0]

fig, ax = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)


def log_interp(x, xp, fp):
    """interpolate fp(xp) at x in log-log space, NaN outside the range"""
    o = np.argsort(xp)
    return 10 ** np.interp(np.log10(x), np.log10(xp[o]), np.log10(fp[o]), left=np.nan, right=np.nan)


for i, d in enumerate(runs):
    h, M, pbh = load_mesa(d)
    t_mon, T_mon = montreal_track(M)
    T0 = 10 ** h["log_Teff"][0]
    t0 = np.interp(np.log10(T0), np.log10(T_mon), t_mon)  # Montreal age at MESA's start Teff
    age = h["star_age"] - h["star_age"][0] + t0
    T_mesa = 10 ** h["log_Teff"]
    lbl = f"MESA {M:.3f} $M_\\odot$, " + (labels[d] or ("PBHs" if pbh else "no PBHs"))

    s = cat[abs(cat.mass - M) < DM]
    t_s = s.age.values * 1e9
    if i == 0:
        ax[0].scatter(t_s, s.teff, s=3, c="0.6", alpha=0.5,
                      label=f"MWDD, {M - DM:.2f}–{M + DM:.2f} $M_\\odot$ (n={len(s)})")
        ax[0].plot(t_mon, T_mon, "k--", lw=1.2, label=f"Montreal thick-H, {M:.3f} $M_\\odot$")
        ax[1].scatter(t_s, np.log10(s.teff / log_interp(t_s, t_mon, T_mon)), s=3, c="0.6", alpha=0.5,
                      label="MWDD")
        ax[1].axhline(0, color="k", ls="--", lw=1.2, label="Montreal")
        ax[0].axhline(T_COOLEST, color="r", ls=":", lw=1.2,
                      label=f"coolest observed ({T_COOLEST} K)")
    ax[0].plot(age, T_mesa, f"C{i}-", lw=2, label=lbl)
    ax[1].plot(age, np.log10(T_mesa / log_interp(age, t_mon, T_mon)), f"C{i}-", lw=2, label=lbl)

    r = np.log10(s.teff.values / log_interp(t_s, age, T_mesa))
    print(f"{d}: M={M:.3f}, age offset t0={t0:.3g} yr, n={len(s)}, "
          f"median log(Teff_obs/Teff_MESA)={np.nanmedian(r):+.3f}  "
          f"(ages > 2 Gyr: {np.nanmedian(r[t_s > 2e9]):+.3f}, n={np.sum(t_s > 2e9)})")

ax[0].set(xscale="log", yscale="log", xlim=(1e5, 2e10), xlabel="Cooling age (yr)",
          ylabel=r"$T_{\rm eff}$ (K)", title="Cooling curve vs data")
ax[1].set(xscale="log", xlim=(1e5, 2e10), ylim=(-0.4, 0.4), xlabel="Cooling age (yr)",
          ylabel=r"$\log_{10}(T_{\rm eff}/T_{\rm eff,Montreal})$", title="Relative to Montreal track")
ax[0].legend(fontsize=8)
ax[1].legend(fontsize=8)
out = os.path.join(HERE, os.environ.get("OUT", "cooling_vs_data.png"))
fig.savefig(out, dpi=150)
print("saved", out)
