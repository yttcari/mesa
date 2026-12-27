"""Structure of the starting white dwarf (co_wd_settled.mod): composition, T, rho vs depth.

usage: python3 report/plot_wd_profile.py [model.mod] [out.png]
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MSUN, RSUN = 1.989e33, 6.957e10
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]   # fixed categorical order
INK, INK2, GRID = "#1f1f1e", "#5f5e57", "#e4e3de"


def read_mod(path):
    lines = open(path).read().replace("D", "e").splitlines()
    hdr = {}
    for l in lines:
        p = l.split()
        if len(p) >= 2 and p[0] in ("M/Msun", "Teff", "star_age"):
            hdr[p[0]] = float(p[1])
    i = next(k for k, l in enumerate(lines) if l.split()[:1] == ["lnd"])
    cols = lines[i].split()
    rows = []
    for l in lines[i + 1:]:
        p = l.split()
        if len(p) != len(cols) + 1:
            break
        rows.append([float(x) for x in p[1:]])
    d = np.array(rows)
    return hdr, {n: d[:, j] for j, n in enumerate(cols)}


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "co_wd_settled.mod"
    out = sys.argv[2] if len(sys.argv) > 2 else "report/fig_wd_profile.png"
    hdr, c = read_mod(path)
    M = hdr["M/Msun"]
    # cell k: dq = mass fraction; mass exterior to the cell's outer edge = cumulative sum from surface
    q_out = np.cumsum(c["dq"]) - c["dq"]            # fraction of mass above the cell (surface first)
    x = np.log10(q_out + 0.5 * c["dq"])   # log(1 - m/M) at cell centre
    logT, logrho = c["lnT"] / np.log(10), c["lnd"] / np.log(10)
    R = np.exp(c["lnR"][0]) / RSUN
    logg = np.log10(6.674e-8 * M * MSUN / (R * RSUN) ** 2)

    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                         "axes.spines.right": False})
    fig, ax = plt.subplots(3, 1, figsize=(7, 8.2), sharex=True, constrained_layout=True,
                           gridspec_kw=dict(height_ratios=[1.3, 1, 1]))

    species = [("o16", "$^{16}$O"), ("c12", "$^{12}$C"), ("he4", "$^{4}$He"), ("h1", "$^{1}$H"), ("ne22", "$^{22}$Ne")]
    for (s, lab), col in zip(species, SERIES):
        ax[0].plot(x, c[s], color=col, lw=2, label=lab)
    ax[0].set_ylabel("mass fraction")
    ax[0].set_ylim(-0.02, 1.05)
    ax[0].legend(ncol=5, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=9)
    # direct labels on the layers that matter
    for xs, ys, t in ((-0.75, 0.88, "C/O core"), (-3.5, 0.85, "He layer"), (-7.5, 0.85, "H layer")):
        ax[0].text(xs, ys, t, color=INK2, fontsize=9, ha="center")

    ax[1].plot(x, logT, color=SERIES[0], lw=2)
    ax[1].set_ylabel(r"log $T$ [K]")
    ax[2].plot(x, logrho, color=SERIES[0], lw=2)
    ax[2].set_ylabel(r"log $\rho$ [g cm$^{-3}$]")
    ax[2].set_xlabel(r"log$(1-m/M)$    (centre $\leftarrow$  $\rightarrow$ surface)")
    ax[2].invert_xaxis()
    ax[2].set_xlim(0.05, x.min())
    for a in ax:
        a.grid(True, color=GRID, lw=0.6)
        a.set_axisbelow(True)
    ax[1].text(0.98, 0.88, f"centre: log $T_c$ = {logT[-1]:.2f}", transform=ax[1].transAxes, ha="right", color=INK2, fontsize=9)
    ax[2].text(0.98, 0.88, rf"centre: log $\rho_c$ = {logrho[-1]:.2f}", transform=ax[2].transAxes, ha="right", color=INK2, fontsize=9)

    fig.suptitle(f"Starting white dwarf: {M:.3f} M$_\\odot$, $T_\\mathrm{{eff}}$ = {hdr['Teff']:,.0f} K, "
                 f"R = {R:.4f} R$_\\odot$, log g = {logg:.2f}", color=INK, fontsize=11)
    fig.savefig(out, dpi=200)
    print("wrote", out)


if __name__ == "__main__":
    main()
