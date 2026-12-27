"""
Which observables of a single white dwarf change when PBHs heat its centre, and which do not?

Compares every runs/obs_N<N> track with the N=0 track (same 0.61 Msun WD):
  SIGNATURES (time-domain / age-sensitive): luminosity floor, Teff at 13.8 Gyr,
      cooling age vs true age, ZZ Ceti Pdot, crystallization onset age.
  NULL TESTS (snapshot at fixed Teff): log g, radius, L (HR-diagram position),
      g-mode period spacing, crystallized fraction.
Each difference is divided by a typical observational precision (PREC below, edit
it to match the data you compare to). |difference| / precision > 1 => detectable.
"""
import argparse, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

T_UNIV = 1.38e10
TSUN = 5772.0
# typical 1-sigma observational precisions (assumptions; edit as needed)
PREC = {
    "log_g":    (0.05, "dex", "spectroscopic log g"),
    "R":        (0.03, "frac", "Gaia parallax + photometry radius"),
    "log_L":    (0.03, "dex", "luminosity at given Teff (HR-diagram position)"),
    "delta_Pg": (0.01, "frac", "asteroseismic l=1 period spacing"),
    "crystal":  (0.10, "abs", "asteroseismic crystallized mass fraction"),
    "Pdot":     (0.16, "frac", "ZZ Ceti Pdot (G117-B15A: 0.82/5.12)"),
    "age":      (0.10, "frac", "independent total age (wide binary / cluster)"),
}
ZZ = dict(name="G117-B15A", Teff=11630, Pdot=5.12e-15, err=0.82e-15)
COOLEST_WD_TEFF = 3050.0   # WD J2147-4035 (Elms+2022) - verify before quoting


def read_history(path, N_from_dir=None):
    with open(path) as f:
        f.readline(); hn = f.readline().split(); hv = f.readline().split()   # header names / values
        f.readline(); f.readline()
        names = f.readline().split()
    d = np.atleast_2d(np.loadtxt(path, skiprows=6))
    h = {n: d[:, i] for i, n in enumerate(names)}
    # drop backed-up / repeated models: keep strictly increasing age
    keep = np.r_[True, np.diff(h["star_age"]) > 0]
    keep &= h["star_age"] >= np.maximum.accumulate(h["star_age"])
    h = {k: v[keep] for k, v in h.items()}
    hdr = dict(zip(hn, hv))
    h["_N"] = float(hdr.get("pbh_number", "nan").replace("D", "e").replace("d", "e"))
    if not np.isfinite(h["_N"]):          # older runs: take N from the directory name obs_N<N>
        h["_N"] = N_from_dir if N_from_dir is not None else (1.0 if np.any(h["extra_L"] > 0) else 0.0)
    h["_Mpbh"] = float(hdr.get("pbh_mass_g", "0").replace("D", "e").replace("d", "e"))
    h["Teff"] = 10 ** h["log_Teff"]
    h["R"] = 10 ** h["log_R"]
    h["ln_Tc"] = h["log_center_T"] * np.log(10)
    h["ln_R"] = h["log_R"] * np.log(10)
    return h


def envelope(x):
    """indices where x drops below every earlier value (monotone cooling)"""
    run = np.minimum.accumulate(x)
    return np.where(np.r_[True, x[1:] < run[:-1]])[0]


def at(h, col, xcol, x0):
    """value of col where xcol (decreasing along the track) equals x0"""
    if col not in h:
        return np.full(np.shape(x0), np.nan)
    i = envelope(h[xcol])
    return np.interp(x0, h[xcol][i][::-1], h[col][i][::-1], left=np.nan, right=np.nan)


def deriv_at(x, y, x0):
    """dy/dx at x0 from a local quadratic fit"""
    for w in (0.04, 0.08, 0.16):
        m = np.abs(x - x0) < w
        if m.sum() >= 7 and x[m].min() < x0 < x[m].max():
            c = np.polyfit(x[m] - x0, y[m], 2)
            return c[1]
    return np.nan


def cooling_rate(h, logT0, a=0.75):
    """d ln P / dt  ~ -a dlnTc/dt + dlnR/dt at log Teff = logT0"""
    i = envelope(h["log_Teff"])
    x = h["log_Teff"][i]
    dtdx = deriv_at(x, h["star_age"][i], logT0)
    dTc = deriv_at(x, h["ln_Tc"][i], logT0)
    dR = deriv_at(x, h["ln_R"][i], logT0)
    return (-a * dTc + dR) / dtdx


def label(N):
    return "no PBHs" if N == 0 else f"N = {N:.0e}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dirs", nargs="+")
    ap.add_argument("--out", default="observables/out")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    def n_of(d):
        b = os.path.basename(os.path.normpath(d))
        try:
            return float(b.split("_N", 1)[1])
        except (IndexError, ValueError):
            return None
    runs = sorted((read_history(os.path.join(d, "LOGS", "history.data"), n_of(d)) for d in a.dirs), key=lambda h: h["_N"])
    ref = [h for h in runs if h["_N"] == 0]
    if not ref:
        raise SystemExit("need the N = 0 run (runs/obs_N0) as reference")
    ref = ref[0]
    pbh = [h for h in runs if h["_N"] > 0]
    cmap = plt.get_cmap("viridis")
    col = {ref["_N"]: "k", **{h["_N"]: cmap(0.1 + 0.75 * k / max(1, len(pbh) - 1)) for k, h in enumerate(pbh)}}
    has_cryst = "crystal_mass_frac" in ref
    has_pg = "delta_Pg" in ref and np.any(ref["delta_Pg"] > 0)

    # ------------------------------------------------ Figure 1: cooling tracks
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    for h in runs:
        c = col[h["_N"]]
        ax[0].plot(h["star_age"], h["log_L"], color=c, label=label(h["_N"]))
        ax[1].plot(h["star_age"], h["Teff"], color=c)
        if h["_N"] > 0:
            ax[0].axhline(np.log10(h["extra_L"][-1]), color=c, ls=":", lw=1)
    ax[1].axhline(COOLEST_WD_TEFF, color="r", ls="--", lw=1, label=f"coolest known WD ~{COOLEST_WD_TEFF:.0f} K")
    for x in ax:
        x.set_xscale("log"); x.set_xlabel("cooling age [yr]"); x.set_xlim(1e6, T_UNIV)
    ax[0].set_ylabel(r"log $L/L_\odot$  (dotted: $L_\mathrm{PBH}$)"); ax[1].set_ylabel(r"$T_\mathrm{eff}$ [K]")
    ax[1].set_yscale("log")
    ax[0].legend(fontsize=8); ax[1].legend(fontsize=8)
    M = ref["star_mass"][0]; Mp = max([h["_Mpbh"] for h in runs] + [0])
    fig.suptitle(f"{M:.2f} Msun WD, M_PBH = {Mp:.0e} g: cooling tracks")
    fig.savefig(os.path.join(a.out, "fig1_cooling_tracks.png"), dpi=150)

    # ------------------------------------------------ signatures
    rows = []   # (observable, N, value, precision, ratio, kind)
    zz_logT = np.log10(np.arange(10500, 13001, 100))
    fig, ax = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    floor_N, floor_T, final_T = [], [], []
    for h in pbh:
        N, c = h["_N"], col[h["_N"]]
        # (a) inferred cooling age (standard model) / true age
        t = h["star_age"]; m = t > 1e7
        t_inf = at(ref, "star_age", "log_L", h["log_L"][m])
        ax[0, 0].plot(t[m], t_inf / t[m], color=c, label=label(N))
        for tq in (1e9, 3e9, 1e10):
            if t[-1] >= tq:
                r = np.interp(np.log10(tq), np.log10(t[m]), t_inf / t[m])
                if np.isfinite(r):
                    rows.append((f"cooling age at true age {tq/1e9:g} Gyr (t_std/t_true)", N, r,
                                 PREC["age"][0], abs(1 - r) / PREC["age"][0], "signature"))
                else:
                    rows.append((f"cooling age at true age {tq/1e9:g} Gyr (t_std/t_true)", N, np.nan,
                                 PREC["age"][0], np.inf, "signature"))
        # (b) Pdot ratio across the ZZ Ceti strip
        ratio = np.array([cooling_rate(h, x) / cooling_rate(ref, x) for x in zz_logT])
        ax[0, 1].plot(10 ** zz_logT, ratio, color=c, marker=".", label=label(N))
        r0 = np.interp(np.log10(ZZ["Teff"]), zz_logT, ratio)
        rows.append((f"Pdot ratio at Teff={ZZ['Teff']} K ({ZZ['name']})", N, r0,
                     PREC["Pdot"][0], abs(1 - r0) / PREC["Pdot"][0], "signature"))
        # (c) crystallization
        if has_cryst:
            ax[1, 0].plot(h["star_age"], h["crystal_mass_frac"], color=c, label=label(N))
            on = h["star_age"][np.argmax(h["crystal_mass_frac"] > 0.01)] if np.any(h["crystal_mass_frac"] > 0.01) else np.nan
            on0 = ref["star_age"][np.argmax(ref["crystal_mass_frac"] > 0.01)] if np.any(ref["crystal_mass_frac"] > 0.01) else np.nan
            rows.append(("crystallization onset age (ratio to no-PBH)", N, on / on0,
                         PREC["age"][0], abs(1 - on / on0) / PREC["age"][0] if np.isfinite(on) else np.inf, "signature"))
        # (d) floor
        L_pbh = h["extra_L"][-1]
        T_floor = at(ref, "Teff", "log_L", np.log10(L_pbh))
        floor_N.append(N); floor_T.append(T_floor); final_T.append(h["Teff"][-1])
        rows.append(("Teff floor [K] (no-PBH Teff at L = L_PBH)", N, T_floor, COOLEST_WD_TEFF,
                     T_floor / COOLEST_WD_TEFF if np.isfinite(T_floor) else 0, "signature"))
    if has_cryst:
        ax[1, 0].plot(ref["star_age"], ref["crystal_mass_frac"], color="k", label="no PBHs")
    ax[0, 0].axhspan(1 - PREC["age"][0], 1 + PREC["age"][0], color="grey", alpha=0.2, label="±10% age precision")
    ax[0, 0].set(xscale="log", yscale="log", xlabel="true cooling age [yr]", ylabel=r"$t_\mathrm{std}(L)/t_\mathrm{true}$",
                 title="(a) age a standard model would infer from L")
    ax[0, 1].axhline(1, color="k", lw=1)
    ax[0, 1].axhspan(1 - PREC["Pdot"][0], 1 + PREC["Pdot"][0], color="grey", alpha=0.2, label=f"{ZZ['name']} ±1σ")
    ax[0, 1].axhspan(1 - 2 * PREC["Pdot"][0], 1 + 2 * PREC["Pdot"][0], color="grey", alpha=0.1, label="±2σ")
    ax[0, 1].axvline(ZZ["Teff"], color="r", ls="--", lw=1)
    ax[0, 1].set(xlabel=r"$T_\mathrm{eff}$ [K]", ylabel=r"$\dot P_\mathrm{PBH}/\dot P_\mathrm{std}$",
                 title="(b) ZZ Ceti period drift, same Teff")
    ax[0, 1].invert_xaxis()
    if not has_cryst:
        ax[1, 0].text(0.5, 0.5, "crystal_mass_frac column missing:\nrerun with the new ./star", ha="center", transform=ax[1, 0].transAxes)
    ax[1, 0].set(xscale="log", xlim=(1e6, T_UNIV), xlabel="cooling age [yr]", ylabel="crystallized mass fraction",
                 title="(c) crystallization vs age" + ("" if has_cryst else " (column missing: rerun)"))
    ax[1, 1].loglog(floor_N, floor_T, "o-", color="C3", label="Teff floor (asymptotic)")
    ax[1, 1].loglog(floor_N, final_T, "s--", color="C0", label="Teff at end of run")
    ax[1, 1].axhline(ref["Teff"][-1], color="k", lw=1, label="no PBHs, end of run")
    ax[1, 1].axhline(COOLEST_WD_TEFF, color="r", ls="--", lw=1, label="coolest known WD")
    ax[1, 1].set(xlabel="number of PBHs N", ylabel=r"$T_\mathrm{eff}$ [K]", title="(d) luminosity / Teff floor")
    for x in ax.flat:
        if x.get_legend_handles_labels()[0]:
            x.legend(fontsize=7)
    fig.suptitle("SIGNATURES: observables that depend on time / age")
    fig.savefig(os.path.join(a.out, "fig2_signatures.png"), dpi=150)

    # ------------------------------------------------ null tests at fixed Teff
    tests = [("log_g", "log_g", "dex", r"$\Delta\log g$"),
             ("R", "R", "frac", r"$\Delta R/R$"),
             ("log_L", "log_L", "dex", r"$\Delta\log L$ (HR position)")]
    if has_pg:
        tests.append(("delta_Pg", "delta_Pg", "frac", r"$\Delta(\Delta\Pi_1)/\Delta\Pi_1$"))
    if has_cryst:
        tests.append(("crystal", "crystal_mass_frac", "abs", r"$\Delta$ crystallized fraction"))
    fig, ax = plt.subplots(1, len(tests), figsize=(4 * len(tests), 4.2), constrained_layout=True)
    ax = np.atleast_1d(ax)
    for k, (key, c_, kind, ylab) in enumerate(tests):
        p = PREC[key][0]
        ax[k].axhspan(-p, p, color="grey", alpha=0.25, label="1σ obs. precision")
        for h in pbh:
            # compare only while the PBH star still cools (L > 1.5 L_PBH), so Teff is a fair match
            lo = at(h, "log_Teff", "log_L", np.log10(1.5 * h["extra_L"][-1]))
            lo = max(lo if np.isfinite(lo) else 0, ref["log_Teff"].min(), h["log_Teff"].min())
            hi = min(ref["log_Teff"][envelope(ref["log_Teff"])].max(), h["log_Teff"][envelope(h["log_Teff"])].max(), np.log10(1e5))
            g = np.linspace(lo, hi, 200)
            y, y0 = at(h, c_, "log_Teff", g), at(ref, c_, "log_Teff", g)
            d = (y - y0) / y0 if kind == "frac" else (y - y0)
            ax[k].plot(10 ** g, d, color=col[h["_N"]], label=label(h["_N"]))
            mx = np.nanmax(np.abs(d)) if np.any(np.isfinite(d)) else np.nan
            rows.append((f"{PREC[key][2]} at fixed Teff ({10**lo:.0f}-{10**hi:.0f} K), max |diff|", h["_N"], mx,
                         p, mx / p, "null"))
        ax[k].set(xscale="log", xlabel=r"$T_\mathrm{eff}$ [K]", ylabel=ylab)
        ax[k].invert_xaxis()
    ax[0].legend(fontsize=7)
    fig.suptitle("NULL TESTS: snapshot observables at the same Teff (grey = observational error)")
    fig.savefig(os.path.join(a.out, "fig3_null_tests.png"), dpi=150)

    # ------------------------------------------------ summary table
    out = os.path.join(a.out, "observables_summary.txt")
    with open(out, "w") as f:
        f.write(f"# {M:.3f} Msun WD, M_PBH = {Mp:.1e} g.  Reference: no-PBH track.\n")
        f.write("# significance = |difference| / typical observational precision (PREC in analyze_observables.py);\n")
        f.write("# for the Teff floor: floor / coolest known WD Teff (>1: excluded by that star).\n")
        f.write("# Precisions are assumptions - replace with the errors of the data you use.\n\n")
        for h in pbh:
            f.write(f"N = {h['_N']:.0e}:  L_PBH = {h['extra_L'][-1]:.3e} Lsun (log {np.log10(h['extra_L'][-1]):.2f}),"
                    f"  end of run: age {h['star_age'][-1]:.3e} yr, Teff {h['Teff'][-1]:.0f} K\n")
        f.write("\n")
        for kind, title in (("signature", "SIGNATURES (time / age dependent)"), ("null", "NULL TESTS (same Teff)")):
            f.write(f"=== {title}\n{'observable':<78} {'N':>7} {'value':>11} {'signif.':>8}  verdict\n")
            for (name, N, v, p, s, k) in rows:
                if k != kind:
                    continue
                verdict = "DETECTABLE" if s > 1 else ("marginal" if s > 0.5 else "not detectable")
                if not np.isfinite(v) and s == np.inf:
                    verdict = "DETECTABLE (no standard WD this faint)"
                f.write(f"{name:<78} {N:7.0e} {v:11.4g} {s:8.2f}  {verdict}\n")
            f.write("\n")
    print(open(out).read())
    print("wrote", out)
    for n in ("fig1_cooling_tracks.png", "fig2_signatures.png", "fig3_null_tests.png"):
        print("wrote", os.path.join(a.out, n))


if __name__ == "__main__":
    main()
