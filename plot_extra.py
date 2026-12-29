"""$ python plot_extra.py [runs dir]  ->  <runs>/zz_results/extra/fig*.png, summary.txt"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mesa_reader as mr
import numpy as np

YR, LSUN, RSUN, MSUN = 3.15576e7, 3.828e33, 6.957e10, 1.989e33
A_RAD, C_LIGHT, K_B, M_U = 7.5657e-15, 2.99792458e10, 1.380649e-16, 1.66054e-24
STARS = {"G117-B15A": (11630.0, 215.2, 5.12e-15, 0.82e-15),   # Kepler+ 2021
         "R548": (11990.0, 213.1, 3.3e-15, 1.1e-15)}          # Mukadam+ 2013
T_OBS = STARS["G117-B15A"][0]
TGRID = np.arange(12950.0, 10050.0, -25.0)

base = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")
out = base / "zz_results" / "extra"
out.mkdir(parents=True, exist_ok=True)
summary = []


def say(s=""):
    print(s)
    summary.append(s)


def crossing(T, y, teff, last=False):
    i = np.flatnonzero((T[:-1] - teff) * (T[1:] - teff) <= 0)
    if not len(i):
        return np.nan
    i = i[-1] if last else i[0]
    w = (teff - T[i]) / (T[i + 1] - T[i]) if T[i + 1] != T[i] else 0.0
    return y[i] + w * (y[i + 1] - y[i])


def ctrl(d, key):
    m = re.search(rf"^\s*{re.escape(key)}\s*=\s*([-+0-9.eEdD]+)", (d / "inlist_project").read_text(), re.M)
    return float(m.group(1).lower().replace("d", "e")) if m else np.nan


def read_modes(f):
    if not f.exists() or sum(1 for _ in open(f)) < 3:
        return {}
    d = np.genfromtxt(f, names=True)
    modes = {}
    for l, n in {(int(a), int(b)) for a, b in zip(d["l"], d["n_pg"]) if b < 0}:
        m = d[(d["l"] == l) & (d["n_pg"] == n)]
        m = m[np.unique(m["star_age"], return_index=True)[1]]
        if len(m) > 2:
            modes[l, -n] = dict(T=m["Teff"], age=m["star_age"], P=m["period"],
                                Pdot=np.gradient(m["period"], m["star_age"] * YR))
    return modes


def load(d):
    h = mr.MesaData(str(d / "LOGS" / "history.data"))
    r = dict(name=d.name[3:], dir=d, h=h, age=h.star_age, T=10**h.log_Teff,
             N=ctrl(d, "x_ctrl(2)"), M=ctrl(d, "x_ctrl(1)"), modes=read_modes(d / "LOGS" / "gyre_modes.data"))
    r["dt"] = np.diff(r["age"], prepend=r["age"][0])
    r["dE"] = h.extra_L * LSUN * r["dt"] * YR
    gone = np.flatnonzero(h.pbh_number_alive <= 0) if r["N"] > 0 else []
    r["i_evap"] = gone[0] if len(gone) else None
    r["t_evap"] = r["age"][gone[0]] if len(gone) else np.nan
    r["T_evap"] = np.interp(r["t_evap"], r["age"], r["T"])
    return r


def runs_in(prefix):
    dirs = [d for d in sorted(base.glob(prefix + "_*")) if d.name != "zz_smoke"
            and (d / "LOGS" / "history.data").exists() and (d / "inlist_project").exists()]
    return {r["name"]: r for r in map(load, dirs)}


def logdir(r):
    if "ld" not in r:
        ld = mr.MesaLogDir(str(r["dir"] / "LOGS"))
        mods = np.sort(np.array(ld.model_numbers))
        r["ld"] = (ld, mods, np.interp(mods, r["h"].model_number, r["age"]))
    return r["ld"]


def has_profiles(r):
    return (r["dir"] / "LOGS" / "profiles.index").exists()


def profile_at(r, age):
    ld, mods, ages = logdir(r)
    j = int(np.argmin(abs(ages - age)))
    return ld.profile_data(model_number=int(mods[j])), ages[j]


def sorted_cols(p, *names):
    o = np.argsort(p.mass)
    return [getattr(p, n)[o] for n in names]


zz, ev = runs_in("zz"), runs_in("ev")
ref = zz["N0"]
pbh = [r for r in zz.values() if r["N"] > 0]
main = [r for r in pbh if re.fullmatch(r"[0-9.]+e14(_N[0-9.]+e[0-9]+)?", r["name"])]
col = {n: plt.cm.tab20(i % 20) for i, n in enumerate(sorted(zz))}
col["N0"] = "k"
L1 = sorted(k for l, k in ref["modes"] if l == 1)


def mode_at(r, key, teff, q="Pdot"):
    m = r["modes"].get(key)
    return np.nan if m is None else crossing(m["T"], m[q], teff)


def ratio(r, key, teff):
    return mode_at(r, key, teff) / mode_at(ref, key, teff)


def steady(r, teff):
    return crossing(r["T"], 1 - r["h"].extra_L / 10**r["h"].log_L, teff)


def t_at(r, teff, last=False):
    return crossing(r["T"], r["age"], teff, last)


KEY = (1, L1[int(np.nanargmin([abs(mode_at(ref, (1, k), T_OBS, "P") - STARS["G117-B15A"][1]) for k in L1]))])
say(f"runs: {', '.join(sorted(zz))}" + (f"; evolution runs: {', '.join(sorted(ev))}" if ev else ""))
say(f"mode compared with the stars: l = {KEY[0]}, k = {KEY[1]}, "
    f"P = {mode_at(ref, KEY, T_OBS, 'P'):.1f} s at {T_OBS:.0f} K in N0")

# ---- fig9 first: diffusion time sets the band drawn in fig1
say("\n[fig9] Mestel cooling law and heat-diffusion time (N0)")
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
L = 10**ref["h"].log_L
Mstar = ref["h"].star_mass[0]
t_mestel = 8.8e6 * (14 / 12)**-1 * Mstar**(5 / 7) * L**(-5 / 7)
ax[0].loglog(ref["age"], L, "k", label="MESA, N0")
ax[0].loglog(t_mestel, L, "r--", label=r"Mestel: $8.8\times10^6\,(A/12)^{-1}M^{5/7}L^{-5/7}$ yr, A = 14")
ax[0].set(xlabel="cooling age [yr]", ylabel=r"$L/L_\odot$", xlim=(1e5, ref["age"][-1] * 2),
          title="is the simple cooling law right?")
t_obs0 = t_at(ref, T_OBS)
L_obs = crossing(ref["T"], L, T_OBS)
say(f"  at {T_OBS:.0f} K: MESA age {t_obs0:.3e} yr, Mestel age {8.8e6 * (14 / 12)**-1 * Mstar**(5 / 7) * L_obs**(-5 / 7):.3e} yr")
band = (10.0, 100.0)
if has_profiles(ref):
    p, a = profile_at(ref, t_obs0)
    names = p.bulk_names
    rad = p.radius_cm if "radius_cm" in names else p.radius * RSUN
    kap = p.opacity if "opacity" in names else 10**p.log_opacity
    cp = p.cp if "cp" in names else 3 * K_B / (p.abar * M_U)
    o = np.argsort(rad)
    rad, kap, cp, T, rho, m = (np.asarray(v)[o] for v in (rad, kap, cp, 10**p.logT, 10**p.logRho, p.mass))
    chi = 4 * A_RAD * C_LIGHT * T**3 / (3 * kap * rho**2 * cp)
    s = np.concatenate([[0.0], np.cumsum(np.diff(rad) / np.sqrt(np.sqrt(chi[1:] * chi[:-1])))])
    t_d = s**2 / YR
    ax[1].semilogy(m, t_d, "k", label=r"$(\int_0^r dr/\sqrt{\chi})^2$")
    ax[1].semilogy(m, t_d / np.pi**2, "k--", label=r"same $/\pi^2$")
    ax[1].axhspan(10e6, 100e6, color="orange", alpha=0.2, label="estimate used in the notes")
    ax[1].set(xlabel=r"mass coordinate $m/M_\odot$", ylabel="time for heat from the centre to reach m [yr]",
              title=f"N0 at {p.header_data['Teff'] if 'Teff' in p.header_data else T_OBS:.0f} K, age {a:.3e} yr")
    mc = 0.9 * m[-1]
    t_core = np.interp(mc, m, t_d)
    band = (t_core / np.pi**2 / 1e6, t_core / 1e6)
    say(f"  heat capacity from {'MESA cp' if 'cp' in names else '3 k_B/(abar m_u), no cp column'}")
    for f in (0.5, 0.9, 0.99, 1.0):
        say(f"  diffusion time centre -> m = {f:.2f} M: {np.interp(f * m[-1], m, t_d):.2e} yr "
            f"(/pi^2: {np.interp(f * m[-1], m, t_d) / np.pi**2:.2e} yr)")
else:
    ax[1].text(0.5, 0.5, "no profiles in N0", ha="center", transform=ax[1].transAxes)
    say("  no N0 profiles: diffusion time not computed")
for a_ in ax:
    a_.legend(fontsize=8)
fig.savefig(out / "fig9_mestel_diffusion.png", dpi=150)

# ---- fig1: sensitivity band, memory, steady check
say(f"\n[fig1] Pdot ratio of l=1 k={KEY[1]} at {T_OBS:.0f} K")
say(f"  {'run':16s} {'M [g]':>9s} {'N':>8s} {'t_evap [yr]':>12s} {'t_obs-t_evap [Myr]':>19s} {'ratio':>7s} {'1-Lpbh/L':>9s}")
fig, ax = plt.subplots(1, 3, figsize=(17, 5), constrained_layout=True)
for r in pbh:
    t_obs = t_at(r, T_OBS)
    r["since"] = (t_obs - r["t_evap"]) / 1e6
    r["ratio"], r["steady"] = ratio(r, KEY, T_OBS), steady(r, T_OBS)
    say(f"  {r['name']:16s} {r['M']:9.3g} {r['N']:8.2g} {r['t_evap']:12.4e} {r['since']:19.1f} "
        f"{r['ratio']:7.3f} {r['steady']:9.3f}")
scan = sorted((r for r in pbh if r["N"] == 1e11 and re.fullmatch(r"[0-9.]+e14", r["name"])), key=lambda r: r["M"])
ax[0].plot([r["M"] for r in scan], [r["ratio"] for r in scan], "o-", label=r"$\dot P/\dot P_0$ in the run")
ax[0].plot([r["M"] for r in scan], [r["steady"] for r in scan], "s--", mfc="none",
           label=r"$1-L_\mathrm{PBH}/L$ at that moment")
ax[0].axhline(1, c="grey", lw=0.8)
ax[0].set(xlabel="PBH mass at formation [g]", ylabel=r"$\dot P/\dot P_0$",
          title=f"N = 1e11: which masses does {T_OBS:.0f} K see?")
for r in pbh:
    ax[1].plot(r["since"], r["ratio"], "o", c=col[r["name"]])
    if np.isfinite(r["since"] * r["ratio"]):
        ax[1].annotate(r["name"], (r["since"], r["ratio"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
ax[1].axvspan(*band, color="orange", alpha=0.2, label=f"diffusion time {band[0]:.0f}-{band[1]:.0f} Myr")
ax[1].axvline(0, c="grey", lw=0.8)
ax[1].axhline(1, c="grey", lw=0.8)
ax[1].set(xlabel=f"time since the PBHs evaporated, at {T_OBS:.0f} K [Myr] (< 0: still alive)",
          ylabel=r"$\dot P/\dot P_0$", title="memory: how long does a burst stay visible?")
alive = [r for r in pbh if not r["t_evap"] <= t_at(r, T_OBS)]
for r in alive:
    ax[2].plot(r["steady"], r["ratio"], "o", c=col[r["name"]], label=r["name"])
lim = [min([0.7] + [r["steady"] for r in alive if np.isfinite(r["steady"])]), 1.01]
ax[2].plot(lim, lim, "k--", lw=0.8, label="y = x")
ax[2].set(xlabel=r"$1-L_\mathrm{PBH}/L$", ylabel=r"$\dot P/\dot P_0$", title="steady heating: energy budget")
for a_ in ax:
    a_.legend(fontsize=8)
fig.savefig(out / "fig1_sensitivity_memory.png", dpi=150)

# ---- fig2: what G117-B15A / R548 can detect
say(f"\n[fig2] Pdot shift from N0 in units of the measurement error (mode k={KEY[1]})")
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
for r in pbh:
    r["shift"] = {s: (mode_at(r, KEY, v[0]) - mode_at(ref, KEY, v[0])) / v[3] for s, v in STARS.items()}
    say(f"  {r['name']:16s} " + "  ".join(f"{s}: {v:+.2f} sigma" for s, v in r["shift"].items()))
nscan = sorted((r for r in pbh if re.fullmatch(r"1\.7e14(_N[0-9.]+e[0-9]+)?", r["name"])), key=lambda r: r["N"])
for s, mk in zip(STARS, "os"):
    ax[0].loglog([r["N"] for r in nscan], [abs(r["shift"][s]) for r in nscan], mk + "-", label=s)
ax[0].axhline(1, c="r", lw=0.8, label=r"1$\sigma$")
ax[0].set(xlabel="number of PBHs N", ylabel=r"$|\dot P-\dot P_0|/\sigma_\mathrm{obs}$", title="1.7e14 g: shift vs N")
v = np.array([abs(r["shift"]["G117-B15A"]) for r in main])
ok = np.isfinite(v)
Ms, Ns = np.array([r["M"] for r in main]), np.array([r["N"] for r in main])
sc = ax[1].scatter(Ms[ok], Ns[ok], c=v[ok], cmap="viridis", vmin=0, vmax=2, s=90,
                   edgecolors=["r" if x > 1 else "k" for x in v[ok]], linewidths=1.5)
ax[1].scatter(Ms[~ok], Ns[~ok], marker="x", c="grey", s=60, label="never reaches 11630 K")
fig.colorbar(sc, ax=ax[1], label=r"$|\Delta\dot P|/\sigma$ (G117-B15A); red edge: > 1$\sigma$")
ax[1].set(yscale="log", xlabel="PBH mass at formation [g]", ylabel="N", title="detectable region (G117-B15A)")
for a_ in ax:
    a_.legend(fontsize=8)
fig.savefig(out / "fig2_detectable.png", dpi=150)

# ---- fig3: memory over Teff and mode-to-mode scatter
say("\n[fig3] Pdot ratio vs Teff, and scatter of the ratio across l=1 modes with P < 600 s")


def mode_scatter(r, teff):
    v = np.array([ratio(r, (1, k), teff) for k in L1 if mode_at(ref, (1, k), teff, "P") < 600])
    v = v[np.isfinite(v)]
    return np.std(v) if len(v) > 2 else np.nan


fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), constrained_layout=True)
for r in pbh:
    ax[0].plot(TGRID, [ratio(r, KEY, t) for t in TGRID], c=col[r["name"]], label=r["name"])
    sc_ = np.array([mode_scatter(r, t) for t in TGRID])
    ax[1].plot(TGRID, sc_, c=col[r["name"]], label=r["name"])
    if 10000 < r["T_evap"] < 13000:
        for a_ in ax:
            a_.axvline(r["T_evap"], c=col[r["name"]], ls=":", lw=0.8)
    i = np.argmin(abs(TGRID - T_OBS))
    say(f"  {r['name']:16s} scatter at {T_OBS:.0f} K: {sc_[i]:.3f}   max scatter {np.nanmax(sc_) if np.isfinite(sc_).any() else np.nan:.3f}")
ax[0].axhline(1, c="grey", lw=0.8)
ax[0].set(xlim=(13000, 10000), ylim=(0, 1.5), xlabel=r"$T_\mathrm{eff}$ [K]", ylabel=r"$\dot P/\dot P_0$",
          title=f"l=1 k={KEY[1]}; dotted: evaporation")
ax[1].set(xlim=(13000, 10000), xlabel=r"$T_\mathrm{eff}$ [K]", ylabel=r"std of $\dot P_k/\dot P_{k,0}$, P < 600 s",
          title="uniform slowdown (~0) vs heat pulse (large)")
for a_ in ax:
    a_.legend(fontsize=7)
fig.savefig(out / "fig3_memory_scatter.png", dpi=150)

# ---- fig4: is the Pdot spike at the burst numerical?
burst = sorted((r for r in pbh if 10000 < r["T_evap"] < 13000 and KEY in r["modes"]),
               key=lambda r: r["name"] not in ("1.7e14", "1.7e14_N1e12", "1.7e14_spread", "1.7e14_dt"))[:4]
say("\n[fig4] Pdot spike at evaporation vs time steps")
if burst:
    fig, ax = plt.subplots(2, len(burst), figsize=(6 * len(burst), 7), squeeze=False, constrained_layout=True)
    for j, r in enumerate(burst):
        m, m0 = r["modes"][KEY], ref["modes"][KEY]
        x = m["age"] - r["t_evap"]
        ax[0, j].plot(x, m["Pdot"], ".-", ms=3, c=col[r["name"]], label=r["name"])
        ax[0, j].plot(m0["age"] - r["t_evap"], m0["Pdot"], "k", lw=0.8, label="N0, same age")
        ax[0, j].set(yscale="symlog", xscale="symlog", xlim=(-2e8, 2e8), ylabel=r"$\dot P$ [s/s] (symlog)",
                     title=f"{r['name']}: l=1 k={KEY[1]}")
        ax[0, j].set_yscale("symlog", linthresh=1e-16)
        ax[0, j].set_xscale("symlog", linthresh=1e4)
        ax[1, j].plot(r["age"][1:] - r["t_evap"], np.diff(r["age"]), lw=0.8, label="MESA time step")
        ax[1, j].plot(x[1:], np.diff(m["age"]), ".", ms=3, label="spacing of GYRE samples")
        ax[1, j].set(yscale="log", xlim=(-2e8, 2e8), xlabel="age - evaporation [yr] (symlog)", ylabel="[yr]")
        ax[1, j].set_xscale("symlog", linthresh=1e4)
        for a_ in ax[:, j]:
            a_.axvline(0, c="grey", lw=0.8)
            a_.legend(fontsize=7)
        i = int(np.argmax(m["Pdot"]))
        gap = np.diff(m["age"])
        say(f"  {r['name']}: max Pdot {m['Pdot'][i]:.2e} s/s at {x[i]:+.3e} yr from evaporation; "
            f"GYRE spacing there {gap[max(i - 1, 0)]:.2e} yr vs median {np.median(gap):.2e} yr; "
            f"min Pdot {m['Pdot'].min():.2e} s/s at {x[int(np.argmin(m['Pdot']))]:+.3e} yr")
    fig.savefig(out / "fig4_burst_spike.png", dpi=150)
else:
    say("  no run evaporates inside the GYRE window")

# ---- fig5: central temperature, neutrinos, heat pulse in the profiles
say("\n[fig5] central temperature, neutrino losses, temperature profiles around the burst")
fig, ax = plt.subplots(2, 3, figsize=(18, 9.5), constrained_layout=True)
lc0 = ref["h"].log_center_T
for r in pbh:
    d = r["h"].log_center_T - np.interp(r["age"], ref["age"], lc0)
    ax[0, 0].plot(r["age"] / 1e9, d, c=col[r["name"]], label=r["name"])
    i = int(np.argmax(d))
    say(f"  {r['name']:16s} max dlog Tc {d[i]:+.3f} (Tc {10**r['h'].log_center_T[i]:.3e} K vs N0 "
        f"{10**np.interp(r['age'][i], ref['age'], lc0):.3e} K) at {r['age'][i]:.4e} yr")
ax[0, 0].set(xlabel="age [Gyr]", ylabel=r"$\Delta\log T_c$ vs N0, same age", title="central temperature")
evap = [r for r in pbh if np.isfinite(r["t_evap"])]
for r in evap:
    ax[0, 1].plot(r["age"] - r["t_evap"], 10**r["h"].log_center_T, c=col[r["name"]], label=r["name"])
    ax[0, 1].plot(r["age"] - r["t_evap"], 10**np.interp(r["age"], ref["age"], lc0), c=col[r["name"]], ls=":", lw=0.8)
for y, t in ((1e8, "neutrinos carry most of the heat"), (1e9, "carbon ignition (also needs a large region)")):
    ax[0, 1].axhline(y, c="r", lw=0.8)
    ax[0, 1].text(-1.5e8, y * 1.15, t, fontsize=7, color="r")
ax[0, 1].set(xscale="symlog", yscale="log", xlim=(-2e8, 2e8), ylim=(5e6, 3e9),
             xlabel="age - evaporation [yr] (symlog)", ylabel=r"$T_c$ [K]", title="central T; dotted: N0")
ax[0, 1].set_xscale("symlog", linthresh=1e4)
if "log_Lneu" in ref["h"].bulk_names:
    for r in pbh:
        ax[0, 2].plot(r["age"] / 1e9, r["h"].log_Lneu - np.interp(r["age"], ref["age"], ref["h"].log_Lneu),
                      c=col[r["name"]], label=r["name"])
    ax[0, 2].set(xlabel="age [Gyr]", ylabel=r"$\Delta\log L_\nu$ vs N0", title="neutrino losses (history)")
elif has_profiles(ref) and "non_nuc_neu" in profile_at(ref, t_obs0)[0].bulk_names:
    def lnu(r):
        ld, mods, ages = logdir(r)
        v = []
        for mod in mods:
            mass, e = sorted_cols(ld.profile_data(model_number=int(mod)), "mass", "non_nuc_neu")
            v.append(np.sum(e * np.diff(mass, prepend=0.0)) * MSUN / LSUN)
        return ages, np.log10(np.maximum(v, 1e-99))
    a0, l0 = lnu(ref)
    for r in [r for r in evap if has_profiles(r)]:
        a, l = lnu(r)
        ax[0, 2].plot(a - r["t_evap"], l - np.interp(a, a0, l0), "o-", ms=3, c=col[r["name"]], label=r["name"])
    ax[0, 2].set(xscale="symlog", xlabel="age - evaporation [yr] (symlog)", ylabel=r"$\Delta\log L_\nu$ vs N0",
                 title="neutrino losses (from profiles)")
    ax[0, 2].set_xscale("symlog", linthresh=1e4)
else:
    ax[0, 2].text(0.5, 0.5, "no log_Lneu in history, no profiles", ha="center", transform=ax[0, 2].transAxes)
    say("  neutrino losses: no data (log_Lneu is now enabled in history_columns.list for new runs)")


def logT_ref(m, age):
    ld0, mods0, ages0 = logdir(ref)
    j = int(np.clip(np.searchsorted(ages0, age), 1, len(ages0) - 1))
    lo, hi = (np.interp(m, *sorted_cols(ld0.profile_data(model_number=int(mods0[i])), "mass", "logT")) for i in (j - 1, j))
    w = np.clip((age - ages0[j - 1]) / (ages0[j] - ages0[j - 1]), 0, 1)
    return lo + w * (hi - lo), (ages0[j] - ages0[j - 1]) / 1e6


def pulse(a_, r):
    ld, mods, ages = logdir(r)
    picks = sorted({int(np.argmin(abs(ages - (r["t_evap"] + dt * 1e6)))) for dt in (-50, -10, -1, 0.1, 5, 20, 50, 100)})
    for c, j in zip(plt.cm.coolwarm(np.linspace(0, 1, len(picks))), picks):
        m, T = sorted_cols(ld.profile_data(model_number=int(mods[j])), "mass", "logT")
        T0, gap = logT_ref(m, ages[j])
        a_.plot(m, 100 * (10**(T - T0) - 1), c=c,
                label=f"{(ages[j] - r['t_evap']) / 1e6:+.2f} Myr (N0 interpolated over {gap:.1f} Myr)")
    a_.axhline(0, c="grey", lw=0.8)
    a_.set(xlabel=r"$m/M_\odot$", ylabel=r"$T/T_\mathrm{N0}-1$ [%], same age", title=f"{r['name']}: heat pulse")
    a_.legend(fontsize=6)


for a_, n in zip(ax[1], ("1.7e14", "1.7e14_spread", "1.7e14_N1e12")):
    if n in zz and np.isfinite(zz[n]["t_evap"]) and has_profiles(zz[n]) and has_profiles(ref):
        pulse(a_, zz[n])
    else:
        a_.text(0.5, 0.5, f"{n}: no run, no evaporation or no profiles", ha="center", transform=a_.transAxes)
for a_ in ax[0]:
    a_.legend(fontsize=7)
fig.savefig(out / "fig5_heat_pulse.png", dpi=150)

# ---- fig6: where the PBH energy goes
say("\n[fig6] energy released near the end of a PBH's life, and the share that heats the star")
fig, ax = plt.subplots(2, 2, figsize=(13, 9.5), constrained_layout=True)
xs = np.logspace(-9, 0, 50)
ax[0, 0].loglog(xs, xs**(1 / 3), "k--", label=r"$(\Delta t/\tau)^{1/3}$")
everyone = [("", r) for r in pbh] + [("ev:", r) for r in ev.values() if r["N"] > 0]
for tag, r in everyone:
    if r["i_evap"] is None:
        continue
    ie = r["i_evap"]
    rem = np.cumsum(r["dE"][:ie + 1][::-1])[::-1]
    start = np.concatenate([[r["age"][0]], r["age"][:ie]])
    tau = r["t_evap"] - r["age"][0]
    x = (r["t_evap"] - start) / tau
    ax[0, 0].loglog(x, rem / rem[0], label=tag + r["name"])
    f = lambda q: np.interp(np.log(q), np.log(x[::-1]), (rem / rem[0])[::-1])
    say(f"  {tag + r['name']:22s} tau {tau:.3e} yr, total heat {rem[0]:.3e} erg; share in last 1e-6 / 1e-3 / 1/8 of life: "
        f"{f(1e-6):.3f} / {f(1e-3):.3f} / {f(0.125):.3f}  (law: 0.010 / 0.100 / 0.500); "
        f"last 1000 yr: {f(1e3 / tau):.2e}")
    if tag == "" and 10000 < r["T_evap"] < 13000:
        ax[0, 1].loglog(r["t_evap"] - start, r["h"].extra_L[:ie + 1], c=col[r["name"]], label=f"{r['name']}: power [Lsun]")
        ax[0, 1].loglog(r["t_evap"] - start, r["dE"][:ie + 1] / 1e40, c=col[r["name"]], ls="--",
                        label=f"{r['name']}: energy per step [1e40 erg]")
ax[0, 0].set(xlabel=r"remaining lifetime $\Delta t/\tau$", ylabel="share of total PBH heat still to come",
             title="bright end, little energy")
ax[0, 1].set(xlabel="time before evaporation [yr]", title="power rises, energy per step falls")
for r in pbh:
    Erad = np.cumsum(10**r["h"].log_L * LSUN * r["dt"] * YR)
    ax[1, 0].semilogx(r["age"][1:], np.cumsum(r["dE"])[1:] / Erad[1:], c=col[r["name"]], label=r["name"])
ax[1, 0].set(xlabel="age [yr]", ylabel="PBH heat so far / light radiated so far", title="energy budget")
fdep = []
for tag, r in everyone:
    h = r["h"]
    a = (h.pbh_number_alive > 0) & (h.pbh_mdot_hawking < 0)
    f = 10**h.log_pbh_L_hawking[a] * LSUN / (-h.pbh_mdot_hawking[a] * h.pbh_number_alive[a] * C_LIGHT**2)
    ax[1, 1].semilogx(h.pbh_mass[a], f, ".", ms=2, label=tag + r["name"])
    fdep.append(f)
ax[1, 1].set(xlabel="mean PBH mass [g]", ylabel="heat deposited / total Hawking power",
             title="share of Mc^2 that heats the star")
if fdep:
    f = np.concatenate(fdep)
    say(f"  heat deposited / total Hawking power: median {np.median(f):.3f}, range {f.min():.3f}-{f.max():.3f}")
for a_ in ax.flat:
    a_.legend(fontsize=7)
fig.savefig(out / "fig6_energy.png", dpi=150)

# ---- fig7: same age vs same temperature
say("\n[fig7] evaporation Teff, and age offset at the same Teff")
fig, ax = plt.subplots(2, 2, figsize=(13, 9.5), constrained_layout=True)
for n in ("N0", "1.7e14", "1.7e14_N1e12"):
    if n in zz:
        r = zz[n]
        ax[0, 0].plot(r["age"] / 1e9, r["T"], c=col[n], label=n)
        if np.isfinite(r["t_evap"]):
            ax[0, 0].plot(r["t_evap"] / 1e9, r["T_evap"], "o", c=col[n])
            say(f"  {n}: evaporates at {r['t_evap']:.4e} yr, Teff {r['T_evap']:.0f} K")
ax[0, 0].set(xlim=(0.2, 0.8), ylim=(9000, 16000), xlabel="age [Gyr]", ylabel=r"$T_\mathrm{eff}$ [K]",
             title="same PBH mass, same evaporation age, different Teff")
TG2 = np.arange(30000.0, 10050.0, -100.0)
for r in pbh:
    d = np.array([t_at(r, t) - t_at(ref, t) for t in TG2]) / 1e6
    est = np.cumsum(r["h"].extra_L / 10**r["h"].log_L * r["dt"])
    ax[0, 1].plot(TG2, d, c=col[r["name"]], label=r["name"])
    ax[0, 1].plot(TG2, [crossing(r["T"], est, t) / 1e6 for t in TG2], c=col[r["name"]], ls=":", lw=0.8)
    say(f"  {r['name']:16s} age offset at {T_OBS:.0f} K: {(t_at(r, T_OBS) - t_obs0) / 1e6:+.2f} Myr "
        f"(estimate int L_pbh/L dt: {crossing(r['T'], est, T_OBS) / 1e6:+.2f} Myr)")
ax[0, 1].set(xlim=(30000, 10000), xlabel=r"$T_\mathrm{eff}$ [K]", ylabel="age - age of N0 at same Teff [Myr]",
             title=r"older at the same Teff; dotted: $\int L_\mathrm{PBH}/L\,dt$")
if "N0" in ev:
    e0 = ev["N0"]
    TG3 = np.arange(40000.0, 4000.0, -100.0)
    for r in (r for r in ev.values() if r["N"] > 0):
        ax[1, 0].semilogx(r["age"], r["T"] - np.interp(r["age"], e0["age"], e0["T"]), label=r["name"])
        ax[1, 1].plot(TG3, [(t_at(r, t, last=True) - t_at(e0, t, last=True)) / 1e6 for t in TG3], label=r["name"])
    ax[1, 0].set(xlim=(1e8, None), xlabel="age [yr]", ylabel=r"$\Delta T_\mathrm{eff}$ vs N0, same age [K]",
                 title="same age: decays over a cooling time")
    ax[1, 1].set(xlim=(40000, 4000), xlabel=r"$T_\mathrm{eff}$ [K] (last crossing)",
                 ylabel="age offset at the same Teff [Myr]", title="same Teff: a constant offset once relaxed")
else:
    for a_ in ax[1]:
        a_.text(0.5, 0.5, "no runs/ev_* (pbh_evolution.sh)", ha="center", transform=a_.transAxes)
for a_ in ax.flat:
    a_.legend(fontsize=7)
fig.savefig(out / "fig7_age_vs_temperature.png", dpi=150)

# ---- fig8: noise, trapping, label swaps
say("\n[fig8] noise checks")
fig, ax = plt.subplots(2, 3, figsize=(18, 9.5), constrained_layout=True)
for a_, n in zip(ax[0, :2], ("1.5e14", "2e14")):
    if n not in zz:
        continue
    for t in (11900.0, 11630.0, 11300.0, 11000.0):
        a_.plot([mode_at(ref, (1, k), t, "P") for k in L1], [ratio(zz[n], (1, k), t) for k in L1], "o-", ms=3, label=f"{t:.0f} K")
    a_.axhline(1, c="grey", lw=0.8)
    a_.set(xlabel="P [s]", ylabel=r"$\dot P_k/\dot P_{k,0}$", title=f"{n}: same modes at four Teff")


def normalised(a_, l):
    ks = sorted(k for ll, k in ref["modes"] if ll == l)
    for r in main:
        P = np.array([mode_at(ref, (l, k), T_OBS, "P") for k in ks])
        y = np.array([ratio(r, (l, k), T_OBS) for k in ks])
        y = y / np.nanmedian(y[P < 600]) if np.isfinite(y[P < 600]).any() else y
        a_.plot(P, y, "o-", ms=3, c=col[r["name"]], label=r["name"])
    a_.axhline(1, c="grey", lw=0.8)
    a_.set(xlabel=f"P [s] at {T_OBS:.0f} K", ylabel="ratio / its median below 600 s",
           title=f"l = {l}: spikes at the same P in every run = mode-specific")


normalised(ax[0, 2], 1)
normalised(ax[1, 0], 2)
pair = ("N0_dt", "N0") if "N0_dt" in zz else ("1.7e14_dt", "1.7e14") if {"1.7e14_dt", "1.7e14"} <= set(zz) else None
if pair:
    a, b = zz[pair[0]], zz[pair[1]]
    P = np.array([mode_at(ref, (1, k), T_OBS, "P") for k in L1])
    y = np.array([mode_at(a, (1, k), T_OBS) / mode_at(b, (1, k), T_OBS) for k in L1])
    ax[1, 1].plot(P, y, "o-", ms=3, c="k")
    ax[1, 1].axhline(1, c="grey", lw=0.8)
    ax[1, 1].set(xlabel="P [s]", ylabel=f"{pair[0]} / {pair[1]}", title="same physics, different time steps")
    say(f"  noise floor {pair[0]}/{pair[1]}: std {np.nanstd(y[P < 600]):.3f} below 600 s, {np.nanstd(y[P > 900]):.3f} above 900 s")
else:
    ax[1, 1].text(0.5, 0.5, "no zz_N0_dt or zz_1.7e14_dt run", ha="center", transform=ax[1, 1].transAxes)
    say("  noise floor: no time-step test run")
m0 = ref["modes"]
for k in L1:
    if k <= 30:
        ax[1, 2].plot(m0[1, k]["T"], m0[1, k]["P"], lw=0.7)
ax[1, 2].set(xlim=(13000, 10000), ylim=(0, 1600), xlabel=r"$T_\mathrm{eff}$ [K]", ylabel="P [s]",
             title="N0 l=1 ladder: kinks where modes nearly cross")
for a_ in ax.flat[:3]:
    a_.legend(fontsize=7)
ax[1, 0].legend(fontsize=7)
fig.savefig(out / "fig8_noise.png", dpi=150)

(out / "summary.txt").write_text("\n".join(summary) + "\n")
print(f"\nwrote {out}/fig1-9 and summary.txt")
