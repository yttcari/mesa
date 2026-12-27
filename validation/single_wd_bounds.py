"""
Single-white-dwarf limits on the number of central PBHs, N_max(M_pbh).

Test 1 (luminosity floor): PBHs heat the WD at a fixed rate L_pbh = N * L_one(M_pbh),
  so a WD can never be fainter than L_pbh. An observed WD with luminosity L_obs gives
  N_max = L_obs / L_one.
Test 2 (ZZ Ceti Pdot, approximate): heating lowers the cooling rate, so roughly
  Pdot_PBH / Pdot_std ~ 1 - L_pbh / L. Requiring this to stay within k sigma of
  the measured Pdot gives L_pbh < k * (sigma/Pdot) * L.

L_one is computed the same way as pbh_L_one() in src/run_star_extras.f90, using the
centre (rho, T, eta, ye) of a no-PBH MESA cooling track at the target's luminosity.
"""
import argparse, csv, glob, os, re
import numpy as np
trapz = getattr(np, "trapezoid", None) or np.trapz

KERG = 1.380649e-16; ME = 9.1093837e-28; C = 2.99792458e10; H = 6.62607015e-27
MP = 1.67262192e-24; EV = 1.602176634e-12; GEV = 1e9 * EV; ME_GEV = 0.511e-3
LSUN = 3.828e33; RSUN = 6.957e10; SIGMA = 5.670374e-5; TSUN = 5772.0


def load_spectrum(path):
    with open(path) as f:
        f.readline(); names = f.readline().split()
    tab = np.loadtxt(path, skiprows=2)
    E = tab[:, 0]
    phot = tab[:, names.index("photon")]
    ehalf = 0.5 * tab[:, names.index("electron")]
    return E, phot, ehalf


def elec_int_gev(rho, T, ye):
    """mean energy per electron [GeV], same formula as elec_int_GeV in Fortran"""
    n = rho / (MP / ye)
    a = 8 * np.pi * ME**3 * C**3 / (3 * H**3)
    x0 = (n / a) ** (1 / 3)
    th = KERG * T / (ME * C * C)
    if th > x0:
        Ed = 1.5 * n * KERG * T
    else:
        f = lambda x: x * (2 * x * x - 3) * np.sqrt(x * x + 1) + 3 * np.arcsinh(x)
        g = lambda x: 8 * x**3 * (np.sqrt(x * x + 1) - 1) - f(x)
        eps = np.pi**2 * th**2 * (2 * x0**2 + 1) / (2 * x0**4)
        x = x0 * (1 - eps / 3)
        Ac = np.pi * ME**4 * C**5 / (3 * H**3)
        gx = g(x)
        Ed = Ac * gx * (1 + 4 * np.pi**2 * th**2 *
                        ((3 * x * x + 1) * np.sqrt(x * x + 1) - (2 * x * x + 1)) / (x * gx))
    return Ed / n / GEV


def L_one(E, phot, ehalf, E_F, E_int):
    """erg/s deposited by one PBH (pbh_L_one in run_star_extras.f90)"""
    L = trapz(phot * E, E)
    Ek = E - ME_GEV
    m = Ek >= E_F
    if m.sum() >= 2:
        L += trapz(ehalf[m] * (Ek[m] - E_F), E[m])
    L += trapz(ehalf * (E + ME_GEV), E) + E_int * trapz(ehalf, E)
    return L * GEV


def read_history(path):
    with open(path) as f:
        for _ in range(5): f.readline()
        names = f.readline().split()
    d = np.loadtxt(path, skiprows=6)
    return {n: d[:, i] for i, n in enumerate(names)}


def centre_at(h, logL):
    i = np.argmin(abs(h["log_L"] - logL))
    rho, T = 10 ** h["log_center_Rho"][i], 10 ** h["log_center_T"][i]
    eta, ye = h["center_degeneracy"][i], h["center_ye"][i]
    return rho, T, eta, ye, h["log_L"][i]


def radius_nauenberg(M):
    mu = M / 1.44
    return 0.0112 * np.sqrt(1 - mu ** (4 / 3)) / mu ** (1 / 3)   # Rsun


def mass_label(d):
    return float(os.path.basename(d)[1:])


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--spectra", required=True, help="BlackHawk results dir holding M*/ folders")
    ap.add_argument("--history", default=os.path.join(here, "..", "LOGS_nopbh", "history.data"))
    ap.add_argument("--pbh-history", default=os.path.join(here, "..", "LOGS", "history.data"))
    ap.add_argument("--pbh-mass", type=float, default=5e14)
    ap.add_argument("--pbh-N", type=float, default=1e13)
    ap.add_argument("--targets", default=os.path.join(here, "targets.csv"))
    ap.add_argument("--nsigma", type=float, default=2.0)
    ap.add_argument("--out", default=os.path.join(here, "out"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    dirs = sorted(glob.glob(os.path.join(a.spectra, "M*")), key=mass_label)
    dirs = [d for d in dirs if os.path.isfile(os.path.join(d, "instantaneous_secondary_spectra.txt"))]
    if not dirs:
        raise SystemExit(f"no M*/instantaneous_secondary_spectra.txt under {a.spectra}")
    spec = {mass_label(d): load_spectrum(os.path.join(d, "instantaneous_secondary_spectra.txt")) for d in dirs}
    h = read_history(a.history)

    # ---- sanity check: reproduce MESA's extra_L for the PBH run ----
    print("=" * 72)
    print("Check: python L_one vs MESA extra_L (should agree to ~1%)")
    if os.path.isfile(a.pbh_history) and a.pbh_mass in spec:
        hp = read_history(a.pbh_history)
        rho, T = 10 ** hp["log_center_Rho"][-1], 10 ** hp["log_center_T"][-1]
        E_F = hp["center_degeneracy"][-1] * KERG * T / GEV
        Lp = a.pbh_N * L_one(*spec[a.pbh_mass], E_F, elec_int_gev(rho, T, hp["center_ye"][-1]))
        print(f"  M_pbh={a.pbh_mass:.0e} g, N={a.pbh_N:.0e}: python {Lp/LSUN:.4e} Lsun, "
              f"MESA {hp['extra_L'][-1]:.4e} Lsun, ratio {Lp/LSUN/hp['extra_L'][-1]:.4f}")
        if abs(Lp / LSUN / hp["extra_L"][-1] - 1) > 0.02:
            if os.path.getmtime(a.pbh_history) < os.path.getmtime(os.path.join(here, "..", "src", "run_star_extras.f90")):
                print("  WARNING: LOGS/history.data is OLDER than src/run_star_extras.f90 -> the PBH MESA run")
                print("           used old heating code; rerun it (./mk && ./rn) before trusting LOGS/.")
            else:
                print("  WARNING: mismatch; python and Fortran L_one disagree - check before trusting results")
    else:
        print("  skipped (PBH history or that PBH mass not available)")

    # ---- targets ----
    rows = list(csv.DictReader(l for l in open(a.targets) if not l.startswith("#")))
    results = []
    print("=" * 72)
    for t in rows:
        name, test, M = t["name"], t["test"], float(t["M_wd"])
        if t["logL"].strip():
            logL = float(t["logL"])
        else:
            Teff = float(t["Teff"])
            logL = np.log10(radius_nauenberg(M) ** 2 * (Teff / TSUN) ** 4)
        if test == "floor":
            Lcap = 10 ** logL * LSUN
            desc = f"floor: L_pbh < L_obs, log L/Lsun = {logL:.2f}"
        elif test == "pdot":
            frac = a.nsigma * float(t["Pdot_err"]) / float(t["Pdot"])
            Lcap = frac * 10 ** logL * LSUN
            desc = f"Pdot: L_pbh < {a.nsigma:g}*sigma/Pdot*L = {frac:.2f} L, log L = {logL:.2f}"
        else:
            continue
        rho, T, eta, ye, logL_used = centre_at(h, logL)
        E_F = eta * KERG * T / GEV
        E_int = elec_int_gev(rho, T, ye)
        print(f"{name}  (M_WD={M}, {desc})")
        print(f"   centre from no-PBH track at log L={logL_used:.2f}: rho={rho:.2e}, T={T:.2e}, E_F={E_F*1e3:.3f} MeV")
        if abs(M - h["star_mass"][0]) > 0.05:
            print(f"   NOTE: track mass {h['star_mass'][0]:.3f} != {M}; centre conditions approximate")
        print(f"   {'M_pbh [g]':>10} {'L_one [erg/s]':>14} {'N_max':>11}  L_pbh(N_run)/L_cap")
        for Mp, sp in spec.items():
            L1 = L_one(*sp, E_F, E_int)
            Nmax = Lcap / L1
            flag = ""
            if np.isclose(Mp, a.pbh_mass):
                r = a.pbh_N * L1 / Lcap
                flag = f"  {r:8.2f}  -> N={a.pbh_N:.0e} {'EXCLUDED' if r > 1 else 'allowed'}"
            print(f"   {Mp:10.1e} {L1:14.4e} {Nmax:11.3e}{flag}")
            results.append(dict(target=name, test=test, M_wd=M, logL=round(logL, 3),
                                M_pbh_g=Mp, L_one_erg_s=L1, N_max=Nmax))
        print()

    out_csv = os.path.join(a.out, "Nmax_single_wd.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=results[0].keys()); w.writeheader(); w.writerows(results)

    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 5), constrained_layout=True)
    for i, name in enumerate(dict.fromkeys(r["target"] for r in results)):
        rr = [r for r in results if r["target"] == name]
        ax.plot([r["M_pbh_g"] for r in rr], [r["N_max"] for r in rr], marker="o",
                ls="--" if rr[0]["test"] == "pdot" else "-", label=f"{name} ({rr[0]['test']})")
    ax.plot(a.pbh_mass, a.pbh_N, "k*", ms=14, label="current MESA run")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$M_\mathrm{PBH}$ [g]"); ax.set_ylabel(r"$N_\mathrm{max}$ (excluded above)")
    ax.set_title("Single-WD upper limits on central PBH number")
    ax.legend(fontsize=8)
    png = os.path.join(a.out, "Nmax_single_wd.png")
    fig.savefig(png, dpi=150)
    print("=" * 72)
    print("wrote", out_csv)
    print("wrote", png)


if __name__ == "__main__":
    main()
