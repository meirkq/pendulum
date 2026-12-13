"""Measurement of g with a simple pendulum: fit T^2 = (4 pi^2 / g) L
with uncertainty propagation, systematic-error budget and residual plot."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# ---------- measurement parameters (edit if your setup differs) ----------
N_OSC = 10                 # oscillations timed per measurement
G_REF = 9.81               # reference value, m/s^2
DL_RULER = 0.001           # m, ruler reading uncertainty (random, per length)
DL_SYS = 0.002             # m, assumed systematic uncertainty of centre-of-mass position
AMPLITUDE_DEG = 9.0        # deg, typical initial amplitude (8-10 deg)
AMP_RANGE_DEG = (8.0, 10.0)
T_OFFSET = 0.1             # s, assumed constant stopwatch start/stop delay (systematic)
# -------------------------------------------------------------------------

def load(path="data/pendulum.csv"):
    d = pd.read_csv(path)
    t = d.filter(like="t").values            # time for N_OSC oscillations
    return d["L_m"].values, t

def amp_factor(theta_deg):
    """T = T0 * (1 + theta0^2/16): returns correction factor."""
    return 1 + np.radians(theta_deg) ** 2 / 16

def fit_g(L, t, dL_random, theta_deg=None, t_shift=0.0, L_shift=0.0):
    """Fit T^2 = k L. Random errors: SEM of timing + ruler uncertainty (effective variance).
    Returns g, dg, chi2_red, k, dk, T, dT, popt-based predictions."""
    n = t.shape[1]
    t = t - t_shift
    tm = t.mean(1)
    sem = t.std(1, ddof=1) / np.sqrt(n)
    T, dT = tm / N_OSC, sem / N_OSC
    if theta_deg is not None:
        T = T / amp_factor(theta_deg)        # remove finite-amplitude effect
    L = L + L_shift
    y, dy = T ** 2, 2 * T * dT
    f = lambda L, k: k * L
    sig = dy.copy()
    for _ in range(3):                        # effective variance for error in L
        k, _c = curve_fit(f, L, y, sigma=sig, absolute_sigma=True)[0][0], None
        sig = np.sqrt(dy ** 2 + (k * dL_random) ** 2)
    popt, pcov = curve_fit(f, L, y, sigma=sig, absolute_sigma=True)
    k, dk = popt[0], np.sqrt(pcov[0, 0])
    g, dg = 4 * np.pi ** 2 / k, 4 * np.pi ** 2 * dk / k ** 2
    chi2 = np.sum(((y - f(L, k)) / sig) ** 2) / (len(L) - 1)
    return dict(g=g, dg=dg, chi2=chi2, k=k, L=L, y=y, dy=sig, T=T)

def main():
    L, t = load()
    base = fit_g(L, t, DL_RULER)                         # raw, no corrections
    corr = fit_g(L, t, DL_RULER, theta_deg=AMPLITUDE_DEG)  # amplitude-corrected

    # ---- systematic budget (shift each effect, refit, take |dg|) ----
    sys = {}
    lo, hi = (fit_g(L, t, DL_RULER, theta_deg=a)["g"] for a in AMP_RANGE_DEG)
    sys["amplitude correction (8-10 deg)"] = abs(hi - lo) / 2
    sys["length / centre of mass (+-%.0f mm)" % (DL_SYS * 1e3)] = abs(
        fit_g(L, t, DL_RULER, AMPLITUDE_DEG, L_shift=DL_SYS)["g"] - corr["g"])
    sys["stopwatch offset (%.2f s)" % T_OFFSET] = abs(
        fit_g(L, t, DL_RULER, AMPLITUDE_DEG, t_shift=T_OFFSET)["g"] - corr["g"])
    dg_sys = np.sqrt(sum(v ** 2 for v in sys.values()))
    dg_tot = np.sqrt(corr["dg"] ** 2 + dg_sys ** 2)
    sigma_dev = (corr["g"] - G_REF) / dg_tot

    lines = [
        f"Raw fit (no corrections):     g = {base['g']:.3f} +- {base['dg']:.3f} m/s^2, chi2_red = {base['chi2']:.2f}",
        f"Amplitude-corrected ({AMPLITUDE_DEG:.0f} deg):  g = {corr['g']:.3f} +- {corr['dg']:.3f} (stat) m/s^2, chi2_red = {corr['chi2']:.2f}",
        "Systematic contributions to g (m/s^2):",
        *[f"   {k}: {v:.3f}" for k, v in sys.items()],
        f"Total systematic: {dg_sys:.3f}",
        f"RESULT: g = {corr['g']:.2f} +- {corr['dg']:.2f} (stat) +- {dg_sys:.2f} (syst) m/s^2",
        f"Reference {G_REF}: deviation = {corr['g'] - G_REF:+.3f} m/s^2 = {sigma_dev:+.1f} sigma (total)",
    ]
    print("\n".join(lines))
    open("results/results.txt", "w").write("\n".join(lines) + "\n")

    # ---- plot: fit + residuals ----
    Lg = np.linspace(0, L.max() * 1.05, 100)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6, 6), sharex=True,
                                 gridspec_kw=dict(height_ratios=[3, 1]))
    a1.errorbar(corr["L"], corr["y"], yerr=corr["dy"], fmt="o", capsize=3, label="data")
    a1.plot(Lg, corr["k"] * Lg, label=f"fit: g = {corr['g']:.2f} m/s²")
    a1.set_ylabel("T², s²"); a1.legend(); a1.grid(alpha=.3)
    res = corr["y"] - corr["k"] * corr["L"]
    a2.errorbar(corr["L"], res, yerr=corr["dy"], fmt="o", capsize=3)
    a2.axhline(0, color="k", lw=1)
    a2.set_xlabel("L, m"); a2.set_ylabel("residual, s²"); a2.grid(alpha=.3)
    fig.tight_layout(); fig.savefig("results/fit.png", dpi=200)

if __name__ == "__main__":
    main()
