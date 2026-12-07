"""Gaia DR4 RVS epoch radial-velocity vetting for TIC 65344135 and TIC 65344134.

Fits a phase-locked circular orbit at the TESS transit ephemeris (P = 36.878316 d),
computes Lomb-Scargle periodograms, flags outliers, checks common-epoch correlation,
and computes 2-sigma companion mass upper limits (both m << M* and exact mass function).

Usage: python -I gaia_dr4_rv_fold.py <data_dir> <out_png>
"""
import csv
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from astropy.timeseries import LombScargle  # noqa: E402

DATA_DIR = Path(sys.argv[1])
OUT_PNG = Path(sys.argv[2])

P = 36.878316
TC = 2461315.49149 - 2455197.5  # BJD_TDB -> Gaia epoch time (BJD - 2455197.5)
SCALE = 1.24  # median field rv_uwe_robust for 1,249 stars of similar G and Teff

G_SI = 6.67430e-11
MSUN_KG = 1.98847e30
MJUP_KG = 1.89813e27


def load(sid: int):
    for name in (f"gaia_dr4_rv_epoch_{sid}.csv", f"rv_epoch_{sid}.csv"):
        p = DATA_DIR / name
        if p.exists():
            path = p
            break
    else:
        raise FileNotFoundError(f"No epoch RV CSV found for {sid} in {DATA_DIR}")
    with path.open() as fh:
        rows = list(csv.DictReader(fh))
    out, tid = [], []
    for r in rows:
        if r["rv_validity_flag"] != "True" or not r["radial_velocity"]:
            continue
        out.append((
            float(r["obs_time_rv"]),
            float(r["radial_velocity"]),
            float(r["radial_velocity_error"]),
            float(r["rv_outlier_probability"] or 0.0),
            int(r["outlier_status"] or 0),
            float(r["expected_sig_to_noise"] or np.nan),
        ))
        tid.append(r["transit_id"])
    return np.array(out, float), tid, len(rows)


def circ_fit(t, v, e):
    """Fit v(t) = gamma - K sin(2*pi*(t - Tc)/P) + c cos(2*pi*(t - Tc)/P)."""
    ph = 2.0 * np.pi * (t - TC) / P
    design = np.vstack([np.ones_like(t), -np.sin(ph), np.cos(ph)]).T
    w = 1.0 / e**2
    cov = np.linalg.inv(design.T @ (design * w[:, None]))
    coef = cov @ (design.T @ (w * v))
    chi2 = float(np.sum(((v - design @ coef) / e) ** 2))
    return coef, np.sqrt(np.diag(cov)), chi2


def mass_limit_mjup(k_kms: float, mstar_msun: float):
    fm = (P * 86400.0) * (k_kms * 1e3) ** 3 / (2.0 * math.pi * G_SI)
    m_approx = (fm * (mstar_msun * MSUN_KG) ** 2) ** (1.0 / 3.0)
    m_exact = m_approx
    for _ in range(25):
        m_exact = (fm * (mstar_msun * MSUN_KG + m_exact) ** 2) ** (1.0 / 3.0)
    return m_approx / MJUP_KG, m_exact / MJUP_KG


targets = (
    (5070615819605297024, "TIC 65344135 (favoured host)", (0.89, 0.95, 0.97)),
    (5070615819605296896, "TIC 65344134 (5.9\" companion)", (0.90, 0.95)),
)

res = {}
fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.6))
for col, (sid, label, masses) in enumerate(targets):
    arr, tid, n_all = load(sid)
    t, v, e, pout, ostat, snr = arr.T
    e_scaled = e * SCALE
    med = np.median(v)
    mad_sig = 1.4826 * np.median(np.abs(v - med))
    z = (v - med) / e_scaled
    good = (np.abs(z) < 4.0) & (ostat == 0)

    c_all, ce_all, _ = circ_fit(t, v, e_scaled)
    c, ce, chi2 = circ_fit(t[good], v[good], e_scaled[good])
    w_good = 1.0 / e_scaled[good] ** 2
    chi2_const = float(np.sum(((v[good] - np.average(v[good], weights=w_good)) / e_scaled[good]) ** 2))

    ls = LombScargle(t[good], v[good], e_scaled[good])
    freq, power = ls.autopower(minimum_frequency=1 / 2000, maximum_frequency=1 / 1.05, samples_per_peak=20)
    ib = int(np.argmax(power))
    fap = float(ls.false_alarm_probability(power[ib]))

    kmax = abs(c[1]) + 2.0 * ce[1]
    print(f"== {label} (Gaia DR4 {sid}): {n_all} epochs, {len(t)} valid, {good.sum()} clean")
    print(f"   median={med:.2f} km/s, MAD-sigma={mad_sig:.2f}, mean_err={np.mean(e):.2f} (x{SCALE}={np.mean(e_scaled):.2f})")
    print(f"   all valid: K={c_all[1]:+.2f}+/-{ce_all[1]:.2f} km/s, cos={c_all[2]:+.2f}+/-{ce_all[2]:.2f}")
    print(f"   clean:     K={c[1]:+.2f}+/-{ce[1]:.2f} km/s, cos={c[2]:+.2f}+/-{ce[2]:.2f}, chi2={chi2:.1f} vs const {chi2_const:.1f}")
    lims = ", ".join(f"M*={ms}: {mass_limit_mjup(kmax, ms)[0]:.1f}/{mass_limit_mjup(kmax, ms)[1]:.1f} MJup" for ms in masses)
    print(f"   2-sigma K < {kmax:.2f} km/s -> m sin i (approx/exact): {lims}")
    print(f"   periodogram peak P={1/freq[ib]:.2f} d (power={power[ib]:.2f}, FAP={fap:.2g}); power at P_tr={np.interp(1/P, freq, power):.3f}")

    res[sid] = dict(t=t, z=z, good=good)
    ax = axes[0, col]
    phase = ((t - TC) / P) % 1.0
    ax.errorbar(phase[good], v[good], e_scaled[good], fmt="o", ms=4, color="#1f77b4", label=f"clean ({good.sum()})")
    ax.errorbar(phase[~good], v[~good], e_scaled[~good], fmt="x", ms=6, color="#d62728", label=f"excluded ({(~good).sum()})")
    xx = np.linspace(0, 1, 200)
    ax.plot(xx, c[0] - c[1] * np.sin(2 * np.pi * xx) + c[2] * np.cos(2 * np.pi * xx), "k-", lw=1.5, label="circular fit")
    ax.set_title(f"{label}: K = {c[1]:+.2f} ± {ce[1]:.2f} km/s", fontsize=10.5)
    ax.set_xlabel(f"Orbital phase (P = {P:.3f} d, transit at 0)")
    ax.set_ylabel("Radial velocity (km/s)")
    ax.legend(fontsize=8, frameon=True, loc="lower right" if col == 0 else "upper right")

    axp = axes[1, col]
    axp.plot(1.0 / freq, power, color="#1f77b4", lw=0.8)
    axp.set_xscale("log")
    axp.axvline(P, color="#d62728", ls=":", lw=1.3, label=f"P = {P:.2f} d")
    axp.set_title(f"Lomb-Scargle periodogram — {label.split(' (')[0]}", fontsize=10.5)
    axp.set_xlabel("Period (d)")
    axp.set_ylabel("Power")
    axp.legend(fontsize=8, frameon=True)

h, nb = res[5070615819605297024], res[5070615819605296896]
th = {round(x, 2): i for i, x in enumerate(h["t"])}
common = [(i, th[round(x, 2)]) for i, x in enumerate(nb["t"]) if round(x, 2) in th]
if common:
    zz = np.array([(h["z"][j], nb["z"][i]) for i, j in common])
    print(f"== common epochs: {len(common)}, z correlation r={np.corrcoef(zz.T)[0, 1]:+.2f}")

fig.tight_layout()
fig.savefig(OUT_PNG, dpi=130)
