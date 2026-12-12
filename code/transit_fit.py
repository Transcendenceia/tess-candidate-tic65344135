"""Physical transit fit (batman) on SPOC 2-min PDCSAP around known transits.

Usage:
  python -I transit_fit.py <raw_dir> <tic> <P> <T0> <dur_h> <out_png> [teff] \
      [--fix-a VAL] [--rstar VAL] [--include-one-sided]

Fits Tc, Rp/R*, a/R* (or fixed a/R* via --fix-a), and b (circular orbit,
quadratic limb darkening fixed from Teff) using nonlinear least squares
(scipy.optimize.least_squares) with Jacobian covariance and a fixed-b profile
scan to expose b-a/R*-Rp/R* degeneracy. Skips transits with one-sided OOT
baselines by default (avoiding polynomial extrapolation); pass
--include-one-sided to include them with constant (deg=0) OOT normalisation.
"""
import argparse
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
warnings.filterwarnings("ignore")
import numpy as np
import batman
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from multisector import load

RSUN_REARTH = 109.07637  # IAU nominal R_sun / R_earth


def transit_t14_hours(period_d: float, a_rs: float, rp_rs: float, b: float) -> float:
    """Exact circular total transit duration T14 in hours."""
    inc = np.arccos(np.clip(b / a_rs, 0.0, 1.0))
    arg = np.sqrt(max((1.0 + rp_rs) ** 2 - b ** 2, 0.0)) / (a_rs * np.sin(inc))
    return float((period_d / np.pi) * np.arcsin(np.clip(arg, 0.0, 1.0)) * 24.0)


def safe_cov(jac: np.ndarray, cost: float, n_obs: int, n_par: int):
    jtj = jac.T @ jac
    s2 = 2.0 * cost / max(n_obs - n_par, 1)
    singular = False
    try:
        if np.linalg.cond(jtj) > 1e12:
            raise np.linalg.LinAlgError("ill-conditioned")
        cov = np.linalg.inv(jtj) * s2
    except np.linalg.LinAlgError:
        cov = np.linalg.pinv(jtj) * s2
        singular = True
    diag = np.diag(cov)
    if np.any(diag < 0):
        cov = np.linalg.pinv(jtj) * s2
        diag = np.maximum(np.diag(cov), 0.0)
        singular = True
    return cov, np.sqrt(diag), singular


ap = argparse.ArgumentParser(description="BATMAN transit fit on SPOC 2-min PDCSAP")
ap.add_argument("raw_dir", type=Path)
ap.add_argument("tic", type=int)
ap.add_argument("P", type=float)
ap.add_argument("T0", type=float)
ap.add_argument("dur_h", type=float)
ap.add_argument("out_png")
ap.add_argument("teff", type=float, nargs="?", default=5600.0)
ap.add_argument("--fix-a", type=float, default=None, help="Fix scaled semi-major axis a/R*")
ap.add_argument("--rstar", type=float, default=None, help="Stellar radius in R_sun to print Rp in R_earth")
ap.add_argument("--include-one-sided", action="store_true",
                help="Include transits with one-sided OOT baseline using constant (deg=0) normalisation")
args = ap.parse_args()

raw = args.raw_dir
tic = args.tic
P = args.P
T0 = args.T0
dur = args.dur_h / 24.0
out_png = args.out_png
u1, u2 = (0.40, 0.22) if args.teff > 5200 else (0.46, 0.20)

ts, fs, es = [], [], []
n_used = 0
for p in sorted(raw.glob(f"tess20*{tic:016d}*_lc.fits")):
    t_lc, f_lc, kind, sector = load(p)
    nn = np.arange(int(np.floor((t_lc.min() - T0) / P)), int(np.ceil((t_lc.max() - T0) / P)) + 1)
    for n in nn:
        tc = T0 + n * P
        w = np.abs(t_lc - tc) < 0.9
        oot = w & (np.abs(t_lc - tc) > 0.7 * dur)
        n_in = int(np.sum(np.abs(t_lc[w] - tc) < dur / 2.0))
        if n_in < 50 or oot.sum() < 100:
            continue
        n_pre = int(np.sum(oot & (t_lc < tc)))
        n_post = int(np.sum(oot & (t_lc > tc)))
        one_sided = (n_pre < 20) or (n_post < 20)
        if one_sided and not args.include_one_sided:
            print(f"  skipping S{sector} n={n} (one-sided OOT: pre={n_pre}, post={n_post})")
            continue
        if one_sided:
            base = float(np.median(f_lc[oot]))
            ff = f_lc[w] / base
            det_note = "deg=0 (one-sided)"
        else:
            c = np.polyfit(t_lc[oot] - tc, f_lc[oot], 1)
            ff = f_lc[w] / np.polyval(c, t_lc[w] - tc)
            det_note = "deg=1"
        ts.append(t_lc[w] - n * P)
        fs.append(ff)
        es.append(np.full(w.sum(), 1.4826 * np.median(np.abs(ff[np.abs(t_lc[w] - tc) > 0.7 * dur] - 1.0))))
        n_used += 1
        print(f"  using S{sector} n={n} (in={n_in}, OOT pre={n_pre}, post={n_post}; {det_note})")

t = np.concatenate(ts)
f = np.concatenate(fs)
e = np.concatenate(es)

params = batman.TransitParams()
params.t0 = T0
params.per = P
params.rp = 0.072
params.a = args.fix_a if args.fix_a is not None else 45.0
params.inc = 89.3
params.ecc = 0.0
params.w = 90.0
params.u = [u1, u2]
params.limb_dark = "quadratic"
m = batman.TransitModel(params, t, supersample_factor=3, exp_time=2.0 / 1440.0)


def eval_mdl(tc, rp, a, b):
    params.t0 = tc
    params.rp = rp
    params.a = a
    params.inc = np.degrees(np.arccos(np.clip(b / a, 0.0, 1.0)))
    return m.light_curve(params)


if args.fix_a is not None:
    a_fixed = args.fix_a

    def res_fixed(x):
        return (f - eval_mdl(x[0], x[1], a_fixed, x[2])) / e

    best = None
    for b0 in (0.05, 0.3, 0.55, 0.75):
        r = least_squares(res_fixed, [T0, 0.072, b0], bounds=([T0 - 0.1, 0.01, 0.0], [T0 + 0.1, 0.4, 1.2]))
        if best is None or r.cost < best.cost:
            best = r
    tc_fit, rp_fit, b_fit = best.x
    a_fit = a_fixed
    _, err3, singular = safe_cov(best.jac, best.cost, len(f), 3)
    e_tc, e_rp, e_b = err3
    e_a = 0.0
    n_par = 3
else:
    def res_free(x):
        return (f - eval_mdl(x[0], x[1], x[2], x[3])) / e

    best = None
    for a0 in (45.0, 55.0):
        for b0 in (0.05, 0.3, 0.55, 0.75):
            r = least_squares(res_free, [T0, 0.072, a0, b0],
                              bounds=([T0 - 0.1, 0.01, 3.0, 0.0], [T0 + 0.1, 0.4, 300.0, 1.2]))
            if best is None or r.cost < best.cost:
                best = r
    tc_fit, rp_fit, a_fit, b_fit = best.x
    _, err4, singular = safe_cov(best.jac, best.cost, len(f), 4)
    e_tc, e_rp, e_a, e_b = err4
    n_par = 4

chi2 = 2.0 * best.cost
dof = len(f) - n_par
t14_h = transit_t14_hours(P, a_fit, rp_fit, b_fit)
rho = 3.0 * np.pi * a_fit ** 3 / (6.67430e-8 * (P * 86400.0) ** 2) / 1.408
erho = rho * 3.0 * e_a / a_fit if e_a > 0 else 0.0

a_str = f"{a_fit:.2f} (fixed)" if args.fix_a is not None else f"{a_fit:.1f}±{e_a:.1f}"
rp_str = f" ; Rp = {rp_fit * args.rstar * RSUN_REARTH:.2f} ± {e_rp * args.rstar * RSUN_REARTH:.2f} R_earth" if args.rstar else ""
print(f"TIC {tic} ({n_used} transits): Tc={tc_fit:.5f}±{e_tc:.5f}  Rp/R*={rp_fit:.4f}±{e_rp:.4f}  a/R*={a_str}  b={b_fit:.2f}±{e_b:.2f}")
print(f"  T14={t14_h:.2f} h ; depth≈{rp_fit**2*1e6:.0f} ppm ; implied rho*={rho:.2f}±{erho:.2f} rho_sun ; chi2={chi2:.2f} (chi2/dof={chi2/dof:.3f}){rp_str}")
if singular or b_fit < 0.05 or e_b > 1.0:
    print("  note: fit near boundary / ill-conditioned in b — inspect fixed-b profile below (or pass --fix-a)")

if args.fix_a is None:
    print("  fixed-b profile (exposing b-a/R*-Rp/R* degeneracy):")
    for bf in (0.0, 0.3, 0.5, 0.58, 0.7, 0.8):
        rb = least_squares(lambda y: (f - eval_mdl(y[0], y[1], y[2], bf)) / e,
                           [tc_fit, rp_fit, max(10.0, a_fit)],
                           bounds=([T0 - 0.1, 0.01, 3.0], [T0 + 0.1, 0.4, 300.0]))
        c2b = 2.0 * rb.cost
        t14b = transit_t14_hours(P, rb.x[2], rb.x[1], bf)
        rpb = f"  Rp={rb.x[1] * args.rstar * RSUN_REARTH:.2f} R_earth" if args.rstar else ""
        print(f"    b={bf:.2f}: Rp/R*={rb.x[1]:.4f}  a/R*={rb.x[2]:5.2f}  T14={t14b:.2f} h  chi2={c2b:.2f} (dchi2={c2b - chi2:+.2f}){rpb}")

tt = np.linspace(-0.6, 0.6, 1000) + tc_fit
params.t0, params.rp, params.a = tc_fit, rp_fit, a_fit
params.inc = np.degrees(np.arccos(np.clip(b_fit / a_fit, 0.0, 1.0)))
m2 = batman.TransitModel(params, tt, supersample_factor=3, exp_time=2.0 / 1440.0)

fig, ax = plt.subplots(figsize=(8, 4))
ph = (t - tc_fit) * 24.0
ax.plot(ph, (f - 1.0) * 1e3, ".", ms=1.5, color="0.65")
bins = np.arange(-14, 14.01, 0.33)
idx = np.digitize(ph, bins)
ax.plot(bins[:-1] + 0.165,
        [(np.median(f[idx == i]) - 1.0) * 1e3 if np.any(idx == i) else np.nan for i in range(1, len(bins))],
        "o", color="k", ms=3)
ax.plot((tt - tc_fit) * 24.0, (m2.light_curve(params) - 1.0) * 1e3, "-", color="tab:red")
ax.set_xlim(-14, 14)
ax.set_xlabel("hours from mid-transit")
ax.set_ylabel("ppt")
mode_tag = f"a/R*={a_fit:.2f} fixed" if args.fix_a is not None else f"rho*={rho:.2f}"
ax.set_title(f"TIC {tic} ({n_used} transits)  P={P:.6f} d  Rp/R*={rp_fit:.4f}  b={b_fit:.2f}  T14={t14_h:.2f} h  {mode_tag}", fontsize=8.5)
fig.tight_layout()
fig.savefig(out_png, dpi=110)
