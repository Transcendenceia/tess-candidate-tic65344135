"""Difference-image source localisation for a transit using SPOC 2-min TPFs.

Usage: python -I tpf_diff.py <out_dir> <tic> <P> <T0> <dur_h> <ra1,dec1,label1> <ra2,dec2,label2> [...]
Downloads TPFs for all SPOC sectors of <tic>, builds in-minus-out difference
images per transit, fits a 2-component Gaussian-PRF model at the Gaia positions
of the candidate host stars, and reports which star carries the flux deficit.
"""
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astroquery.mast import Observations
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
tic = int(sys.argv[2]); P, T0, dur = float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]) / 24
stars = []
for s in sys.argv[6:]:
    ra, dec, lab = s.split(",")
    stars.append((float(ra), float(dec), lab))

import os
_local = os.environ.get("TPF_FILES")
if _local:
    tpfs = [dict(productFilename=Path(x).name, dataURI=None, _path=x) for x in _local.split(",")]
else:
    obs = Observations.query_criteria(obs_collection="TESS", target_name=str(tic), dataproduct_type="timeseries",
                                      provenance_name="SPOC")
    prods = Observations.get_product_list(obs)
    tpfs = [p for p in prods if str(p["productFilename"]).endswith("_tp.fits") and "fast" not in str(p["productFilename"])]
print(f"TIC {tic}: {len(tpfs)} TPFs")


def model(params, xx, yy, pos):
    sig, bkg = params[0], params[1]
    amps = params[2:]
    m = np.full_like(xx, bkg, dtype=float)
    for a, (px, py) in zip(amps, pos):
        m += a * np.exp(-((xx - px) ** 2 + (yy - py) ** 2) / (2 * sig ** 2))
    return m


results = []
for p in tpfs:
    dest = Path(p["_path"]) if isinstance(p, dict) and p.get("_path") else out / str(p["productFilename"])
    if not dest.exists():
        Observations.download_file(p["dataURI"], local_path=str(dest))
    with fits.open(dest, memmap=False) as h:
        d = h[1].data
        t = np.array(d["TIME"], float); fl = np.array(d["FLUX"], float); q = np.array(d["QUALITY"])
        w = WCS(h[2].header)
        sector = h[0].header["SECTOR"]
    ok = np.isfinite(t) & (q == 0) & np.all(np.isfinite(fl.reshape(len(t), -1)), axis=1)
    cad = float(np.median(np.diff(t[ok])))
    min_in = max(4, int(0.5 * dur * 0.7 / cad)); min_out = max(10, int(0.5 * 1.0 / cad))
    t, fl = t[ok], fl[ok]
    ny, nx = fl.shape[1:]
    yy, xx = np.mgrid[0:ny, 0:nx].astype(float)
    pos = [w.all_world2pix([[ra, dec]], 0)[0] for ra, dec, _ in stars]
    n0 = int(np.floor((t.min() - T0) / P)); n1 = int(np.ceil((t.max() - T0) / P))
    for n in range(n0, n1 + 1):
        tc = T0 + n * P
        inn = np.abs(t - tc) < dur * 0.35
        oot = (np.abs(t - tc) > dur * 0.75) & (np.abs(t - tc) < dur * 0.75 + 0.5)
        if inn.sum() < min_in or oot.sum() < min_out:
            continue
        img_oot = np.median(fl[oot], axis=0)
        diff = img_oot - np.median(fl[inn], axis=0)       # positive where flux was lost
        # empirical noise: same in/out windows at random epochs far from any transit
        rng = np.random.default_rng(sector * 1000 + n)
        fakes = []
        phase = ((t - T0) / P + 0.5) % 1 - 0.5
        far = np.abs(phase * P) > dur + 0.6
        cand = t[far]
        for tf in rng.choice(cand, size=min(300, len(cand)), replace=False):
            fi = np.abs(t - tf) < dur * 0.35
            fo = (np.abs(t - tf) > dur * 0.75) & (np.abs(t - tf) < dur * 0.75 + 0.5)
            if fi.sum() < 0.8 * inn.sum() or fo.sum() < 0.7 * oot.sum():
                continue
            if np.any(np.abs(((t[fi | fo] - T0) / P + 0.5) % 1 - 0.5) * P < dur):
                continue
            fakes.append(np.median(fl[fo], axis=0) - np.median(fl[fi], axis=0))
        fakes = np.array(fakes)
        noise = np.maximum(np.std(fakes, axis=0), 1e-3)
        # PRF width from out-of-transit image
        p0 = [0.8, np.percentile(img_oot, 10)] + [img_oot.max()] * len(pos)
        r_oot = least_squares(lambda x: ((model(x, xx, yy, pos) - img_oot) / np.sqrt(np.abs(img_oot) + 10)).ravel(),
                              p0, bounds=([0.3, -np.inf] + [0] * len(pos), [3, np.inf] + [np.inf] * len(pos)))
        sig = r_oot.x[0]
        # fit difference image with fixed sigma: one-star models and joint
        chi = {}
        for k, (_, _, lab) in enumerate(stars):
            def res1(x, k=k):
                amps = [0.0] * len(pos); amps[k] = x[1]
                return ((model([sig, x[0]] + amps, xx, yy, pos) - diff) / noise).ravel()
            r1 = least_squares(res1, [0.0, diff.max()])
            chi[lab] = (np.sum(r1.fun ** 2), r1.x[1])
        # flux-weighted centroid of difference image vs star positions (within 2.5 px of target)
        cx, cy = np.mean([pp[0] for pp in pos]), np.mean([pp[1] for pp in pos])
        m = ((xx - cx) ** 2 + (yy - cy) ** 2 < 2.5 ** 2) & (diff > 0)
        dcx = np.sum(diff[m] * xx[m]) / np.sum(diff[m]); dcy = np.sum(diff[m] * yy[m]) / np.sum(diff[m])
        snr = np.sum(diff[m]) / np.sqrt(np.sum(noise[m] ** 2))
        results.append(dict(sector=sector, n=n, chi=chi, centroid=(dcx, dcy), pos=pos, snr=snr,
                            diff=diff, oot=img_oot, noise=noise, sig=sig, xx=xx, yy=yy, nfake=len(fakes), wcs=w))
        labs = [s[2] for s in stars]
        print(f"  S{sector} n={n:3d} diffSNR={snr:5.1f} sigPRF={sig:.2f}px  " +
              "  ".join(f"chi2[{l}]={chi[l][0]:8.1f}" for l in labs) +
              f"   Δchi2({labs[0]}-{labs[1]})={chi[labs[0]][0]-chi[labs[1]][0]:+.1f}")

labs = [s[2] for s in stars]
ra0, dec0 = stars[0][0], stars[0][1]
cosd = np.cos(np.radians(dec0))


def sky2pix(r, dra_as, ddec_as):
    return r["wcs"].all_world2pix([[ra0 + dra_as / 3600.0 / cosd, dec0 + ddec_as / 3600.0]], 0)[0]


def fit_subset(sub, title, verbose=True):
    """Joint fixed-position and free-position fits with independent per-transit background and amplitude."""
    n_tr = len(sub)
    n_st = len(labs)

    def stacked_res(x, which):
        out_r = []
        for idx, r in enumerate(sub):
            if which is None:
                step = 1 + n_st
                bkg = x[idx * step]
                amps = list(x[idx * step + 1:(idx + 1) * step])
            else:
                bkg = x[2 * idx]
                amps = [0.0] * n_st
                amps[which] = x[2 * idx + 1]
            m = model([r["sig"], bkg] + amps, r["xx"], r["yy"], r["pos"])
            out_r.append(((m - r["diff"]) / r["noise"]).ravel())
        return np.concatenate(out_r)

    st = {}
    for k, l in enumerate(labs):
        x0 = []
        for r in sub:
            x0.extend([0.0, max(float(r["diff"].max()), 1.0)])
        rr = least_squares(lambda x, k=k: stacked_res(x, k), x0)
        st[l] = (float(np.sum(rr.fun ** 2)), rr.x[1::2])

    x0_j = []
    for r in sub:
        x0_j.extend([0.0] + [max(float(r["diff"].max()) / n_st, 1.0)] * n_st)
    rj = least_squares(lambda x: stacked_res(x, None), x0_j)
    # Null model: independent background per transit, zero source amplitude
    rnull = least_squares(
        lambda b: np.concatenate([((b[i] - r["diff"]) / r["noise"]).ravel() for i, r in enumerate(sub)]),
        np.zeros(n_tr),
    )
    nullchi = float(np.sum(rnull.fun ** 2))
    npix = sum(r["diff"].size for r in sub)
    dchi = st[labs[0]][0] - st[labs[1]][0]

    # Free-position single-source fit: shared (dRA*cosd, dDec), independent (bkg_i, amp_i) per transit
    def free_res(x):
        dra_as, ddec_as = x[0], x[1]
        out_r = []
        for idx, r in enumerate(sub):
            bkg, amp = x[2 + 2 * idx], x[2 + 2 * idx + 1]
            px, py = sky2pix(r, dra_as, ddec_as)
            m = bkg + amp * np.exp(-((r["xx"] - px) ** 2 + (r["yy"] - py) ** 2) / (2.0 * r["sig"] ** 2))
            out_r.append(((m - r["diff"]) / r["noise"]).ravel())
        return np.concatenate(out_r)

    best = None
    amps0 = [max(float(r["diff"].max()), 1.0) for r in sub]
    scale = [5.0, 5.0] + [1.0, 10.0] * n_tr
    for g in [(0.0, 0.0), (5.0, -3.0), (10.0, 10.0), (-10.0, 10.0), (10.0, -10.0), (-10.0, -10.0)]:
        x0_f = [g[0], g[1]]
        for a0 in amps0:
            x0_f.extend([0.0, a0])
        rf = least_squares(free_res, x0_f, x_scale=scale)
        if best is None or rf.cost < best.cost:
            best = rf
    rf = best
    J = rf.jac
    dof_f = max(len(rf.fun) - len(rf.x), 1)
    chi2_f = float(np.sum(rf.fun ** 2))
    covm = np.linalg.inv(J.T @ J) * (chi2_f / dof_f)
    cov_pos = covm[:2, :2]
    inv_cov_pos = np.linalg.inv(cov_pos)
    ex, ey = float(np.sqrt(cov_pos[0, 0])), float(np.sqrt(cov_pos[1, 1]))
    corr_xy = float(cov_pos[0, 1] / (ex * ey))
    dra, ddec = float(rf.x[0]), float(rf.x[1])

    star_stats = []
    for ra, dec, l in stars:
        sx = (ra - ra0) * 3600.0 * cosd
        sy = (dec - dec0) * 3600.0
        dx = np.array([dra - sx, ddec - sy])
        dist_as = float(np.hypot(dx[0], dx[1]))
        d_maha = float(np.sqrt(dx @ inv_cov_pos @ dx))
        p_2d = float(np.exp(-0.5 * d_maha ** 2))
        star_stats.append((l, dist_as, d_maha, p_2d))

    if verbose:
        print(f"{title} ({n_tr} transits, {npix} pix, independent per-transit bkg & amp): "
              f"null chi2={nullchi:.1f}; "
              + "; ".join(f"only {l}: chi2={st[l][0]:.1f}" for l in labs)
              + f"; joint chi2={np.sum(rj.fun**2):.1f}")
        print(f"  Δchi2 ({labs[0]} only - {labs[1]} only) = {dchi:+.2f}  (negative favours {labs[0]})")
        print(f"  FREE-POSITION rel. to {labs[0]}: dRA*cosδ={dra:+.2f}±{ex:.2f}\", "
              f"dDec={ddec:+.2f}±{ey:.2f}\" (corr={corr_xy:+.2f}); chi2={chi2_f:.1f}")
        for l, dist_as, d_maha, p_2d in star_stats:
            print(f"    distance to {l}: {dist_as:.2f}\" (2D Mahalanobis={d_maha:.2f}, nominal 2D p={p_2d:.3g})")
    return dchi, dra, ddec, ex, ey, star_stats


if results:
    fit_subset(results, "STACKED", verbose=True)
    tot = {l: float(sum(r["chi"][l][0] for r in results)) for l in labs}
    print("SUM OF PER-TRANSIT chi2:", {l: round(v, 2) for l, v in tot.items()},
          " Δchi2 =", round(tot[labs[0]] - tot[labs[1]], 2), f"(negative favours {labs[0]})")
    # centroid offsets in arcsec relative to each star (21 arcsec/px nominal)
    for k, l in enumerate(labs):
        offs = np.array([np.hypot(r["centroid"][0] - r["pos"][k][0], r["centroid"][1] - r["pos"][k][1]) for r in results]) * 21.0
        print(f"  diff-centroid offset from {l}: mean {offs.mean():.1f}\" (per transit {np.round(offs, 1)})")

    if len(results) > 1:
        print("LEAVE-ONE-OUT DIAGNOSTICS (independent per-transit bkg & amp):")
        for drop_i, r_drop in enumerate(results):
            sub = [r for j, r in enumerate(results) if j != drop_i]
            dchi, dra, ddec, ex, ey, sstats = fit_subset(sub, f"drop S{r_drop['sector']} n={r_drop['n']}", verbose=False)
            dist_txt = ", ".join(f"{l}={d:.2f}\" (Maha={m:.2f})" for l, d, m, _ in sstats)
            print(f"  omit S{r_drop['sector']:3d} n={r_drop['n']:3d}: Δchi2({labs[0]}-{labs[1]})={dchi:+.2f}; "
                  f"free ({dra:+.2f}±{ex:.2f}\", {ddec:+.2f}±{ey:.2f}\"); {dist_txt}")

    r = max(results, key=lambda r: r["snr"])
    fig, ax = plt.subplots(1, 2, figsize=(9, 4))
    for a, img, ttl in ((ax[0], r["oot"], "out-of-transit"), (ax[1], r["diff"], f"difference S{r['sector']} n={r['n']}")):
        a.imshow(img, origin="lower", cmap="viridis"); a.set_title(ttl, fontsize=9)
        for (px, py), (_, _, lab), c in zip(r["pos"], stars, ["r", "w", "c", "m"]):
            a.plot(px, py, "x", color=c, ms=9, mew=2); a.text(px + 0.3, py + 0.3, lab, color=c, fontsize=8)
        a.plot(*r["centroid"], "+", color="orange", ms=12, mew=2)
    fig.tight_layout(); fig.savefig(out / f"diffimg_{tic}.png", dpi=80)
