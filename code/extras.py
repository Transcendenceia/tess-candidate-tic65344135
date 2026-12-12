"""Extra characterisation for TIC 65344135/4: Gaia astrophysics, rotation,
search for additional transiting planets, ground visibility of next transits.

Usage: python -I extras.py <raw_dir>
"""
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle, BoxLeastSquares
import astropy.units as u
from astropy.coordinates import SkyCoord, EarthLocation, AltAz, get_sun
from astropy.time import Time
from astroquery.vizier import Vizier

raw = Path(sys.argv[1])
P, T0, DUR = 36.878316, 4315.49149, 5.96 / 24
STARS = {"B135 (TIC 65344135)": (5070615819605297024, 39.307220, -26.314615, 65344135),
         "A134 (TIC 65344134)": (5070615819605296896, 39.308726, -26.315525, 65344134)}

print("=== 1. Gaia DR3 astrophysics ===")
v = Vizier(columns=["**"], row_limit=5, vizier_server="vizier.cfa.harvard.edu")
gaia = {}
for lab, (sid, ra, dec, tic) in STARS.items():
    c = SkyCoord(ra, dec, unit="deg")
    m = v.query_region(c, radius=2 * u.arcsec, catalog="I/355/gaiadr3")[0]
    m = m[m["Source"] == sid][0]
    p = v.query_region(c, radius=2 * u.arcsec, catalog="I/355/paramp")
    pp = None
    if p:
        t = p[0]; t = t[t["Source"] == sid]
        pp = t[0] if len(t) else None
    gaia[lab] = (m, pp)
    keys_m = ["Gmag", "BP-RP", "Plx", "e_Plx", "pmRA", "e_pmRA", "pmDE", "e_pmDE", "RV", "e_RV", "RUWE", "Teff", "logg", "[Fe/H]", "Dist"]
    print(lab, {k: (float(m[k]) if k in m.colnames and np.ma.is_masked(m[k]) is False else None) for k in keys_m if k in m.colnames})
    if pp is not None:
        keys_p = ["Teff", "logg", "[M/H]", "Rad", "Rad-Flame", "Lum-Flame", "Mass-Flame", "Age-Flame", "Evol", "SpType-ELS", "Dist"]
        print("   paramp:", {k: (str(pp[k]) if k in pp.colnames else None) for k in keys_p if k in pp.colnames})
(mB, _), (mA, _) = gaia["B135 (TIC 65344135)"], gaia["A134 (TIC 65344134)"]
dpm = np.hypot(float(mB["pmRA"]) - float(mA["pmRA"]), float(mB["pmDE"]) - float(mA["pmDE"]))
dist_pc = 1000 / np.mean([float(mB["Plx"]), float(mA["Plx"])])
v_tan = 4.74047 * dpm / 1000 * dist_pc
sep_au = 5.86 * dist_pc
v_orb = 29.78 * np.sqrt((0.95 + 0.92) / sep_au)
print(f"Relative proper motion {dpm:.3f} mas/yr -> {v_tan:.2f} km/s tangential at {dist_pc:.0f} pc; "
      f"Keplerian v for {sep_au:.0f} au ≈ {v_orb:.2f} km/s (compatible with a bound pair if comparable or smaller)")

print("\n=== 2. Rotation periods (Lomb-Scargle on SPOC SAP, transits masked) ===")
for lab, (_, _, _, tic) in STARS.items():
    for p in sorted(raw.glob(f"tess20*{tic:016d}*_lc.fits")):
        with fits.open(p) as h:
            d = h[1].data; sec = h[0].header["SECTOR"]
            t = np.array(d["TIME"], float); f = np.array(d["SAP_FLUX"], float); q = np.array(d["QUALITY"])
        ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
        ph = ((t - T0) / P + 0.5) % 1 - 0.5
        ok &= np.abs(ph * P) > DUR
        t, f = t[ok], f[ok] / np.nanmedian(f[ok])
        # remove per-orbit offsets (two orbits per sector) with a linear fit each
        gap = np.argmax(np.diff(t)); segs = [slice(0, gap + 1), slice(gap + 1, None)]
        for s in segs:
            if len(t[s]) > 100:
                f[s] = f[s] / np.polyval(np.polyfit(t[s] - t[s].mean(), f[s], 1), t[s] - t[s].mean())
        fr = np.linspace(1 / 14, 1 / 0.3, 20000)
        pw = LombScargle(t, f).power(fr)
        i = np.argmax(pw)
        amp = 0.5 * (np.percentile(f, 95) - np.percentile(f, 5)) * 1e3
        print(f"  {lab} S{sec}: P_peak = {1/fr[i]:.2f} d, power = {pw[i]:.3f}, semi-amplitude ≈ {amp:.1f} ppt")

print("\n=== 3. Search for additional transiting planets (PDCSAP, 36.9-d transits masked) ===")
for lab, (_, _, _, tic) in STARS.items():
    tt, ff = [], []
    for p in sorted(raw.glob(f"tess20*{tic:016d}*_lc.fits")):
        with fits.open(p) as h:
            d = h[1].data
            t = np.array(d["TIME"], float); f = np.array(d["PDCSAP_FLUX"], float); q = np.array(d["QUALITY"])
        ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
        t, f = t[ok], f[ok] / np.nanmedian(f[ok])
        # 10-min bins + 1-d running median detrend
        idx = np.floor((t - t[0]) / (10 / 1440)).astype(int); n = np.bincount(idx); k = n >= 3
        tb = np.bincount(idx, t)[k] / n[k]; fb = np.bincount(idx, f)[k] / n[k]
        tr = np.array([np.median(fb[np.abs(tb - x) < 0.5]) for x in tb])
        r = fb / tr
        ph = ((tb - T0) / P + 0.5) % 1 - 0.5
        keep = np.abs(ph * P) > 1.5 * DUR
        tt.append(tb[keep]); ff.append(r[keep])
    tt = np.concatenate(tt); ff = np.concatenate(ff)
    bls = BoxLeastSquares(tt, ff)
    periods = np.exp(np.linspace(np.log(0.5), np.log(30), 60000))
    res = bls.power(periods, [0.04, 0.06, 0.08, 0.12, 0.16, 0.22], objective="snr")
    pw = np.asarray(res.power); order = np.argsort(pw)[::-1]
    sde = (pw - pw.mean()) / pw.std()
    shown = []
    for j in order:
        if all(abs(periods[j] / s - round(periods[j] / s)) > 0.02 and abs(s / periods[j] - round(s / periods[j])) > 0.02 for s in shown):
            shown.append(periods[j])
            print(f"  {lab}: P={periods[j]:.4f} d  SDE={sde[j]:.1f}  depth={res.depth[j]*1e6:.0f} ppm  dur={res.duration[j]*24:.1f} h")
        if len(shown) == 3:
            break
    rms = 1.4826 * np.median(np.abs(ff - np.median(ff)))
    print(f"  {lab}: 10-min rms = {rms*1e6:.0f} ppm over {np.ptp(tt):.0f} d baseline ({len(tt)} bins)")

print("\n=== 4. Next transits: visibility from Vila-real and La Silla (geocentric UTC) ===")
target = SkyCoord(39.30722, -26.31462, unit="deg")
geo = EarthLocation.from_geocentric(0 * u.m, 0 * u.m, 0 * u.m)
sites = {"Vila-real": EarthLocation(lat=39.94 * u.deg, lon=-0.10 * u.deg, height=50 * u.m),
         "La Silla": EarthLocation(lat=-29.257 * u.deg, lon=-70.738 * u.deg, height=2400 * u.m)}
for k in range(2, 6):
    tc_bjd = Time(T0 + k * P + 2457000.0, format="jd", scale="tdb", location=geo)
    ltt = tc_bjd.light_travel_time(target, kind="barycentric")
    tc = Time(tc_bjd - ltt, scale="tdb")
    times = tc + np.linspace(-DUR / 2, DUR / 2, 7) * u.day
    line = f"  n=+{k} {tc.utc.iso[:16]} UTC (BJD_TDB {tc_bjd.jd:.5f}):"
    for s, loc in sites.items():
        fr = AltAz(obstime=times, location=loc)
        alt = target.transform_to(fr).alt.deg
        sun = get_sun(times).transform_to(fr).alt.deg
        dark = (sun < -12)
        line += f"  {s}: alt {alt.min():.0f}–{alt.max():.0f}°, dark {dark.mean()*100:.0f}% of transit;"
    print(line)
