"""Field-population check for Gaia DR4 RVS formal error scaling around TIC 65344135.

Usage: python -I gaia_dr4_rv_population.py <dir_with_rv_field_and_field_bright_csv>
"""
import sys
from pathlib import Path
import numpy as np
from astropy.table import Table

DATA_DIR = Path(sys.argv[1])
rv = Table.read(DATA_DIR / "rv_field.csv", format="ascii.csv")
br = Table.read(DATA_DIR / "field_bright.csv", format="ascii.csv")
brg = np.array(br["phot_g_mean_mag"], float)
HOST = 5070615819605297024
ra0 = np.radians(np.array(br["ra"], float))
de0 = np.radians(np.array(br["dec"], float))


def neighbours(ra, dec, g, rmax=8.0, dg=1.5):
    r1, d1 = np.radians(ra), np.radians(dec)
    cos_sep = np.sin(d1) * np.sin(de0) + np.cos(d1) * np.cos(de0) * np.cos(ra0 - r1)
    sep = np.degrees(np.arccos(np.clip(cos_sep, -1.0, 1.0))) * 3600.0
    m = (sep > 0.05) & (sep < rmax) & (brg < g + dg)
    return m.sum(), (sep[m].min() if m.any() else np.nan)


cols = (
    "ra", "dec", "phot_g_mean_mag", "rv_chisq_pvalue", "rv_uwe_robust",
    "rv_std_dev_robust", "rv_mean_of_errors_robust",
    "rv_nb_deblended_transits", "rv_nb_stat_transits_robust",
)
a = {k: np.array(rv[k], float) for k in cols}
sid = np.array(rv["source_id"], dtype=np.int64)
nbs = np.array([neighbours(x, y, z) for x, y, z in zip(a["ra"], a["dec"], a["phot_g_mean_mag"])])
n_nb, sep_nb = nbs[:, 0], nbs[:, 1]
p, uwe = a["rv_chisq_pvalue"], a["rv_uwe_robust"]
exc = np.sqrt(np.clip(a["rv_std_dev_robust"] ** 2 - a["rv_mean_of_errors_robust"] ** 2, 0.0, None))
fdeb = a["rv_nb_deblended_transits"] / a["rv_nb_stat_transits_robust"]
i = int(np.where(sid == HOST)[0][0])

print(f"field: {len(sid)} stars (4 deg, G 12.3-13.3, template Teff 5000-6250 K, >=20 RVS transits)")
print(f"host: p={p[i]:.1e} uwe={uwe[i]:.2f} excess={exc[i]:.1f} km/s deblended={fdeb[i]:.2f} nb<8\"={int(n_nb[i])} sep={sep_nb[i]:.1f}\"")
subsets = [
    ("all", np.ones_like(p, bool)),
    ("no nb <8\"", n_nb == 0),
    ("with nb <8\" dG<1.5", n_nb > 0),
    ("nb at 3-8\"", (n_nb > 0) & (sep_nb >= 3.0)),
    ("deblended >0.1", fdeb > 0.1),
]
for label, m in subsets:
    m = m & np.isfinite(p)
    print(
        f"  {label:20s} n={m.sum():4d}  p<1e-6: {(p[m] < 1e-6).mean() * 100:5.1f}%  "
        f"p<=8e-10: {(p[m] <= 8.1e-10).mean() * 100:5.1f}%  "
        f"uwe>={uwe[i]:.2f}: {(uwe[m] >= uwe[i]).mean() * 100:5.1f}%  median_uwe={np.median(uwe[m]):.2f}"
    )
