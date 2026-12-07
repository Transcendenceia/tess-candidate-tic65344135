#!/usr/bin/env python3
"""Paquete de datos para ExoFOP (TIC 65344135.01): solo datos científicos.
Genera PDF de vetting (desde el README corregido), figuras renombradas,
CSV de efemérides y nota de observación. Sin audio, vídeo ni material de redes."""
import csv, html, json, re, shutil, subprocess, sys
from pathlib import Path

REPO = Path.home() / "astro-hunt/publish/tess-candidate-tic65344135"
OUT = Path.home() / "astro-hunt/publish/exofop-upload"
WORK = OUT / "work"
WORK.mkdir(parents=True, exist_ok=True)
for f in ("ephem.json", "visibility.txt"):
    if (OUT / f).exists():
        shutil.move(str(OUT / f), WORK / f)

eph = json.loads((WORK / "ephem.json").read_text())
vis = (WORK / "visibility.txt").read_text().strip()

FIGS = {"fold_65344135.png": "TIC65344135_phase_fold.png",
        "tfit_65344135.png": "TIC65344135_transit_fit.png",
        "diffimg_65344135.png": "TIC65344135_difference_images.png",
        "multi_65344134.png": "TIC65344134-65344135_all_sectors.png"}
CAPT = {"fold_65344135.png": "Phase-folded transit and phase 0.5 (secondary eclipse check).",
        "tfit_65344135.png": "batman transit fit to the SPOC 2-min data.",
        "diffimg_65344135.png": "Out-of-transit and in-minus-out difference images with Gaia DR3 positions.",
        "multi_65344134.png": "Light curve of every sector with the detected transit events."}
for src, dst in FIGS.items():
    shutil.copy2(REPO / src, OUT / dst)

# Efemérides CSV
with open(OUT / "TIC65344135.01_ephemeris_predictions.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["epoch", "mid_BJD_TDB", "mid_UTC_geocentric", "ingress_UTC", "egress_UTC", "sigma_min"])
    for e in eph:
        w.writerow([e["epoch"], f"{e['bjd_tdb']:.5f}", e["mid_utc"], e["ingress_utc"], e["egress_utc"], e["sigma_min"]])

# Nota de observación
rows = "\n".join(f"  {e['mid_utc']} UTC  (ingress {e['ingress_utc'][11:]}, egress {e['egress_utc'][11:]})  "
                 f"BJD_TDB {e['bjd_tdb']:.5f}  +/-{e['sigma_min']:.0f} min" for e in eph[:6])
note = f"""TIC 65344135.01 - observing note
Community planet candidate identified in public TESS data (not a TOI/CTOI; not yet published).
Author: Jhon Marlon Basayo Del Castillo (independent, Vila-real, Spain). Analysis: https://github.com/Transcendenceia/tess-candidate-tic65344135

Target: TIC 65344135 (Gaia DR3 5070615819605297024), RA 39.30722, Dec -26.31462 (J2000).
Co-moving companion TIC 65344134 at 5.9 arcsec. Difference imaging favours TIC 65344135 as the host at ~3 sigma.

Ephemeris (6 transits, TESS S3, S30, S97 x2, S106, S108):
  P  = 36.878316 +/- 0.000102 d
  Tc = 2461315.49149 +/- 0.00248 BJD_TDB
  Depth ~6000 +/- 600 ppm (crowding-corrected for TIC 65344135); T14 = 5.96 h; b = 0.68 +/- 0.13; Rp ~8.3 R_earth.

Predicted transits (UTC geocentric, barycentric light-travel time applied):
{rows}

No further TESS visits are scheduled through Sector 134, so new transits must come from the ground.
Seeing-limited photometry that resolves the 5.9 arcsec pair would identify the host star.

{vis}

Note: the UTC times in the first version of the public README (17:56 UTC for 2026-12-14) omitted the
barycentric correction; the values above are the corrected ones.
"""
(OUT / "TIC65344135.01_observing_note.txt").write_text(note)


# PDF de vetting desde el README corregido (conversor Markdown mínimo)
def inline(s):
    s = html.escape(s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"`(.+?)`", r"<code>\1</code>", s)
    s = re.sub(r"(https?://[^\s)|]+)", r'<a href="\1">\1</a>', s)
    return s


md = (REPO / "README.md").read_text().splitlines()
out, i = [], 0
while i < len(md):
    ln = md[i]
    if ln.startswith("## Figures"):
        out.append("<h2>Figures</h2>")
        for src in FIGS:
            out.append(f'<figure><img src="file://{REPO / src}"><figcaption>{html.escape(CAPT[src])}</figcaption></figure>')
        i += 1
        while i < len(md) and not md[i].startswith("## "):
            i += 1
        continue
    if ln.startswith("**Status:**"):
        ln = ("**Status:** community planet candidate from public TESS data (not a TOI/CTOI; not yet published "
              "in the refereed literature).")
    if ln.startswith("# "):
        out.append(f"<h1>{inline(ln[2:])}</h1>")
    elif ln.startswith("## "):
        out.append(f"<h2>{inline(ln[3:])}</h2>")
    elif ln.startswith("|"):
        tbl = []
        while i < len(md) and md[i].startswith("|"):
            tbl.append(md[i]); i += 1
        cells = [[c.strip() for c in r.strip("|").split("|")] for r in tbl if not re.match(r"^\|[\s|:-]+\|$", r)]
        h = "".join(f"<th>{inline(c)}</th>" for c in cells[0])
        b = "".join("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>" for r in cells[1:])
        out.append(f"<table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table>")
        continue
    elif re.match(r"^(- |\d+\. )", ln):
        tag = "ol" if ln[0].isdigit() else "ul"
        items = []
        while i < len(md) and re.match(r"^(- |\d+\. )", md[i]):
            items.append(re.sub(r"^(- |\d+\. )", "", md[i])); i += 1
        out.append(f"<{tag}>" + "".join(f"<li>{inline(x)}</li>" for x in items) + f"</{tag}>")
        continue
    elif ln.strip():
        out.append(f"<p>{inline(ln)}</p>")
    i += 1

out.append("<h2>Ground-based observability of the next transits</h2><pre>" + html.escape(vis) + "</pre>")
css = """@page{size:A4;margin:16mm 15mm}body{font-family:Inter,'DejaVu Sans',sans-serif;font-size:9.5pt;color:#111;line-height:1.38}
h1{font-size:15pt;margin:0 0 8px}h2{font-size:11.5pt;margin:14px 0 5px;border-bottom:1px solid #bbb;padding-bottom:2px}
table{border-collapse:collapse;margin:4px 0 8px;width:100%}td,th{border:1px solid #ccc;padding:3px 5px;text-align:left;vertical-align:top}
th{background:#f1f1f1}figure{margin:8px 0;page-break-inside:avoid}img{max-width:100%;max-height:118mm}
figcaption{font-size:8.5pt;color:#444}pre{font-size:7.6pt;background:#f6f6f6;padding:6px;white-space:pre-wrap}a{color:#1a4f9c}
ul,ol{margin:3px 0 6px 18px;padding:0}p{margin:4px 0}"""
page = WORK / "vetting.html"
page.write_text(f"<!doctype html><html><head><meta charset='utf-8'><style>{css}</style></head><body>{''.join(out)}</body></html>")
pdf = OUT / "TIC65344135.01_vetting_summary.pdf"
subprocess.run(["chromium", "--headless=new", "--disable-gpu", "--no-pdf-header-footer",
                "--allow-file-access-from-files", f"--print-to-pdf={pdf}", page.as_uri()],
               check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=120)
print(json.dumps({"files": sorted(p.name for p in OUT.iterdir() if p.is_file())}))
