# TIC 65344135.01 — a 36.88-day transiting planet candidate on a 5.9″ co-moving stellar pair

**Status:** community planet candidate (not confirmed). Prepared for submission as a CTOI to ExoFOP-TESS.
**Authors:** Jhon Marlon Basayo Del Castillo (independent researcher, Trascendent, Vila-real, Spain) · analysis assisted by an AI agent (Angie / OpenClaw)
**Date:** 2026-11-30

## Summary
We searched the public TESS Sector 106 SPOC 2-min light curves (12,988 stars) for non-periodic, single-transit-like events and then followed up the candidates across all available sectors. That search turned up a periodic, flat-bottomed transit signal on the co-moving pair TIC 65344135 / TIC 65344134 (Gaia DR3 5070615819605297024 / 5070615819605296896; separation 5.86″, ~2,140 au projected at ~365 pc).

When this note was written (2026-11-30), we found no SPOC TCE for this target in any single-sector run from S97 to S108 or in the multi-sector runs S1–S92 and S1–S96. It is also absent from the TOI and CTOI lists and from the Gaia DR3 eclipsing-binary, Prša+2022 TESS EB and Planet Hunters TESS catalogues. A likely reason SPOC missed it is that both Sector 97 transits fall at the edges of data gaps and Sectors 106 and 108 contain one transit each.

## Ephemeris (6 transits, 2018–2026)
| quantity | value |
|---|---|
| P | 36.878316 ± 0.000102 d |
| Tc | 2461315.49149 ± 0.00248 BJD_TDB |
| Transits | S3 (QLP), S30 (QLP), S97 ×2, S106 and S108 (SPOC 2-min); the S107 epoch falls in the mid-sector gap |
| O−C | rms 7 min, χ²_red = 0.76 (no TTVs detected) |
| Next transits (UTC) | 2026-12-14 17:56 · 2027-01-20 15:00 · 2027-02-26 12:05 · 2027-04-04 09:10 (±4 min, ~6 h long) |

## Transit model (batman, quadratic LD, circular; SPOC 2-min, 4 transits)
| quantity | value |
|---|---|
| Rp/R* | 0.0784 ± 0.0032 |
| depth | ~6000 ± 600 ppm (PDCSAP, crowding-corrected for TIC 65344135) |
| T14 | 5.96 h |
| b | 0.68 ± 0.13 |
| a/R* | 39.6 ± 6.3 |
| ρ* (from transit) | 0.61 ± 0.29 ρ☉, consistent with a G dwarf (TIC: R* = 0.99 R☉, Teff = 5539 K) |
| Rp | 8.5 ± 0.6 R⊕ if the host is TIC 65344135 (8.1 R⊕ if it is TIC 65344134) |
| a, Teq, S | 0.213 au, ~575 K (A = 0), ~18 S⊕ |

## Vetting
- **Secondary eclipse:** none at phase 0.5 (−214 ± 236 ppm).
- **Odd/even depths:** consistent in the SPOC data (7148, 7800 and 7089 ppm in the TIC 65344134 aperture).
- **Instrumental systematics:** a median stack of 300–400 quiet stars on the same camera/CCD shows nothing at the S106 epoch (+0.03σ, against −2.4 to −4.8σ for the candidate).
- **Pixel-level localisation:** we built in-minus-out difference images from four SPOC TPF transits, with noise calibrated on 300 injected null epochs per TPF. The signal is detected at Δχ² ≈ 107 against the null model. A free-position source fit places it 2.0″ ± 1.6″ from TIC 65344135 (1.2σ) and 3.8″ from TIC 65344134 (2.3σ). This confines the source to the pair but does not identify the host conclusively.
- **Contaminants:** the only other Gaia sources within 60″ (G = 19.7 and 21.5) would need depths above 100 %. The brightest stars further out are at ≥141″ and are excluded by the localisation.
- **Catalogues:** Gaia DR3 classifies TIC 65344135 as SOLAR_LIKE (rotational) variable. Neither star appears in an eclipsing-binary catalogue, and both have RUWE of about 1.0.

## Caveats and requested follow-up
1. The host is ambiguous between the two components. Seeing-limited ground-based photometry during transit can resolve the 5.9″ pair.
2. A bound or hierarchical eclipsing binary cannot be excluded without RV or high-resolution imaging. The expected RV semi-amplitude is about 10–20 m/s for a sub-Saturn mass.
3. The depths depend on the TIC crowding correction (CROWDSAP 0.45/0.56).

## Figures
- `fold_65344135.png`: phase-folded transit and phase 0.5
- `tfit_65344135.png`: batman fit to the SPOC 2-min data
- `multi_65344134.png`: every sector's light curve with the detected events
- `diffimg_65344135.png`: out-of-transit and difference images with the Gaia positions

## Data
All data are public TESS products from MAST: SPOC 2-min light curves and TPFs, and QLP and TESS-SPOC FFI light curves. The analysis code is available on request.
