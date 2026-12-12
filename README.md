# TIC 65344135.01 — a 36.88-day transiting planet candidate on a 5.9″ co-moving stellar pair

**Status:** community planet candidate (not confirmed; not a TOI or CTOI as of 2026-12-08). Observing notes and vetting files posted on [ExoFOP-TESS](https://exofop.ipac.caltech.edu/tess/target.php?id=65344135) (tag `486111`, note `48283`; Gaia DR4 follow-up tag `486831`, note `48523`).
**Authors:** Jhon Marlon Basayo Del Castillo (independent researcher, Trascendent, Vila-real, Spain) · analysis assisted by an AI agent (Angie / OpenClaw)
**Date:** 2026-11-30 (updated 2026-12-08 with Gaia DR4 epoch radial-velocity, photometry and astrometry vetting; 2026-12-10 prior public detections credited; 2026-12-12 transit model, difference-image localisation and Gaia DR4 diagnostics refined after cross-check with `maxthegreat2023/TIC-65344135.01`)

## Summary
We searched the public TESS Sector 106 SPOC 2-min light curves (12,988 stars) for non-periodic, single-transit-like events and then followed up the candidates across all available sectors. That search turned up a periodic, flat-bottomed transit signal on the co-moving pair TIC 65344135 / TIC 65344134 (Gaia DR3 5070615819605297024 / 5070615819605296896; separation 5.86″, ~2,140 au projected at ~365 pc).

When this note was written (2026-11-30), we found no SPOC TCE for this target in any single-sector run from S97 to S108 or in the multi-sector runs S1–S92 and S1–S96. It is also absent from the TOI and CTOI lists and from the published Gaia DR3 eclipsing-binary, Prša+2022 TESS EB and Planet Hunters TESS catalogues (our initial check did not query live Zooniverse Talk threads or AAVSO forums; see below). A likely reason SPOC missed it is that both Sector 97 transits fall at the edges of data gaps and Sectors 106 and 108 contain one transit each.

## Prior and independent public detections (added 2026-12-10)
Our 2026-11-30 repository and 2026-12-02 ExoFOP upload were produced independently, but **earlier public reports of the same transit signal exist** and deserve explicit credit:

- **Planet Hunters TESS (Zooniverse Talk, [Subject 125276922 / TIC 65344135](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/4138090)):** `@safitoledo` flagged the Sector 106 dip on **2026-09-20** (and on the neighbour in [discussion 4138488](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/4138488)), and `@paulearth` linked the S97 and S106 transits on **2026-10-01** with an estimated period of `P ≈ 36.86 d`.
- **AAVSO forum & Observing Campaign #942:** **Maxwell Gergely** (`@mgergely`) reported the 6-transit signal (`P = 36.878 d`) on **2026-10-30** in [AAVSO forum topic #5483](https://forums.aavso.org/t/tic-65344135-a-possible-transit-candidate-dip-on-7-nov-2026/5483), and with **Dr. Dennis Conti** (ExoFOP SG1) launched [AAVSO Observing Campaign #942](https://apps.aavso.org/v2/campaigns/942) (active 2026-11-02 to 2026-12-17; [forum topic #5519](https://forums.aavso.org/t/observing-campaign-942-photometry-requested-for-long-period-candidate-exoplanet-tic-65344135/5519)), targeting the 2026-11-07 and 2026-12-14 (17:50 UTC) transits to separate the 5.9″ pair.
- **Concurrent independent checks (S108, Dec 2026):** In [Subject 127393739 / TIC 65344134](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/4190892), `@Maxthegreat123` (`morrill`, Maximus Morrill) published an independent analysis of the four SPOC transits ([GitHub repository](https://github.com/maxthegreat2023/TIC-65344135.01) and [ExoFOP-TESS](https://exofop.ipac.caltech.edu/tess/target.php?id=65344135), tag `487171`, note `48663`, posted 2026-12-10), treating the host assignment as unresolved and opening a technical cross-check that prompted the 2026-12-12 refinements below. Independent centroid checks in the same thread by `@exopt` (`Tess-CentroidVetting`, 2026-12-03) and `@orionlee` (`TESSPositionalProbability`, 2026-12-04, `P = 36.8785 d`) favoured TIC 65344135 over TIC 65344134.

## Ephemeris (6 transits, 2018–2026)
| quantity | value |
|---|---|
| P | 36.878316 ± 0.000102 d |
| Tc | 2461315.49149 ± 0.00248 BJD_TDB |
| Transits | S3 (QLP), S30 (QLP), S97 ×2, S106 and S108 (SPOC 2-min); the S107 epoch falls in the mid-sector gap |
| O−C | rms 7 min, χ²_red = 0.76 (no TTVs detected) |
| Next transits (UTC, geocentric) | 2026-12-14 17:52 · 2027-01-20 15:01 · 2027-02-26 12:09 · 2027-04-04 09:16 (±4 min, ~5.7–6 h window). Converted from BJD_TDB including the barycentric light-travel-time correction; including `Cov(Tc, P)` keeps the mid-time uncertainty around `±4 min` through mid-2027 (`~±4.2 min` at `n = +9`). |

## Transit model (batman, quadratic LD, circular; SPOC 2-min)
In `v1.0.0`, fitting all four SPOC transits with degree-2 out-of-transit detrending inflated the radius (`8.3 ± 0.4 R⊕`, `T14 = 5.96 h`) because the first Sector 97 event (`S97/0`, `n = −10`, `BTJD 3946.71`) ends at `+3.82 h` before a data gap, leaving 528 pre-transit and **0 post-transit** OOT cadences outside `0.7·T14` (one-sided quadratic extrapolation). Excluding `S97/0` and using linear OOT detrending on the three complete SPOC transits (`S97/1`, `S106`, `S108`; `code/transit_fit.py`) exposes a strong `b–a/R*–Rp/R*` degeneracy in free-geometry fits: a near-central minimum (`b ≈ 0`, `a/R* = 54.4`, `Rp/R* = 0.0681`, `T14 = 5.53 h`, `Rp = 7.19 R⊕`, `χ² = 3713.22`) and a moderate-`b` solution (`b = 0.58`, `a/R* = 44.6`, `Rp/R* = 0.0714`, `T14 = 5.69 h`, `Rp = 7.53 R⊕`, `χ² = 3713.39`) differ by only `Δχ² = 0.17`.

Imposing the circular `a/R*` implied by each star's Gaia DR3 FLAME mass and radius resolves this degeneracy cleanly:

| quantity | Host = TIC 65344135 (`a/R* = 46.38` fixed) | Alternative host = TIC 65344134 (`a/R* = 51.51` fixed) |
|---|---|---|
| Rp/R* (3 complete SPOC transits, `deg=1`) | 0.0708 ± 0.0016 | 0.0768 ± 0.0018 |
| Depth (PDCSAP, crowding-corrected) | ~5010 ppm (`CROWDSAP ≈ 0.553–0.558`) | ~5900 ppm (`CROWDSAP ≈ 0.450–0.453`) |
| T14 | 5.64 h | 5.51 h |
| b (at fixed Gaia FLAME `a/R*`) | 0.53 ± 0.03 | 0.38 ± 0.05 |
| Conditional Rp (3 transits; formal fit error only) | 7.47 ± 0.17 R⊕ (`R* = 0.967 R☉`) | 7.32 ± 0.17 R⊕ (`R* = 0.874 R☉`) |
| Conditional Rp (incl. `S97/0` with `deg=0` baseline) | 7.64 ± 0.14 R⊕ | 7.55 ± 0.14 R⊕ |
| a, Teq (A = 0), S | 0.209 au, ~571 K, ~18 S⊕ | 0.209 au, ~533 K, ~14 S⊕ |

Because the smaller stellar radius of TIC 65344134 (`0.874 / 0.967`) is nearly cancelled by its stronger crowding correction (`√(0.557 / 0.452)`), **the conditional planet radius is `~7.3–7.6 R⊕` (sub-Saturn) for either host** (cross-checks with per-transit free baselines on PDCSAP and dilution-aware SAP give `7.56–7.59 R⊕` on `135` and `7.50–7.51 R⊕` on `134`). This corrects the `v1.0.0` README, which quoted `≈7.5 R⊕` for TIC 65344134 by scaling `R*` without re-diluting for `CROWDSAP`.

## Vetting
- **Secondary eclipse:** none detected at phase 0.5 (`−26 ± 220 ppm` with linear/constant detrending in `code/fold.py`; does not constrain eccentric secondary phases away from 0.5).
- **Odd/even depths:** consistent in the SPOC 2-min data, though limited by having only one odd SPOC cycle (`S97/1`: `6114 ppm` in TIC 65344135 / `7193 ppm` in TIC 65344134) against three even cycles (`5818 ± 329 ppm` / `7283 ± 374 ppm`).
- **Instrumental systematics:** a median stack of 300–400 quiet stars on the same camera/CCD shows nothing at the S106 epoch (+0.03σ, against −2.4 to −4.8σ for the candidate).
- **Pixel-level localisation (provisional):** we built in-minus-out difference images from the four SPOC TPF transits (`code/tpf_diff.py`, empirical pixel noise from 300 sampled null epochs per TPF) and fitted fixed- and free-position Gaussian PRF models with **independent per-transit background and amplitude** across sectors. The transit deficit is detected at `Δχ² ≈ 90` over a background-only null (`null χ² = 504–512` vs `411–421`). Fixed-position PRF fits favour TIC 65344135 over TIC 65344134 by **`Δχ² = 5.05–6.60`** across all four transits (`T14 = 5.69–6.00 h`) and **`Δχ² = 4.30–5.88`** when omitting the edge-of-gap `S97/0` event; the preference for TIC 65344135 survives every leave-one-out test (`Δχ² = 3.51–4.30` at `5.69 h`, `4.14–5.88` at `6.00 h`). Joint free-position sky fits (using the full 2D position covariance) place the source `1.03–1.54″` from TIC 65344135 (2D Mahalanobis `0.60–0.86`) and `4.70–5.10″` from TIC 65344134 (2D Mahalanobis `2.69–3.02`; omitting `S97/0`: `0.97–1.19″` vs `4.93–5.48″`, Mahalanobis `2.51–2.91`). However, synthetic injections at TIC 65344134 into real null difference images reproduce or exceed the observed `Δχ²` in `~5.5–6.2 %` of trials, and sampled null windows overlap within a sector. **TIC 65344135 is therefore the provisionally favoured host** (retiring the earlier `"~3σ"` claim from `v1.0.0`); resolved ground-based photometry is still required. FFI cutouts (S3, S30) were too noisy to add weight.
- **Contaminants:** the only other Gaia sources within 60″ (G = 19.7 and 21.5) would need depths above 100 %. The brightest stars further out are at ≥141″ and are excluded by the localisation.
- **Catalogues:** Gaia DR3 classifies TIC 65344135 as SOLAR_LIKE (rotational) variable. Neither star appears in an eclipsing-binary catalogue, and both have RUWE of about 1.0.

## Gaia DR4 epoch vetting (2026-12-08; diagnostics refined 2026-12-12)
Public Gaia DR4 epoch radial velocities (`Spectroscopy/RvsEpochParametersSingle`, 5.30-yr baseline) and epoch photometry (`Photometry/EpochPhotometry`) strongly disfavour an ordinary stellar-mass eclipsing companion on the proposed circular 36.88-d transit orbit around either star.

- **Catalogue RV flag explained by field scaling and one outlier:** In `gaiadr4.all_source_rvs`, TIC 65344135 shows `rv_chisq_pvalue = 8.0e-10` and `rv_uwe_robust = 1.68` (47 robust transits). However, a control sample of 1,249 field stars within 4° (`G = 12.3–13.3`, template `Teff = 5000–6250 K`, ≥20 RVS transits; `code/gaia_dr4_rv_population.py`) shows that 24.4 % have `p ≤ 8e-10` and a median `rv_uwe_robust = 1.24`, indicating formal RVS error underestimation at this magnitude. Scaling epoch errors by `1.24×`, TIC 65344135's low p-value is driven by a single low-S/N outlier (`−48.2 ± 5.6 km/s`, `z = −7.4`, `S/N = 2.8`, Gaia time `t = 2219.30`, orbital phase `0.282`).

| quantity (Gaia DR4) | TIC 65344135 (5070615819605297024) | TIC 65344134 (5070615819605296896) |
|---|---|---|
| G mag | 12.82 | 13.07 |
| Mean RV (km/s) | 3.67 ± 0.60 | 3.39 ± 0.73 |
| RUWE / `ipd_frac_multi_peak` | 1.008 / 0 | 1.012 / 0 |
| `rv_chisq_pvalue` / `rv_uwe_robust` | 8.0 × 10⁻¹⁰ / 1.68 | 0.97 / 0.80 |
| RVS epochs (total / valid / clean) | 48 / 47 / 45 | 45 / 44 / 42 |
| Median RV / MAD-σ (km/s) | 3.22 / 3.07 | 3.34 / 3.33 |
| Mean formal error (raw / ×1.24, km/s) | 3.76 / 4.67 | 5.06 / 6.27 |
| Phase-locked circular K, strict `sin`-only (clean, km/s) | +0.53 ± 0.86 (χ² = 28.9 vs 29.3) | +0.27 ± 1.03 (χ² = 16.9 vs 17.0) |
| Phase-locked `sin+cos` K (clean, km/s) | +0.52 ± 0.86 (χ² = 28.7 vs 29.3) | +0.25 ± 1.03 (χ² = 16.8 vs 17.0) |
| 2σ upper limit K (strict `sin` / `sin+cos`, km/s) | < 2.26 / < 2.24 | < 2.33 / < 2.31 |
| 2σ m sin i limit (strict circular, exact mass function) | < 35.0–37.1 M_Jup (`M* = 0.89–0.97 M☉`) | < 36.5–37.8 M_Jup (`M* = 0.90–0.95 M☉`) |

- **Excluded epochs & periodograms:** Two epochs are removed on TIC 65344135 (`t = 2219.30`, phase `0.282`, `−48.2 ± 5.6 km/s`, `S/N = 2.8`; and `t = 2446.96`, phase `0.456`, `+1.5 ± 4.9 km/s`, `outlier_status = 3`) and two on TIC 65344134 (`t = 3143.80`, phase `0.351`, `outlier_status = 3`; `t = 3356.22`, phase `0.111`, `outlier_status = 1`). Keeping all 47 valid epochs on TIC 65344135 still gives a null detection (`K = +1.10 ± 0.86` / `+1.12 ± 0.86 km/s`, 2σ exact `m sin i < 44.0–46.8 M_Jup`). Clean Lomb-Scargle periodograms (`1.05–2000 d`) show no significant signal: host peak `1.41 d` (band-aware Baluev FAP `0.78`; empirical FAP `0.51` from 2,000 window-preserving Gaussian simulations; power `0.019` at `P = 36.878 d`) and companion peak `5.25 d` (Baluev FAP `1.0`, empirical FAP `0.81`; power `0.013` at `P = 36.878 d`; correcting the `0.088 / 0.39` FAP values in `v1.0.0`, which omitted the frequency bounds). Across all 40 common valid epochs the `z`-score correlation between the two stars is `r = +0.21`, dropping to `r = −0.18` across the 36 clean common epochs.
- **Epoch photometry:** TIC 65344135 has 93 G-band epochs (68 BP, 67 RP; 5.30 yr) with MAD-σ `1.55 ppt` (median formal error `0.54 ppt`); no epoch falls in transit (closest `+3.76 h` vs `T14/2 ≈ 2.8–3.0 h`). TIC 65344134 has 89 G-band epochs (85 BP, 84 RP; MAD-σ `2.59 ppt`, closest `+3.76 h`); its deepest apparent G-band dips (`−34.4 ppt` at `t = 3603.70` with all 9 AF CCDs flagged, `−17.1 ppt` at `t = 2070.84`, and `−8.2 ppt` at `t = 2767.07`) are absent in simultaneous BP/RP (within ±2.6 ppt) and consistent with artefacts.
- **Astrometry & non-single-star catalogues:** Neither star appears in Gaia DR4 `vari_eclipsing_binary`, `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro`, `nss_multiplicity`, or `gaia_exoplanet_candidates`.

## Stellar context (Gaia DR3)
| | TIC 65344135 (provisionally favoured host) | TIC 65344134 |
|---|---|---|
| Teff (GSP-Phot) | 5496 K | 5419 K |
| R* (FLAME) | 0.967 R☉ | 0.874 R☉ |
| M* (FLAME) | 0.89 M☉ | 0.90 M☉ |
| L* (FLAME) | 0.77 L☉ | 0.59 L☉ |
| [Fe/H] (GSP-Spec/Phot) | +0.08 | −0.07 |
| RV | 2.5 ± 1.3 km/s | 4.1 ± 1.5 km/s |
| RUWE | 1.01 | 1.04 |
The kinematics are compatible with a gravitationally bound wide pair. Relative proper motion is 0.157 mas/yr, or 0.27 km/s tangential, against a ≈0.88 km/s Keplerian velocity at 2,140 au, and parallaxes and RVs agree. The FLAME ages disagree (11 vs 6 Gyr) and are not reliable here.

## Additional checks
- **No additional transiting planets:** a BLS search from 0.5 to 30 d over 382 d of SPOC data, with the 36.9-d transits masked, finds nothing above SDE 6.5. This roughly excludes another planet larger than ~4 R⊕ inside ~15 d.
- **Quiet star:** no coherent rotation signal. The Lomb-Scargle peaks between 7 and 14 d are weak and change from sector to sector, and the ~14-d peaks coincide with the TESS orbit. This favours RV follow-up.
- **TESS coverage:** observed in S3, S4, S30, S97, S106, S107 and S108. The tess-point pointings to S134 contain **no further TESS visits**, so new transits must come from the ground. Thanks to the ephemeris precision, the predicted mid-times will still be accurate to ~±5 min in 2028.

## Caveats and requested follow-up
1. The host remains ambiguous between the two components (difference imaging provides only a provisional preference for TIC 65344135). Seeing-limited ground-based photometry during transit can resolve the 5.86″ pair.
2. Gaia DR4 epoch radial velocities strongly disfavour an ordinary stellar-mass eclipsing companion on a circular 36.88-d orbit around either star (nominal 2σ circular `m sin i < 35–38 M_Jup`), but cannot exclude a brown dwarf, an unresolved blended eclipsing binary within <1″, or more complex / highly eccentric orbital configurations. Precise radial velocities (expected semi-amplitude ~10–20 m/s for a sub-Saturn mass) or high-resolution imaging are required to confirm the planetary nature.
3. The depths and conditional radii depend on the adopted stellar parameters, transit geometry (`b–a/R*` degeneracy) and TIC crowding correction (`CROWDSAP` 0.45/0.56).

## Figures
- `fold_65344135.png`: phase-folded transit (6 transits, linear/constant local detrending) and phase 0.5
- `tfit_65344135.png`: batman fit to the 3 complete SPOC 2-min transits (`S97/1`, `S106`, `S108`) with Gaia FLAME `a/R* = 46.38` fixed
- `multi_65344134.png`: every sector's light curve with the detected events
- `diffimg_65344135.png`: out-of-transit and difference images with the Gaia positions
- `rv_gaia_dr4_65344135.png`: Gaia DR4 RVS epoch radial velocities folded on the TESS ephemeris (strict circular fit) and Lomb-Scargle periodograms for both stars

## Data
All data are public TESS products from MAST (SPOC 2-min light curves and TPFs, QLP and TESS-SPOC FFI light curves) and public Gaia DR4 products from ESA (`RvsEpochParametersSingle`, `EpochPhotometry`, `all_source_rvs` and `gaia_source`).

- `data/TIC65344135.01_vetting_summary.pdf`: initial TESS/Gaia DR3 vetting summary posted on ExoFOP (tag `486111`)
- `data/TIC65344135.01_ephemeris_predictions.csv`: predicted transit times (BJD_TDB and geocentric UTC)
- `data/TIC65344135.01_observing_note.txt`: observing note with visibility by observatory
- `data/gaia_dr4_rv_epoch_5070615819605297024.csv`: Gaia DR4 RVS epoch radial velocities for TIC 65344135 (public ESA/Gaia DPAC data)
- `data/gaia_dr4_rv_epoch_5070615819605296896.csv`: Gaia DR4 RVS epoch radial velocities for TIC 65344134 (public ESA/Gaia DPAC data)

*Acknowledgements:* includes data collected by the TESS mission (funded by NASA's Science Mission Directorate) obtained from MAST at STScI, and data from the European Space Agency (ESA) mission *Gaia* (https://www.cosmos.esa.int/gaia), processed by the *Gaia* Data Processing and Analysis Consortium (DPAC).

## Code
The Python scripts used for the search and vetting are in `code/`: `hunt.py` (sector search), `multisector.py` (repeat events), `fold.py` (ephemeris, odd/even, secondary), `transit_fit.py` (batman fit), `tpf_diff.py` (difference-image localisation), `extras.py` (Gaia DR3 parameters, rotation, additional-planet search, visibility), `exofop_package.py` (ExoFOP package), `gaia_dr4_rv_fold.py` (Gaia DR4 epoch RV phase fold, periodograms and 2σ mass limits) and `gaia_dr4_rv_population.py` (Gaia DR4 field-star RVS `rv_uwe_robust` calibration). They expect MAST/Gaia downloads in local directories passed as arguments (`gaia_dr4_rv_fold.py` runs directly on `data/`).

## License and citation
Code in `code/` is MIT-licensed (`LICENSE`); everything else is CC BY 4.0 (`LICENSE-CC-BY-4.0`). Citation metadata is in `CITATION.cff`.
