# M81-Euclid-dwS1 (Euclid J095054.3+652817): R3 Strictly Offline Multi-Facility Audit of a Space-Resolved Ultra-Faint Dwarf Candidate in the M81 Group South Halo

**Status:** `ALL_INTERNAL_CHECKS_PASSED` (15/15 internal Capa-6 boxes PASS, 0 FAIL, Box 16 EXTERNAL)  
**Discovery Coordinates (ICRS, kept for designation):** `RA = 147.726293 deg, Dec = +65.471301 deg` (`09h 50m 54.31s, +65d 28m 16.7s`, ESA Euclid DR1 Tile `102158788`)  
**Refitted Displaced-Start 2D Exponential MLE Center:** `RA = 147.727108 deg, Dec = +65.471631 deg` (`09h 50m 54.51s, +65d 28m 17.9s`, shift `1.70"`, bootstrap `+/- 0.92" / 0.94"`)  
**Target SkyDex Hunt:** `/hunt: nearby-ultrafaint-resolved-galaxies`  
**Prior Sealed Releases Preserved Untouched:** `bundle_p2/` (R1) and `bundle_p2_v2/` (R2)

## 1. Executive Summary & Honest Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0)

| Falsifiable Claim Scope | Classification | Basis & Falsification Bar |
|---|---|---|
| Verified local candidate package: compact concentration of stellar-width VIS sources + NISP `Y/J/H` alignment + multi-facility Subaru/CFHT optical excess surviving full union masking | **`A . E2 . [OBJ]`** | Reproduced offline from frozen pixels and complementary telescopes (`50` stars retained after 6-suspect excision, 6-hole area-corrected `TS = 110.89`, rank `1/120` in all 3 NISP tests, union-masked `VIS/g/r = +4.27/+5.53/+3.44s`). Refuted if deeper extraction explains the sources as blends or artifacts. |
| Physical attribution of masked optical residual specifically to an unresolved stellar population | `B . E1 . [PHYS]` | PSF wings, faint unresolved stars, and faint background galaxies can contribute; deeper imaging with matched sky controls is required to isolate physical diffuse light. |
| Local Tile `102158788` null-control validation under declared selection bar | `B . E2 . [NULL]` | `0/20` VIS with retrospective `+/-12"` interior veto (`1/20` [`CTRL_27`] without edge veto) and `0/47` MER; local tile validation only (not a survey-wide discovery FPR). |
| Physical identification as a `< 4 Mpc` Local Volume ultra-faint dwarf galaxy (and M81 Group membership) | **`A . E1 . [OBJ]`** | Free-slope TRGB vs unbroken smooth rival yields `dBIC_sm = 0.69` full (`-1.57` after 6-suspect excision); requires HST/JWST CMD + horizontal branch (`I_0 ~ 28.1`) and 8m-class spectroscopy. |
| Conditional reference hypothesis: faintness-floor benchmark in the M81 satellite census | **`S . E1 . [OBJ]`** | Strictly conditional on membership and homogeneous photometry; at fixed `3.631 Mpc` (`M_V = -7.23 +/- 0.21` internal, `r_h,circ = 116.7 +/- 21.2 pc`), ordering against `M81-dw J0954+6821` (`-7.26`) and `Euclid LVDw DR1 9` (`-7.31`) is unresolved within uncertainties (no record claimed). |

## 2. M81 Group Context & Hardened Gate V0+++ Precedence (`2026-12-19T05:18:45Z`)

*Scope statement:* No published counterpart identified as a candidate system in the described searches as of UTC timestamp; individual field stars/sources exist in survey catalogs, and these searches do not guarantee absence from unindexed figures, non-tabular binary archives, or private catalogs.

| Nearby M81 Group System (LVDB) | Distance | Angular Separation | Projected Separation |
|---|---:|---:|---:|
| M81 (NGC 3031) | 3.63 Mpc | 3.622 deg (217.31') | 229.5 kpc |
| NGC 2976 | 3.66 Mpc | 2.469 deg (148.12') | 157.9 kpc |
| KDG 63 | 3.65 Mpc | 1.806 deg (108.34') | 115.0 kpc |
| Euclid LVDw DR1 9 | 4.17 Mpc | 1.143 deg (68.60') | 83.2 kpc |
| Euclid LVDw DR1 6 | 3.80 Mpc | 3.212 deg (192.71') | 213.1 kpc |

### 2.1 SIMBAD Harvard 3' Cone (`5` Rows; `0` within `18"`, `2` Background SDSS Galaxies at `> 104"`)

| Main ID | Otype | Sep | Redshift (SIMBAD) |
|---|---|---:|---:|
| DESI J147.7167+65.4755 | QSO | 20.93" | 1.9211 |
| DESI J147.6821+65.4511 | QSO | 98.05" | 1.03364 |
| DESI J147.6598+65.4751 | QSO | 100.23" | 2.45177 |
| SDSS J095109.36+652730.9 | G | 104.34" | 0.0743 |
| SDSS J095058.47+653010.5 | G | 116.89" | 0.03308 |

### 2.2 NED, NOIRLab LS Tractor, Multi-Table VizieR, LVDB & Literature Scans
- **NED (`3'` cone, `136` rows, pos-ctrl KKH 57 `= True`):** Zero entries within `10"`. Nearest entry is **`SDSS J095055.78+652811.2`** at **`10.66"`** (inside our `11"` aperture and explicitly masked in Section 3.4). For the `20.93"` QSO (`DESI J147.7167+65.4755`), SIMBAD Harvard lists `z = 1.9211` while NED (`WISEA J095052.08+652832.8`) lists `z = 1.845`; both are retained separately.
- **NOIRLab Legacy Surveys DR9 & DR10 Tractor:** `0` entries within `10"`. Both tables share the identical north-footprint `REX` neighbor at **`11.535"`** (`shared_brick = True`, a single observation distinct from the `10.66"` SDSS neighbor).
- **Multi-Table VizieR Parser (`#INFO Error` strictly rejected, table headers never miscounted as rows):** All `8/8` valid extragalactic catalogs return `ok_zero` (`0` rows at `3'`) AND recover exact multi-table positive-control row counts at `5'`: `PGC (1)`, `UNGC/LVG Karachentsev+13 (1)`, `ELVES Carlsten+22 (2 rows across Tables 9 & 10 for KDG 63)`, `SMUDGes V (1)`, `SGA-2020 (1)`, `Paudel+23 (2)`, `Muller+19 Cen A (3976 rows across 3 tables; service/schema check outside M81)`, and `MATLAS Habas+20 (2 rows from Table 1 MegaCam ETG observations, not the full dwarf list)`. Four cluster/dust catalogs (`Abell`, `Wen+12`, `Zou+21`, `Dobashi`) return `ok_zero`, and two negative parser self-tests (`J/AJ/137/3009`, `J/AJ/146/126`) are rejected as `catalog_not_in_vizier`. Chiboucas+2009/2013 & Bell+2022 M81 dwarfs are checked directly in frozen LVDB (`940` dwarfs, nearest **`Euclid LVDw DR1 9`** at **`68.60'`**; `619` GCs, nearest at `7417.1"`).
- **Literature, Preprints & Repositories:** `0` hits across `30` genuine Nov-Dec 2026 (`2611.*`/`2612.*`) astro-ph PDFs (`681` pages, incl. `2611.16025` Gatto+2026 pos-ctrl OK and `2612.17248` Bell+2026), `0` hits on SkyDex `main` (`3bf675fad3`; scope: Filename/path scan across all main findings/*.md & findings/code/**/*.csv + open PR titles + full-text content scan of all Euclid/M81/dwarf finding Markdown files on main; `2737` md paths, `3669` CSV paths, `25` Euclid/M81/dwarf full-text MDs, `2` open PRs; pos-ctrl `euclid-dr1-m81-three-resolved-dwarfs` OK), and `0` hits on Zenodo (`25` records, pos-ctrl `25240276` OK).

## 3. Quantitative Multi-Facility Measurements

### 3.1 Non-Circular Raw VIS `9x9` PSF Widths, Instrumental Integrity & True-Cone SPE/PHZ Audit
- **VIS FLAG & RMS:** `0/196338` bit-5 `GHOST` pixels inside `r < 25"` (`63759` pixels carry other non-zero flags); `VIS_RMS` core/outer ratio `= 0.9905`; VIS WCS North roll `= +0.1468 deg`.
- **Raw `9x9` VIS 2D Gaussian FWHM (Windowed `[0.10", 0.70"]` AND All Valid Fits):**
  - `[0.10", 0.70"]`: Core (`r < 20"`, `N = 102`) median **`0.2101"`** (`66.7% < 0.24"`) vs outer (`32"-65"`, `N = 396`) **`0.3076"`** (`26.8% < 0.24"`): `KS D = 0.3990, p = 4.21e-12`, `MWU p = 4.89e-10`.
  - **All valid Gaussian fits (no FWHM window):** Core (`N = 111`) median **`0.2090"`** vs outer (`N = 504`) **`0.2899"`**: `KS D = 0.3036, p = 6.37e-08`, `MWU p = 1.25e-04`. Local MER PSF stars (`N = 2`): `0.1940"`; local MER galaxies (`N = 96`): `0.3727"`.
- **True Spherical Cone ESA Euclid DR1 SPE & PHZ Audit (`outputs/core_61_sources_forensic_table.csv`):**
  - A true `54"` spherical cone returns **`62`** rank-0 SPE entries (`7` within `18"`, `3` within `10"`, `0` reliable `>= 0.90`, max `spe_z_rel = 0.3601`).
  - Inside `65"`, `495/501` PHZ entries carry class `2` (weak discriminator at `I_E ~ 25-27`). Inside `18"`, **`4/62`** MER entries have `0.30 <= phz_median <= 0.40` vs **`52/2032`** in `65"-160"` (area expectation `0.788`; exploratory one-sided conditional Fisher exact **`p = 0.0814`**). A projected background group remains an open rival requiring deep spectroscopy.
  - **6-Suspect Excision Survival (`1.0"` discs around all `6` unique SPE + `z~0.37` PHZ positions):** Excising `11` VIS maxima retains **`50`** core sources (`Li-Ma Z = 8.66` nominal bg, `8.74` area-adjusted; adding all remaining SPE `< 18"` also leaves `50`).

### 3.2 Overdensity, Disjoint Quadrants, 2D MLE (Full & 6-Hole Area-Corrected) & NISP Alignment
- **Raw VIS point sources (`0.14"-0.245"`):** `r < 18"` `= 61` vs `8.91` (`Li-Ma Z = 10.32`, `Cash TS = 130.5`; recentered MLE `r < 18"` `= 62`, `Z_rec = 10.47`, `FWHM_rec = 0.2107"`).
- **Disjoint Quadrants (`r < 18"`):** `NE = 21` (`Z = 6.62`), `NW = 13` (`Z = 4.41`), `SW = 15` (`Z = 5.01`), `SE = 12` (`Z = 4.42`).
- **MER Layers (`r < 18"` vs `65"-160"`):** `RGB (MU <= -2.35, 0.10 <= I-H <= 1.50)` `= 14` vs `1.42` (`Cash TS = 38.8`); extended null (`MU > -2.20`) `TS = 1.49`; red null (`I-H > 1.75`) `TS = 0.00`; blue null (`I-H < -0.15`) `n_on = 1` (`TS = 5.05`, sparse-regime low power).
- **Displaced Multi-Start Unbinned 2D MLE (`r <= 65.0"` disk; bootstrap note: 120 resamples with single-start Nelder-Mead on 2.0-arcsec integration grid):**
  - **Exponential (`N = 174`, `10/10` starts converged):** `TS = 166.28` (local profile statistic), `r_h,maj = 8.23"`, **`r_h,circ = 6.63 +/- 1.20"`** (`116.7 +/- 21.2 pc` at fixed `3.631 Mpc`), `eps = 0.352 +/- 0.139`, `PA = 37.1 +/- 16.1 deg`, `N* = 55.5 +/- 9.4`. Dropping the 3 brightest inner stars yields `TS = 153.18` (`r_h,circ = 6.38"`).
  - **6-Hole Area-Corrected Exponential (`N = 163`, `18.793 as^2` subtracted from both background area and profile integral):** **`TS = 110.89`**, `r_h,circ = 7.68"` (`135.2 pc`), center `(+1.54", +1.75")`.
  - **Plummer (`N = 174`):** `TS = 166.53`, `r_h,circ = 7.03"`. **Free Sersic:** `TS = 167.42`, `n = 2.42` (boundary-prone; profiles are not discriminated).
- **NISP `120`-Rotation Alignment (Full `61` | `50` Retained | `50` Retained + Sky-Fixed 6-Hole Pixel Veto):** Rank **`1/120`** in ALL bands across ALL THREE tests: `NIR_Y Z_rot = +12.37 / +10.62 / +11.68`, `NIR_J = +11.68 / +9.75 / +10.70`, `NIR_H = +10.15 / +7.92 / +9.07` (reported as empirical alignment contrasts, not multiplied Gaussian probabilities).

### 3.3 Centroid-Aligned Paired VIS+H ASTs, Identical-Response TRGB & Symmetric M81 Anchor

Empirical PSF templates were stacked from **`6`** verified in-footprint isolated stars (`det_quality_flag = 0`, `nn_mer >= 2.5"`, non-QSO), followed by **`1200` VIS** and **`1200` H** paired subpixel-phase injections using `rounded_fitted_gaussian_centroid (identical to real measure_forced_phot)` (`68` morphological recoveries shifted integer pixel centers):

| Injected `I_E,0` | Core VIS Comp. | Outer VIS Comp. | Core VIS+H RGB Comp. | Bias (mag) | Scatter (mag) |
|---:|---:|---:|---:|---:|---:|
| 24.40 | 100.0% | 100.0% | 100.0% | -0.0063 | 0.0458 |
| 25.00 | 100.0% | 100.0% | 100.0% | -0.01 | 0.0535 |
| 25.60 | 98.0% | 97.0% | 97.0% | 0.0188 | 0.0762 |
| 26.20 | 92.0% | 97.0% | 90.0% | 0.0255 | 0.1151 |
| 26.80 | 75.0% | 83.0% | 67.0% | 0.0339 | 0.2225 |
| 27.30 | 37.0% | 33.0% | 23.0% | -0.0782 | 0.3162 |

- **Colors (Top-5 vs Full Core):** Brightest 5 core (`r < 16"`) stars lie at `I_E,0 = [24.512, 24.539, 24.556, 24.626, 24.64]` (`0` stars `< 24.40` vs `0.32` bg) with top-5 median colors `(I-Y)_0 = +0.575`, `(I-J)_0 = +0.817`, `(I-H)_0 = +0.860`. Across ALL core stars with measured colors (`N_Y/J/H = [51, 50, 54]`), medians are `+0.515`, `+0.655`, `+0.749`.
- **Identical-Response TRGB (`Bellazzini & Pascale 2024`, `M_IE,TRGB = -3.30 +/- 0.05`):**
  - `I_E,0,TRGB = 24.46` (`400`-boot 16/50/84% `[24.44, 24.46, 24.5]`, `sd = 0.20`), conditional `DM = 27.77` (`27.72-27.84`), `D = 3.59` Mpc (`3.50-3.70` Mpc; conditional bootstrap fraction `< 4 Mpc = 95.5%`, assuming a TRGB exists, not a membership posterior).
  - **Model Comparison (Full & Sensitivity Matrix):** `dBIC_vs_bg_only = 117.14` measures excess over background only. Against an unbroken smooth power-law with identical AST convolution: **`dBIC_sm (fixed 0.30) = 4.17`**, dropping to **`dBIC_sm (free-slope alpha_trgb=0.375 vs alpha_sm=0.475) = 0.69`**. After **6-suspect excision (`N = 34`)**, fixed-slope `dBIC_sm = 2.67` while **free-slope `dBIC_sm = -1.57`** (`I_E,0 = 24.52` fixed / `24.50` free). Other checks: recentered core `I_E,0 = 24.46` (`fix = 3.99`, `free = 0.81`), RGB color-cut with joint VIS+H completeness `I_E,0 = 24.46` (`fix = 3.23`, `free = 2.77`), bright window `<= 26.4` (`N = 23`) `I_E,0 = 24.46` (`fix = 3.58`, `free = 2.49`).
  - **Dual-Statistic MC Smooth-Null Calibration (Explicitly Labeled):**
    - Calibrating `dbic_vs_smooth_fixed030 >= 4.17` (`1000` draws): `0.7%` under smooth `alpha = 0.30` and `15.2%` under steeper smooth `alpha = 0.475`.
    - Calibrating **`dbic_vs_smooth_free_slope >= 0.69`** (`500` draws): **`7.2%`** under smooth `alpha = 0.30` and **`8.6%`** under smooth `alpha = 0.475`. Distance `< 4 Mpc` therefore remains strictly **`E1`**.
- **Symmetric `[0, 0.99]` 5-Field M81/NGC 2976 Outer-Halo Anchor (`N = 1959` in `23.5-26.4`; Uses Euclid MER PSF photometry with color cut (0.20<=I-H<=1.45), target-borrowed VIS AST completeness kernel, and target outer-annulus background KDE.):**

| Anchor Field | IRSA `E(B-V)_SF` | `N` in Window | `I_E,0,TRGB` | `dBIC_sm (0.30)` | Leave-One-Out `I_E,0` |
|---|---:|---:|---:|---:|---:|
| M81_E13 | 0.0660 | 315 | 24.72 | +7.42 | 24.72 |
| M81_N13 | 0.0703 | 1124 | 24.78 | +136.27 | 24.54 |
| M81_NE14 | 0.0697 | 118 | 25.90 | -3.75 | 24.72 |
| NGC2976_N7 | 0.0570 | 167 | 24.54 | +6.87 | 24.76 |
| NGC2976_S7 | 0.1053 | 235 | 24.52 | +9.72 | 24.76 |

  With symmetric `[0, 0.99]` signal-fraction profiling for both step and smooth models, the combined anchor gives `I_E,0,TRGB = 24.72 +/- 0.04` (`dBIC_sm_fix = 131.92`, dominated by `M81_N13`, while `M81_E13` shifts to `24.72` and leave-`M81_N13`-out gives `24.54`; `M81_NE14` does not support a break with `dBIC = -3.75`). The combined differential offset `Delta(m-M) = -0.26 +/- 0.20` yields conditional `d_diff = 3.22 +/- 0.33 Mpc` (`3D sep ~ 0.46 Mpc` from M81) and is kept unaveraged (`E1`).

### 3.4 Symmetric Multi-Telescope Photometry, Corrected WCS Masks & Empirical Paired `g/r` Covariance

Strictly symmetric clipping (`15/15` MAD primary, `150/150` sensitivity) across `16` annulus controls (`40"`) and `25` mutually disjoint sky apertures (`35"` & `59"`):

| Band | ZP | Centered `15/15` | Centered `150/150` | `25` Disjoint `15/15` | `m_0,tot` (Circ) | `3s` SB (`mag/as^2`) |
|---|---:|---:|---:|---:|---:|---:|
| VIS | 24.50 | +4.04 | +3.20 | +1.93 | 20.606 | 27.67 |
| NIR_Y | 29.80 | -0.83 | -0.99 | -0.95 | N/A | 26.52 |
| NIR_J | 30.10 | +0.60 | -0.03 | -0.10 | 21.293 | 26.29 |
| NIR_H | 30.00 | +0.07 | -0.42 | -0.42 | 23.688 | 26.28 |
| HSC_g | 30.00 | +7.03 | +7.03 | +1.93 | 20.881 | 28.54 |
| MEGACAM_r | 30.00 | +5.54 | +5.52 | +2.67 | 20.344 | 27.75 |
| PANSTARRS_i | 30.00 | +2.11 | +2.07 | +0.55 | 20.624 | 26.98 |
| HSC_z | 30.00 | +2.22 | +2.02 | +1.34 | 19.763 | 26.17 |

**Per-Band WCS Geometric Masks (Separate 6-Suspect WCS Holes, All VIS Maxima + `SDSS 10.66"`, and Exact Union; Extended `928`-source `71"` VIS Mask Catalog for 25 Disjoint Controls):**

| Band | 6-Suspect WCS Holes (16 ctrl) | VIS Max + SDSS (16 ctrl) | Exact Union (16 ctrl) | Exact Union (25 Disjoint, `71"` mask) | Union Masked / Ap Pix | Suspects Covered |
|---|---:|---:|---:|---:|---:|---:|
| VIS | +3.368 | +4.407 | +4.266 | +2.255 (1/25 >= tgt) | 6,708 / 38,013 | 6/6 |
| HSC_g | +6.250 | +5.750 | +5.533 | +2.907 (1/25 >= tgt) | 10,070 / 38,013 | 6/6 |
| MEGACAM_r | +4.940 | +3.426 | +3.443 | +2.980 (0/25 >= tgt) | 10,070 / 38,013 | 6/6 |

- Ground-based confirmation comes primarily from **Subaru HSC-g and CFHT MegaCam-r** (surviving all separate and union masks on both 16-ring and 25 disjoint apertures); **Pan-STARRS1 `i` is marginal (`+2.11`)**. Independent LS-DR10 BASS/MzLS (`invvar` clean core `g=62.5%, r=55.1%, z=53.4%`) gives `g/r/z = +1.31/+0.41/-0.16`.
- **Derived Physical Properties (Internal Profile + Empirical Paired-Sky `g/r` Covariance):** Empirical sky-control flux correlation between `HSC_g` and `MEGACAM_r` is **`rho_16 = 0.569`** (`rho_25 = 0.798`). Propagating correlated `(g, r)` sky draws (`rho_16`) jointly with exponential `r_h` bootstrap draws (aperture correction circular `-0.289` mag vs elliptical `-0.312` mag, `r_h` sensitivity `+/- 0.118` mag) yields `(g-r)_0 = +0.54 +/- 0.17` (`+/- 0.25` uncorr.), `V_0,tot = 20.57 +/- 0.20`, **`M_V = -7.23 +/- 0.21`** internal at `3.631 Mpc` (`+/- 0.22` under `rho_25`; `-6.97 +/- 0.30` at conditional `d_diff`), `<mu_V>_e = 26.67 +/- 0.33 mag/arcsec^2`, `L_V = 66,872 L_sun`. *Scope:* Internal errors conditioned on exponential profile, empirical paired-sky g/r covariance (16-ring controls), and quoted DM error; excludes external color-transformation, background-contamination, and sparse-CMD systematics.

### 3.5 Frozen LVDB M81 Census & Machine-Readable External Comparators (`62` M81 Rows, `57` Confirmed, `60` Finite `M_V`)

All external comparators are loaded from frozen `inputs/external_comparators.json` (verified by SHA-256 against verbatim frozen `inputs/wolk26_skydex_results.json`: `28b47a165b93f859...`). `M81-dw J0954+6821` discovery is credited to **Bell et al. (2022, arXiv:2209.06009)** and its HST refit to **Gozman et al. (2024, Table 2, arXiv:2412.02697)**; Wolk+2026 radii are published Plummer major-axis values (`D * rh_arcmin`) with fixed-distance angular errors and unpublished `M_V` uncertainties shown as `N/A`:

| Comparator System | Provenance | `M_V` | Half-Light Radius |
|---|---|---:|---:|
| M81-dw J0954+6821 | LVDB (Pace 2024) | -7.26 (+0.25/-0.25) | 55.7 (+8.6/-8.4 pc, r_circ) |
| Euclid LVDw DR1 9 | LVDB (Pace 2024) | -7.31 (+0.82/-0.98) | 262.4 (+191.9/-152.9 pc, r_circ) |
| Euclid LVDw DR1 6 | LVDB (Pace 2024) | -7.94 (+0.66/-0.81) | 205.8 (+80.4/-74.7 pc, r_circ) |
| Euclid LVDw DR1 1 | LVDB (Pace 2024) | -8.06 (+0.65/-0.83) | 231.2 (+112.9/-100.4 pc, r_circ) |
| d0944+69 | LVDB (Pace 2024) | -8.10 (+0.40/-0.40) | 85.8 pc (r_circ, err N/A) |
| d1005+68 | LVDB (Pace 2024) | -8.14 (+0.55/-0.55) | 295.8 (+49.2/-48.7 pc, r_circ) |
| J0954+6821 (Gozman+24 HST) | Gozman+2024 Table 2 (HST refit of Bell+2022) | -7.90 (rand +0.2/-0.1, dist +0.3/-0.2; quad +0.36/-0.22) | 102.0 (+16.0/-14.0 pc, r_circ) |
| Euclid-M81-UFD2 (Wolk+26) | Wolk+2026 SkyDex (frozen wolk26_skydex_results.json) | -7.93 (err N/A) | 357.0 +/- 157.4 pc (r_maj) |
| Euclid-M81-UFD1 (Wolk+26) | Wolk+2026 SkyDex (frozen wolk26_skydex_results.json) | -8.09 (err N/A) | 269.0 +/- 196.0 pc (r_maj) |
| Euclid-M81-UDG1 (Wolk+26) | Wolk+2026 SkyDex (frozen wolk26_skydex_results.json) | -9.21 (err N/A) | 1679.0 +/- 464.7 pc (r_maj) |

*Note:* `M81-Euclid-dwS1` (`M_V = -7.23` at `3.631 Mpc`) is `0.70-0.86 mag` fainter than Wolk+2026's two Euclid M81 UFDs at their adopted distances, while indistinguishable within uncertainties from LVDB `M81-dw J0954+6821` (`-7.26`) and `Euclid LVDw DR1 9` (`-7.31`).

## 4. Unified-Rule Matched-Tile Controls, Foreground Nulls & Falsifiable Follow-Up

- **Unified-Rule Matched-Tile Controls on Tile `102158788` (Retrospective Local Validation, Zero Post-Selection):**
  - **Target (`M81-Euclid-dwS1`) under Unified Rule:** `N_nom = 61` (`Z_nom = 10.32`), `N_rec = 62` (`Z_rec = 10.47`), `TS = 166.28`, `FWHM_rec = 0.2107"`, `shift = 1.70"`, `interior_converged = True` -> **`pass_detection_bar = True`**.
  - **`20` Unique Real VIS Controls (Identical Function `evaluate_vis_candidate`):** **`0/20`** false promotions with the retrospective `+/-12"` interior veto (Wilson 95% UL `< 16.1%`; max interior `TS = 17.51`; nominal max `Z0 = 8.69` vs recentered max `Z_rec = 16.41`). **Without the `+/-12"` edge veto, `1/20` control passes** (`CTRL_27` at `x0 = +12.39", y0 = +13.96"`, `Z_rec = 13.72`, `TS = 253.9`, `FWHM_rec = 0.1829"`, Wilson 95% UL `< 23.6%`). Overall, `7/20` blind grid cells land outside `+/-12"` (`shift = 14.01"-18.67"`: `4` high-TS edge bright-star structures `CTRL_01/CTRL_23/CTRL_27/CTRL_31` plus `3` lower-TS boundary drifts `CTRL_09/CTRL_17/CTRL_39`, which also include bright edge structure rather than flat sky).
  - **`47` Unique Real MER RGB Controls:** **`0/47`** false promotions (Wilson 95% UL `< 7.6%`; max aperture Cash `TS = 5.56`). These local tile tests do not estimate a survey-wide discovery false-positive rate.
- **Cirrus, UV & Gaia DR4 Nulls:** `IRIS 100um = -0.25s` (`r_core = 28.8"`, `N_core = 13`), `GALEX NUV = +0.70s` (`r_core = 25.9"`, `N_core = 365`), `Gaia DR4 = 0/28` inside `18"`.
- **Falsifiable Follow-Up:** Two-filter HST/ACS or JWST/NIRCam PSF photometry reaching below the predicted horizontal branch (`I_0 ~ 28.1` at `DM = 27.80`) plus a matched control field, paired with 8m-class spectroscopy of clean bright core stars and the 6 suspect positions, will decisively confirm or refute a `< 4 Mpc` dwarf galaxy.

### In-Cutout Isolated Follow-Up Comparison Stars (`C1-C4`, `det_quality_flag = 0`, `nn_mer >= 2.5"`, Non-QSO)

| Star | Euclid `object_id` | RA (deg) | Dec (deg) | Sep | `I_E` | Nearest MER | Gaia DR4 `source_id` |
|---|---|---:|---:|---:|---:|---:|---|
| C1 | `1476767467654788230` | 147.676747 | +65.478823 | 78.8" | 20.69 | 5.44" | `1066302395183127296` |
| C2 | `1477238920654773966` | 147.723892 | +65.477397 | 22.2" | 20.96 | 3.03" | `None` |
| C3 | `1476985378654645930` | 147.698538 | +65.464593 | 48.0" | 22.02 | 3.55" | `None` |
| C4 | `1477687024654885732` | 147.768702 | +65.488573 | 88.8" | 22.78 | 3.01" | `None` |

## 5. Diagnostic Figures

- `outputs/fig1_multi_facility_discovery_plate.png`
- `outputs/fig2_raw_psf_fwhm_and_2d_structure.png`
- `outputs/fig3_4band_cmd_trgb_and_m81_context.png`
- `outputs/fig4_matched_tile_null_controls_contact_sheet.png`
