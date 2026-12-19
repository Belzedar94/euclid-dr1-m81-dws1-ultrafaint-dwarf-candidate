# Red-Team Forensic Audit (R3) - M81-Euclid-dwS1 (Euclid J095054.3+652817)

**Automated Internal Gate Verdict:** `ALL_INTERNAL_CHECKS_PASSED` (`15` PASS, `0` FAIL, `1` EXTERNAL)

## 1. Hostile Failure-Mode Adjudication & Retained Caveats

1. **Compact Background Galaxy Group / Blended Clump Rival (`z ~ 0.37` or `z ~ 1.28`) -> QUANTITATIVELY TESTED, NOT CATEGORICALLY DISMISSED:**
   - Raw VIS `9x9` FWHM narrows strongly in the core BOTH on `[0.10", 0.70"]` (`0.2101"` vs `0.3076"`, `KS p = 4.21e-12`) AND across ALL valid fits (`0.2090"` vs `0.2899"`, `KS p = 6.37e-08`).
   - True-cone (`54"`) Euclid SPE yields `62` entries (`3` within `10"`, `0` reliable `>= 0.90`). Inside `18"`, `4/62` PHZ entries fall in `0.30 <= z <= 0.40` (vs `52/2032` in `65"-160"`, conditional Fisher `p = 0.0814`). All `61` core sources are published in `outputs/core_61_sources_forensic_table.csv`.
   - Excising all `6` unique suspect SPE + `z~0.37` PHZ positions (`1.0"` WCS holes) retains **`50`** core sources (`Z = 8.66`), 6-hole area-corrected 2D Exp **`TS = 110.89`** (`r_h,circ = 7.68"`), rank **`1/120`** in all 3 NISP bands (both without and with sky-fixed 6-hole pixel veto), and corrected WCS union-masked optical excess in `VIS = +4.27s`, `Subaru HSC_g = +5.53s`, and `CFHT MEGACAM_r = +3.44s` (25 disjoint controls with `71"` mask: `VIS = +2.25s`, `g = +2.91s`, `r = +2.98s`). Deep HST/JWST CMD + spectroscopy remain mandatory to exclude faint compact galaxy blends (`A . E1 . [OBJ]`).

| Core SPE `object_id` | Sep | `spe_z` | `spe_z_rel` | `phz_median` | `phz_70_width` |
|---|---:|---:|---:|---:|---:|
| `1477241534654705554` | 4.175" | 1.17266 | 0.3601 | 0.79 | 0.27 |
| `1477275461654723431` | 4.193" | 1.67848 | 0.0662 | 0.37 | 0.03 |
| `1477269647654686290` | 9.671" | 1.28588 | 0.0642 | 1.28 | 0.22 |

2. **Euclid Optical Ghost / Tile Noise Artifact -> STRONGLY DISFAVORED:**
   - `VIS_FLAG` bit 5 (`GHOST`) = `0/196338` (`r < 25"`); `VIS_RMS` ratio = `0.9905`. Independent ground telescopes (`Subaru HSC_g`, `CFHT MEGACAM_r`) confirm co-spatial light under symmetric `15/15` clipping and exact WCS union masking (physical attribution of residual light specifically to unresolved stars remains `B . E1 . [PHYS]`).
3. **TRGB Distance & M81 Membership Caveats (Explicitly Retained as `E1`):**
   - Full-sample free-slope `dBIC_sm = 0.69` (fixed `0.30`: `4.17`); **post-6-suspect-excision free-slope `dBIC_sm = -1.57`** (`N = 34`). Dual-statistic MC smooth-null calibration: fixed-slope statistic `0.7%` (`alpha=0.30`) / `15.2%` (`alpha=0.475`); free-slope statistic **`7.2%`** / **`8.6%`**. Symmetric `[0, 0.99]` 5-field M81 anchor gives `24.72` (`M81_E13 = 24.72`, leave-`M81_N13`-out `24.54`, conditional `d_diff = 3.22 +/- 0.33 Mpc`). Neither distance is averaged; `< 4 Mpc` dwarf ID and M81 membership remain `E1`.
4. **Controls & Prior Seal Preservation:**
   - Unified rule on Tile `102158788`: `0/20` VIS with retrospective `+/-12"` interior veto (`1/20` [`CTRL_27`] without edge veto) and `0/47` MER (`B . E2 . [NULL]`, local tile check only). Both R1 `bundle_p2/` and R2 `bundle_p2_v2/` are preserved 100% byte-untouched.

## 2. Hardened 16-Box Capa-6 Verification Ledger (Non-Tautological, Zero Constant `PASS`)

| Box | Requirement | Status | Verified Quantitative Evidence |
|---:|---|---|---|
| 1 | Hardened Gate V0+++, Multi-Table VizieR & SPE/PHZ Cone | `PASS` | SIMBAD 3' (5 rows, 0 <18"), NED 3' (136 rows, nearest 10.66"), 8/8 VizieR multi-table ok_zero + 8/8 pos-ctrl ok_hits + 4/4 cluster/dust ok_zero + 2/2 #INFO Error rejected, LS DR9/10 shared REX 11.535", 30 Nov-Dec 2026 PDFs 0 hits, SkyDex 2737 md + 3669 CSV paths + 25 Euclid/M81/dwarf full-text MDs 0 hits, LVDB 940 dwarfs, SPE 54" cone=62 (0 reliable <10"), Wolk+26 JSON SHA verified. |
| 2 | 64-Bit Unique Decimal IDs & Strict RFC-8259 JSON | `PASS` | All 5 astronomical CSVs verified as unique pure-decimal string IDs (MER 8809, Gaia 28, M81 9186, MER-ctrl 18439, SPE/PHZ 2533); strict allow_nan=False JSON. |
| 3 | Non-Circular Raw VIS 9x9 PSF FWHM (Windowed & All-Fits) | `PASS` | [0.10-0.70"] core FWHM=0.2101" (N=102) vs outer 0.3076" (KS p=4.21e-12); ALL valid fits: 0.209" (N=111) vs 0.2899" (N=504, KS p=6.37e-08). |
| 4 | Euclid VIS FLAG (Bit 5 GHOST) & RMS Integrity | `PASS` | VIS_FLAG bit 5 GHOST pixels r<25": 0/196338 (non-zero other flags 63759); VIS_RMS core/outer ratio=0.9905. |
| 5 | Multi-Layer Overdensity, Quadrants & 6-Suspect Excision | `PASS` | r<18" Z=10.32 (61 stars); 6-suspect excised=50 retained / 11 excised (Z=8.66); disjoint quads Z=6.62/4.41/5.01/4.42; extended TS=1.49, red TS=0.00, blue n_on=1. |
| 6 | Displaced Multi-Start 2D MLE & 6-Hole Area-Corrected MLE | `PASS` | Exp TS=166.28 (10/10 converged, N=174, r_h,circ=6.63+/-1.20"); 6-hole area-corrected Exp TS=110.89 (N=163, r_h,circ=7.68", area_removed=18.79 as^2); Plummer TS=166.53. |
| 7 | NISP Y/J/H 120-Rotation Alignment (Full, 50-Retained & Sky-Veto) | `PASS` | All 120 angles archived for both 61-full & 50-retained; rank 1/120 in Y/J/H across all 3 tests: full Z=+12.37/+11.68/+10.15, 50-retained Z=+10.62/+9.75/+7.92, 50+sky-veto Z=+11.68/+10.70/+9.07. |
| 8 | In-Footprint Isolated PSF Templates & Centroid-Aligned Paired ASTs | `PASS` | 6 clean in-footprint isolated PSF stars; 1200 VIS & 1200 H paired subpixel-phase injections with rounded-Gaussian-centroid centering (68 shifted centroids; core 24.4 VIS=100%, joint=100%; 27.3 VIS=37%, joint=23%). |
| 9 | Identical-Response TRGB (Fixed & Free Slope) + Symmetric M81 Anchor | `PASS` | dwS1 I_E,0,TRGB=24.46+/-0.20 (dBIC_bg=117.1, fix030=4.17, free=0.69; 6-susp excised free=-1.57, distance <4 Mpc kept E1); symmetric [0,0.99] M81 5-field anchor=24.72 (N=1959, dBIC=131.9). |
| 10 | Symmetric Multi-Telescope Photometry, WCS 6-Holes & Union Mask | `PASS` | Symmetric 15/15 SNR: g=+7.03, r=+5.54, VIS=+4.04; WCS 6-hole coverage=6/6 in VIS/g/r; UNION mask (16-ring): VIS=+4.27, g=+5.53, r=+3.44; UNION (25 disjoint, 71" mask): VIS=+2.25, g=+2.91, r=+2.98. |
| 11 | Cirrus (IRIS), GALEX NUV & Gaia DR4 Foreground Nulls | `PASS` | IRIS 100um=-0.25s (N_core=13), GALEX NUV=+0.70s (N_core=365), Gaia DR4 <18": 0/28. |
| 12 | Unified-Rule Blind Matched-Tile Controls (With & Without Edge Veto) | `PASS` | Target passes unified rule (Z_rec=10.47, TS=166.3, FWHM_rec=0.2107"); VIS controls: 0/20 with retrospective +/-12" interior veto (1/20 without veto: CTRL_27); MER controls: 0/47 (max Cash TS=5.6). |
| 13 | Dynamic Multi-Tier Classification Consistency (Scale v1.0) | `PASS` | Derived dynamically from evidence gates: Verified local candidate=A . E2 . [OBJ], LV <4 Mpc dwarf ID=A . E1 . [OBJ], Conditional M81-floor ref=S . E1 . [OBJ], Residual light=B . E1 . [PHYS], Local null controls=B . E2 . [NULL]. |
| 14 | Deterministic Runtime, AST Zero-Net & Zero-Pycache Hygiene | `PASS` | PYTHONHASHSEED=0, dont_write_bytecode=True, AST checked 4 scripts (0 net/GPU/filterwarnings), 0 __pycache__. |
| 15 | In-Cutout Isolated Comparison Stars & Falsifiable Follow-Up | `PASS` | Verified 4 in-cutout isolated comparison stars (det_quality_flag=0, nn_mer>=2.5", non-QSO) plus HST/JWST HB and 8m-class spectroscopic falsification tests. |
| 16 | Independent External Peer Audit (GPT-6.3 Astra max R3) | `EXTERNAL` | Pending independent hostile referee audit (GPT-6.3 Astra max R3) before Priority Lock or publication. |
