# M81-Euclid-dwS1 (Euclid J095054.3+652817) - Strictly Offline R3 Verification Bundle (`bundle_p2_v3/`)

Reproducible offline R3 verification package for **M81-Euclid-dwS1** (`RA = 147.726293 deg, Dec = +65.471301 deg`, ESA Euclid DR1 Tile `102158788`; refitted MLE `RA = 147.727108 deg, Dec = +65.471631 deg`). Prior sealed releases R1 `bundle_p2/` and R2 `bundle_p2_v2/` are preserved 100% byte-untouched.

- **Verified Local Candidate Package:** `A . E2 . [OBJ]`
- **Local Volume `< 4 Mpc` Dwarf ID & M81 Membership:** `A . E1 . [OBJ]`
- **Conditional M81 Faintness-Floor Reference:** `S . E1 . [OBJ]`
- **Residual Light Physics / Local Tile Nulls:** `B . E1 . [PHYS]` / `B . E2 . [NULL]`
- **Internal Audit Status:** `ALL_INTERNAL_CHECKS_PASSED` (`15/15` PASS, `0` FAIL, Box 16 `EXTERNAL`)

## Quick Offline Reproduction

Run from inside `bundle_p2_v3/` with zero internet access:

```bash
PYTHONHASHSEED=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B -W error::RuntimeWarning reproduce_all.py --check-manifest
```

Run the self-contained AST, RFC-8259 JSON, decoded-dash, GFM, and 10-case adversarial counterfactual test suite:

```bash
PYTHONHASHSEED=0 python -B -W error::RuntimeWarning reproduce_all.py --run-tests
```

## Directory Layout

- `inputs/`: Verbatim archival FITS cutouts (`VIS`, `NIR_Y/J/H`, `Subaru HSC_g/z`, `CFHT MEGACAM_r`, `Pan-STARRS i`, `VIS_FLAG`, `VIS_RMS`, `LS-DR10 BASS/MzLS grz + invvar`, `IRIS 100um`, `GALEX NUV`), `20` pre-specified real matched-tile VIS controls, ESA Euclid MER + true-cone `160"` SPE/PHZ + Gaia DR4 + 5-field M81 halo CSVs, frozen LVDB `dwarf_all.csv` & `lvdb_gc_all.csv`, IRSA Dust XML + 5-field dust receipt, frozen verbatim `wolk26_skydex_results.json` + machine-readable `external_comparators.json`, and hardened multi-table Gate V0+++ receipt (`gate_v0_v3_receipt.json`).
- `verify_offline.py`: Strictly offline R3 computation engine (zero network/GPU imports; corrected per-band WCS masks, 6-hole area-corrected 2D MLE, unified target+control evaluator, symmetric M81 anchor mixing, paired `g/r` sky covariance, dynamic non-tautological Capa-6 gates).
- `make_figures.py`: Deterministic 300-DPI 4-figure renderer with expanded dual-series NISP & single-pixel HSC_g mask-count parity checks and normalized-convolution union-masked Fig 1H.
- `generate_docs.py`: Programmatic Markdown renderer (zero hardcoded scientific literals) with strict 16-box validation and unconditional 4-doc `FAILED_CHECK` invalidation.
- `reproduce_all.py`: Master orchestrator, `--check-manifest` verifier, and 10-case `--run-tests` adversarial harness.
- `outputs/`: Verified RFC-8259 JSONs, 61-source forensic CSV, control CSVs, and 4 publication-grade 300-DPI PNG figures.
- `manifest.sha256` & `SHA256SUMS.txt`: Byte-identical SHA-256 inventory of all payload files.
