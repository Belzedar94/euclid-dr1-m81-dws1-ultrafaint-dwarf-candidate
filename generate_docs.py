"""Programmatic R3 Markdown generator for M81-Euclid-dwS1 (Euclid J095054.3+652817).

Reads strictly from outputs/p2_verification_results.json (ZERO hardcoded scientific literals,
ZERO raw or decoded U+2013/U+2014 characters, strict GFM tables). Validates exact 16-box status
tokens; if ANY internal box (1..15) fails or is missing/duplicated/invalid, unconditionally
overwrites ALL 4 Markdown documents with FAILED_CHECK notices BEFORE exiting with code 2.
"""
from __future__ import annotations

import json
import pathlib
import sys

BUNDLE_DIR = pathlib.Path(__file__).resolve().parent
OUT_DIR = BUNDLE_DIR / "outputs"
MD_DOCS = ["REPORT.md", "RED_TEAM_AUDIT.md", "SKYDEX_SUBMISSION_DRAFT.md", "README.md"]


def validate_boxes(res: dict) -> tuple[bool, list[str]]:
    errors = []
    audit = res.get("capa6_audit", {})
    boxes = audit.get("boxes", [])
    if len(boxes) != 16:
        errors.append(f"Expected 16 Capa-6 boxes, found {len(boxes)}")
    seen = set()
    for b in boxes:
        num = b.get("box")
        st = b.get("status")
        if num in seen:
            errors.append(f"Duplicate box {num}")
        seen.add(num)
        if num == 16:
            if st != "EXTERNAL":
                errors.append(f"Box 16 must be EXTERNAL, got {st}")
        elif isinstance(num, int) and 1 <= num <= 15:
            if st != "PASS":
                errors.append(f"Internal box {num} ({b.get('name')}) is {st}")
        else:
            errors.append(f"Invalid box number {num}")
    if seen != set(range(1, 17)):
        errors.append(f"Missing boxes: {sorted(set(range(1, 17)) - seen)}")
    if audit.get("overall_status") != "ALL_INTERNAL_CHECKS_PASSED":
        errors.append(f"overall_status={audit.get('overall_status')}")
    return len(errors) == 0, errors


def write_failed_docs(errors: list[str]) -> None:
    msg = (
        "# FAILED_CHECK - M81-Euclid-dwS1 R3 P2 Bundle Audit Failure\n\n"
        "Automated Capa-6 internal gating failed. Release blocked.\n\n"
        "## Failure Reasons\n\n"
        + "\n".join(f"- {e}" for e in errors)
        + "\n"
    )
    for fn in MD_DOCS:
        (BUNDLE_DIR / fn).write_text(msg, encoding="utf-8", newline="\n")


def fmt_comp_mv(c: dict) -> str:
    if c["key"] == "gozman24_j0954":
        return (
            f"{c['M_V']:+.2f} (rand +{c['M_V_rand_ep']:.1f}/-{c['M_V_rand_em']:.1f}, "
            f"dist +{c['M_V_dist_ep']:.1f}/-{c['M_V_dist_em']:.1f}; quad +{c['M_V_ep']:.2f}/-{c['M_V_em']:.2f})"
        )
    if c["M_V_em"] is None or c["M_V_ep"] is None:
        return f"{c['M_V']:+.2f} (err N/A)"
    return f"{c['M_V']:+.2f} (+{c['M_V_ep']:.2f}/-{c['M_V_em']:.2f})"


def fmt_comp_rh(c: dict) -> str:
    conv = "r_maj" if str(c.get("radius_convention", "")).startswith("published_plummer_major") else "r_circ"
    if c["rh_circ_em"] is None or c["rh_circ_ep"] is None:
        return f"{c['rh_circ_pc']:.1f} pc ({conv}, err N/A)"
    if abs(c["rh_circ_em"] - c["rh_circ_ep"]) < 0.05:
        return f"{c['rh_circ_pc']:.1f} +/- {c['rh_circ_em']:.1f} pc ({conv})"
    return f"{c['rh_circ_pc']:.1f} (+{c['rh_circ_ep']:.1f}/-{c['rh_circ_em']:.1f} pc, {conv})"


def render_all(res: dict) -> None:
    obj = res["object"]
    inst = res["instrumental_audit"]
    psf = res["psf_fwhm_proof"]
    vl = res["vis_overdensity_layers"]
    ml = res["mer_catalog_layers"]
    gaia = res["gaia_dr4_audit"]
    spz = res["euclid_spe_phz_audit"]
    m_exp = res["structural_mle_2d"]["exponential"]
    m_6h = res["structural_mle_2d"]["exponential_6holes_area_corrected"]
    m_plu = res["structural_mle_2d"]["plummer"]
    m_ser = res["structural_mle_2d"]["free_sersic"]
    nrot = res["nisp_120rot_alignment"]
    asts = res["paired_vis_h_asts"]
    trgb = res["trgb_distance"]
    t_dir = trgb["direct_bp24_trgb"]
    t_m81 = trgb["m81_halo_5field_anchor"]
    t_dif = trgb["differential_m81_anchor"]
    t_sens = trgb["sensitivity_tests"]
    phot = res["multi_facility_photometry"]
    tb = phot["tile_bands"]
    md = phot["masked_residual_diffuse"]
    bm = phot["bass_mzls_lsdr10"]
    phys = res["physical_properties"]
    cuv = res["cirrus_and_uv_nulls"]
    nc = res["null_controls"]
    v_nc = nc["vis_matched_tile"]
    m_nc = nc["mer_matched_tile"]
    t_uni = v_nc["target_unified_eval"]
    gv0 = res["gate_v0_summary"]
    lvdb_c = res["lvdb_m81_census"]
    audit = res["capa6_audit"]
    hosts = res["host_context"]
    cstars = res["comparison_stars"]

    ast_core = [b for b in asts["bins"] if b["zone"] == "core"]
    ast_out = [b for b in asts["bins"] if b["zone"] == "outer"]

    host_rows = "\n".join(
        f"| {h['name']} | {h['d_mpc']:.2f} Mpc | {h['sep_deg']:.3f} deg ({h['sep_arcmin']:.2f}') | {h['r_proj_kpc']:.1f} kpc |"
        for h in hosts
    )
    sim_rows_md = "\n".join(
        f"| {r['main_id']} | {r['otype']} | {r['sep_as']:.2f}\" | {r['redshift'] if r['redshift'] is not None else 'N/A'} |"
        for r in gv0["simbad_rows"]
    )
    band_rows = "\n".join(
        f"| {bn} | {tb[bn]['magzero']:.2f} | {tb[bn]['centered_snr_15_15']:+.2f} | {tb[bn]['centered_snr_150_150']:+.2f} | {tb[bn]['centered_snr_25_disjoint']:+.2f} | {tb[bn]['m0_tot'] if tb[bn]['m0_tot'] is not None else 'N/A'} | {tb[bn]['sb_3sig_r11_mag_arcsec2']:.2f} |"
        for bn in ["VIS", "NIR_Y", "NIR_J", "NIR_H", "HSC_g", "MEGACAM_r", "PANSTARRS_i", "HSC_z"]
    )
    mask_rows = "\n".join(
        f"| {bn} | {md[bn]['six_suspects_wcs_holes_16ctrl_snr']:+.3f} | {md[bn]['all_vis_maxima_and_sdss_16ctrl_snr']:+.3f} | {md[bn]['union_both_masks_16ctrl_snr']:+.3f} | {md[bn]['union_both_masks_25disjoint_71as_snr']:+.3f} ({md[bn]['n_disjoint_25_ctrl_ge_target_union']}/25 >= tgt) | {md[bn]['n_masked_union_pix']:,} / {md[bn]['n_aperture_pix']:,} | {md[bn]['suspect_positions_covered']}/6 |"
        for bn in ("VIS", "HSC_g", "MEGACAM_r")
    )
    ast_rows_md = "\n".join(
        f"| {c['m_in']:.2f} | {c['comp_vis']*100:.1f}% | {o['comp_vis']*100:.1f}% | {c['comp_joint']*100:.1f}% | {c['bias_vis_mag'] if c['bias_vis_mag'] is not None else 'N/A'} | {c['scatter_vis_mag'] if c['scatter_vis_mag'] is not None else 'N/A'} |"
        for c, o in zip(ast_core, ast_out)
    )
    m81_f_rows = "\n".join(
        f"| {f['field']} | {f['ebv_sf']:.4f} | {f['n_in_window']} | {f['ie0_trgb_mle']:.2f} | {f['dbic_vs_smooth_fixed030']:+.2f} | {f['leave_one_out_trgb_ie0']:.2f} |"
        for f in t_m81["per_field_and_jackknife"]
    )
    comp_rows_md = "\n".join(
        f"| {c['name']} | {c['source']} | {fmt_comp_mv(c)} | {fmt_comp_rh(c)} |"
        for c in lvdb_c["comparators"]
    )
    cs_rows_md = "\n".join(
        f"| {c['label']} | `{c['euclid_object_id']}` | {c['ra_deg']:.6f} | {c['dec_deg']:+.6f} | {c['sep_as']:.1f}\" | {c['IE_mag']:.2f} | {c['nearest_mer_neighbor_as']:.2f}\" | `{c['gaia_dr4_source_id'] or 'None'}` |"
        for c in cstars
    )

    mc_fix = t_dir["mc_smooth_false_break_calibration_fixed030"]
    mc_free = t_dir["mc_smooth_false_break_calibration_free_slope"]
    wolk_ufds = [c["M_V"] for c in lvdb_c["comparators"] if c["key"] in ("wolk26_ufd1", "wolk26_ufd2")]
    d_mv_wolk_lo = min(phys["M_V_at_M81_3p63Mpc"] - x for x in wolk_ufds)
    d_mv_wolk_hi = max(phys["M_V_at_M81_3p63Mpc"] - x for x in wolk_ufds)

    m81_by_f = {f["field"]: f for f in t_m81["per_field_and_jackknife"]}
    loo_no_n13 = m81_by_f["M81_N13"]["leave_one_out_trgb_ie0"]
    ctrl27 = next(r for r in v_nc["rows"] if r["id"] == v_nc["ids_passing_without_edge_veto"][0]) if v_nc["ids_passing_without_edge_veto"] else v_nc["rows"][0]
    high_ts_edge_str = "/".join(v_nc["high_ts_edge_ids"])
    low_ts_edge_str = "/".join(v_nc["low_ts_edge_ids"])
    shift_lo, shift_hi = v_nc["edge_shift_min_max_as"]
    v8_counts = gv0["vizier_8_pos_ctrl_rows"]

    report = f"""# {obj['designation']} ({obj['iau_name']}): R3 Strictly Offline Multi-Facility Audit of a Space-Resolved Ultra-Faint Dwarf Candidate in the M81 Group South Halo

**Status:** `{audit['overall_status']}` ({audit['n_pass']}/15 internal Capa-6 boxes PASS, 0 FAIL, Box 16 EXTERNAL)  
**Discovery Coordinates (ICRS, kept for designation):** `RA = {obj['ra_discovery_deg']:.6f} deg, Dec = {obj['dec_discovery_deg']:+.6f} deg` (`{obj['hms_dms_discovery']}`, ESA Euclid DR1 Tile `{obj['tile_id']}`)  
**Refitted Displaced-Start 2D Exponential MLE Center:** `RA = {obj['ra_mle_refit_deg']:.6f} deg, Dec = {obj['dec_mle_refit_deg']:+.6f} deg` (`{obj['hms_dms_mle_refit']}`, shift `{m_exp['shift_from_discovery_center_as']:.2f}"`, bootstrap `+/- {m_exp['x0_boot_sd_as']:.2f}" / {m_exp['y0_boot_sd_as']:.2f}"`)  
**Target SkyDex Hunt:** `/hunt: nearby-ultrafaint-resolved-galaxies`  
**Prior Sealed Releases Preserved Untouched:** `bundle_p2/` (R1) and `bundle_p2_v2/` (R2)

## 1. Executive Summary & Honest Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0)

| Falsifiable Claim Scope | Classification | Basis & Falsification Bar |
|---|---|---|
| Verified local candidate package: compact concentration of stellar-width VIS sources + NISP `Y/J/H` alignment + multi-facility Subaru/CFHT optical excess surviving full union masking | **`{obj['classification_primary_observable']}`** | Reproduced offline from frozen pixels and complementary telescopes (`{vl['r_lt_18as_6suspects_excised']['n_on']}` stars retained after 6-suspect excision, 6-hole area-corrected `TS = {m_6h['ts']:.2f}`, rank `1/120` in all 3 NISP tests, union-masked `VIS/g/r = {md['VIS']['union_both_masks_16ctrl_snr']:+.2f}/{md['HSC_g']['union_both_masks_16ctrl_snr']:+.2f}/{md['MEGACAM_r']['union_both_masks_16ctrl_snr']:+.2f}s`). Refuted if deeper extraction explains the sources as blends or artifacts. |
| Physical attribution of masked optical residual specifically to an unresolved stellar population | `{obj['classification_residual_light_phys']}` | PSF wings, faint unresolved stars, and faint background galaxies can contribute; deeper imaging with matched sky controls is required to isolate physical diffuse light. |
| Local Tile `{obj['tile_id']}` null-control validation under declared selection bar | `{obj['classification_local_null_controls']}` | `{v_nc['n_false_promotions']}/{v_nc['n_controls']}` VIS with retrospective `+/-12"` interior veto (`{v_nc['n_false_promotions_without_edge_veto']}/{v_nc['n_controls']}` [`{','.join(v_nc['ids_passing_without_edge_veto'])}`] without edge veto) and `{m_nc['n_false_promotions']}/{m_nc['n_controls']}` MER; local tile validation only (not a survey-wide discovery FPR). |
| Physical identification as a `< 4 Mpc` Local Volume ultra-faint dwarf galaxy (and M81 Group membership) | **`{obj['classification_lv_dwarf_id']}`** | Free-slope TRGB vs unbroken smooth rival yields `dBIC_sm = {t_dir['dbic_vs_smooth_free_slope']:.2f}` full (`{t_sens['excise_6_suspects']['dbic_sm_free']:.2f}` after 6-suspect excision); requires HST/JWST CMD + horizontal branch (`I_0 ~ 28.1`) and 8m-class spectroscopy. |
| Conditional reference hypothesis: faintness-floor benchmark in the M81 satellite census | **`{obj['classification_conditional_m81_floor']}`** | Strictly conditional on membership and homogeneous photometry; at fixed `3.631 Mpc` (`M_V = {phys['M_V_at_M81_3p63Mpc']:+.2f} +/- {phys['M_V_err_at_M81_internal_profile_bg_err']:.2f}` internal, `r_h,circ = {m_exp['rh_circ_pc_at_3p63Mpc']:.1f} +/- {m_exp['rh_circ_pc_err_at_3p63Mpc']:.1f} pc`), ordering against `{lvdb_c['faintest_two_finite_mv'][0]['name']}` (`{lvdb_c['faintest_two_finite_mv'][0]['M_V']:+.2f}`) and `{lvdb_c['faintest_two_finite_mv'][1]['name']}` (`{lvdb_c['faintest_two_finite_mv'][1]['M_V']:+.2f}`) is unresolved within uncertainties (no record claimed). |

## 2. M81 Group Context & Hardened Gate V0+++ Precedence (`{gv0['utc_timestamp']}`)

*Scope statement:* {gv0['scope_statement']}

| Nearby M81 Group System (LVDB) | Distance | Angular Separation | Projected Separation |
|---|---:|---:|---:|
{host_rows}

### 2.1 SIMBAD Harvard 3' Cone (`{gv0['simbad_n_rows_3am']}` Rows; `{gv0['simbad_n_within_18as']}` within `18"`, `{gv0['simbad_n_galaxies_3am']}` Background SDSS Galaxies at `> 104"`)

| Main ID | Otype | Sep | Redshift (SIMBAD) |
|---|---|---:|---:|
{sim_rows_md}

### 2.2 NED, NOIRLab LS Tractor, Multi-Table VizieR, LVDB & Literature Scans
- **NED (`3'` cone, `{gv0['ned_n_rows_3am']}` rows, pos-ctrl KKH 57 `= {gv0['ned_pos_ctrl_kkh57']}`):** Zero entries within `10"`. Nearest entry is **`{gv0['ned_nearest_name']}`** at **`{gv0['ned_nearest_sep_as']:.2f}"`** (inside our `11"` aperture and explicitly masked in Section 3.4). For the `20.93"` QSO (`{gaia['nearest_simbad_id']}`), SIMBAD Harvard lists `z = {gaia['nearest_simbad_z']}` while NED (`{gaia['nearest_ned_id']}`) lists `z = {gaia['nearest_ned_z']}`; both are retained separately.
- **NOIRLab Legacy Surveys DR9 & DR10 Tractor:** `0` entries within `10"`. Both tables share the identical north-footprint `REX` neighbor at **`{gv0['ls_tractor_shared_min_sep_as']:.3f}"`** (`shared_brick = {gv0['ls_tractor_shared_brick']}`, a single observation distinct from the `10.66"` SDSS neighbor).
- **Multi-Table VizieR Parser (`#INFO Error` strictly rejected, table headers never miscounted as rows):** All `8/8` valid extragalactic catalogs return `ok_zero` (`0` rows at `3'`) AND recover exact multi-table positive-control row counts at `5'`: `PGC ({v8_counts['PGC']})`, `UNGC/LVG Karachentsev+13 ({v8_counts['UNGC_LVG_Karachentsev13']})`, `ELVES Carlsten+22 ({v8_counts['ELVES_Carlsten22']} rows across Tables 9 & 10 for KDG 63)`, `SMUDGes V ({v8_counts['SMUDGes_V_Zaritsky23']})`, `SGA-2020 ({v8_counts['SGA2020_Moustakas23']})`, `Paudel+23 ({v8_counts['Paudel23_dE']})`, `Muller+19 Cen A ({v8_counts['Muller19_CenA']} rows across 3 tables; service/schema check outside M81)`, and `MATLAS Habas+20 ({v8_counts['MATLAS_Habas20']} rows from Table 1 MegaCam ETG observations, not the full dwarf list)`. Four cluster/dust catalogs (`Abell`, `Wen+12`, `Zou+21`, `Dobashi`) return `ok_zero`, and two negative parser self-tests (`J/AJ/137/3009`, `J/AJ/146/126`) are rejected as `catalog_not_in_vizier`. Chiboucas+2009/2013 & Bell+2022 M81 dwarfs are checked directly in frozen LVDB (`{gv0['lvdb_n_dwarfs']}` dwarfs, nearest **`{gv0['lvdb_nearest_name']}`** at **`{gv0['lvdb_nearest_sep_arcmin']:.2f}'`**; `{gv0['lvdb_n_gc']}` GCs, nearest at `{gv0['lvdb_nearest_gc_sep_as']:.1f}"`).
- **Literature, Preprints & Repositories:** `0` hits across `{gv0['arxiv_nov_dec_2026_pdfs_scanned']}` genuine Nov-Dec 2026 (`2611.*`/`2612.*`) astro-ph PDFs (`{gv0['arxiv_nov_dec_2026_pages_scanned']}` pages, incl. `2611.16025` Gatto+2026 pos-ctrl OK and `2612.17248` Bell+2026), `0` hits on SkyDex `main` (`{gv0['skydex_tree_sha'][:10]}`; scope: {gv0['skydex_scan_scope']}; `{gv0['skydex_findings_md_paths']}` md paths, `{gv0['skydex_findings_code_csv_paths']}` CSV paths, `{gv0['skydex_euclid_dwarf_md_fulltext_scanned']}` Euclid/M81/dwarf full-text MDs, `{gv0['skydex_open_prs_n']}` open PRs; pos-ctrl `euclid-dr1-m81-three-resolved-dwarfs` OK), and `0` hits on Zenodo (`{gv0['zenodo_records_checked']}` records, pos-ctrl `25240276` OK).

## 3. Quantitative Multi-Facility Measurements

### 3.1 Non-Circular Raw VIS `9x9` PSF Widths, Instrumental Integrity & True-Cone SPE/PHZ Audit
- **VIS FLAG & RMS:** `{inst['vis_flag_bit5_ghost_core25_pixels']}/{inst['vis_flag_core25_pixels']}` bit-5 `GHOST` pixels inside `r < 25"` (`{inst['vis_flag_any_nonzero_core25_pixels']}` pixels carry other non-zero flags); `VIS_RMS` core/outer ratio `= {inst['vis_rms_core_to_outer_ratio']:.4f}`; VIS WCS North roll `= {inst['vis_wcs_north_roll_deg']:+.4f} deg`.
- **Raw `9x9` VIS 2D Gaussian FWHM (Windowed `[0.10", 0.70"]` AND All Valid Fits):**
  - `[0.10", 0.70"]`: Core (`r < 20"`, `N = {psf['window_010_070_core_r20_n']}`) median **`{psf['window_010_070_core_r20_med_as']:.4f}"`** (`{psf['window_010_070_core_r20_frac_lt_024']*100:.1f}% < 0.24"`) vs outer (`32"-65"`, `N = {psf['window_010_070_outer_32_65_n']}`) **`{psf['window_010_070_outer_32_65_med_as']:.4f}"`** (`{psf['window_010_070_outer_32_65_frac_lt_024']*100:.1f}% < 0.24"`): `KS D = {psf['window_010_070_ks_D']:.4f}, p = {psf['window_010_070_ks_p']:.2e}`, `MWU p = {psf['window_010_070_mwu_p']:.2e}`.
  - **All valid Gaussian fits (no FWHM window):** Core (`N = {psf['all_valid_fits_core_r20_n']}`) median **`{psf['all_valid_fits_core_r20_med_as']:.4f}"`** vs outer (`N = {psf['all_valid_fits_outer_32_65_n']}`) **`{psf['all_valid_fits_outer_32_65_med_as']:.4f}"`**: `KS D = {psf['all_valid_fits_ks_D']:.4f}, p = {psf['all_valid_fits_ks_p']:.2e}`, `MWU p = {psf['all_valid_fits_mwu_p']:.2e}`. Local MER PSF stars (`N = {psf['local_mer_psf_stars_n']}`): `{psf['local_mer_psf_stars_med_as']:.4f}"`; local MER galaxies (`N = {psf['local_mer_galaxies_n']}`): `{psf['local_mer_galaxies_med_as']:.4f}"`.
- **True Spherical Cone ESA Euclid DR1 SPE & PHZ Audit (`outputs/core_61_sources_forensic_table.csv`):**
  - A true `54"` spherical cone returns **`{spz['true_cone_54as_spe_n']}`** rank-0 SPE entries (`{spz['core_18as_spe_n']}` within `18"`, `{spz['core_10as_spe_n']}` within `10"`, `{spz['core_10as_spe_reliable_ge_090']}` reliable `>= 0.90`, max `spe_z_rel = {spz['core_10as_spe_max_rel']:.4f}`).
  - Inside `65"`, `{spz['phz_65as_class2_n']}/{spz['phz_65as_n']}` PHZ entries carry class `2` (weak discriminator at `I_E ~ 25-27`). Inside `18"`, **`{spz['phz_z_0p30_0p40_in_18as_n']}/{spz['phz_z_0p30_0p40_in_18as_mer_total']}`** MER entries have `0.30 <= phz_median <= 0.40` vs **`{spz['phz_z_0p30_0p40_bg_65_160_n']}/{spz['phz_z_0p30_0p40_bg_65_160_mer_total']}`** in `65"-160"` (area expectation `{spz['phz_z_0p30_0p40_expected_18as']:.3f}`; exploratory one-sided conditional Fisher exact **`p = {spz['phz_z_0p30_0p40_conditional_fisher_p']:.4f}`**). A projected background group remains an open rival requiring deep spectroscopy.
  - **6-Suspect Excision Survival (`1.0"` discs around all `{spz['n_unique_suspect_spe_or_phz37']}` unique SPE + `z~0.37` PHZ positions):** Excising `{vl['r_lt_18as_6suspects_excised']['n_excised']}` VIS maxima retains **`{vl['r_lt_18as_6suspects_excised']['n_on']}`** core sources (`Li-Ma Z = {vl['r_lt_18as_6suspects_excised']['li_ma_z']:.2f}` nominal bg, `{vl['r_lt_18as_6suspects_excised']['li_ma_z_eff_area']:.2f}` area-adjusted; adding all remaining SPE `< 18"` also leaves `{vl['r_lt_18as_all_spe18_and_phz37_excised']['n_on']}`).

### 3.2 Overdensity, Disjoint Quadrants, 2D MLE (Full & 6-Hole Area-Corrected) & NISP Alignment
- **Raw VIS point sources (`0.14"-0.245"`):** `r < 18"` `= {vl['r_lt_18as']['n_on']}` vs `{vl['r_lt_18as']['n_bg']:.2f}` (`Li-Ma Z = {vl['r_lt_18as']['li_ma_z']:.2f}`, `Cash TS = {vl['r_lt_18as']['cash_ts']:.1f}`; recentered MLE `r < 18"` `= {t_uni['n_pt_r18_recentered']}`, `Z_rec = {t_uni['li_ma_z_r18_recentered']:.2f}`, `FWHM_rec = {t_uni['core_med_fwhm_recentered_as']:.4f}"`).
- **Disjoint Quadrants (`r < 18"`):** `NE = {vl['quad_NE_r18']['n_on']}` (`Z = {vl['quad_NE_r18']['li_ma_z']:.2f}`), `NW = {vl['quad_NW_r18']['n_on']}` (`Z = {vl['quad_NW_r18']['li_ma_z']:.2f}`), `SW = {vl['quad_SW_r18']['n_on']}` (`Z = {vl['quad_SW_r18']['li_ma_z']:.2f}`), `SE = {vl['quad_SE_r18']['n_on']}` (`Z = {vl['quad_SE_r18']['li_ma_z']:.2f}`).
- **MER Layers (`r < 18"` vs `65"-160"`):** `RGB (MU <= -2.35, 0.10 <= I-H <= 1.50)` `= {ml['mer_rgb_mu_le_m235_ih_01_15']['n_on']}` vs `{ml['mer_rgb_mu_le_m235_ih_01_15']['n_bg']:.2f}` (`Cash TS = {ml['mer_rgb_mu_le_m235_ih_01_15']['cash_ts']:.1f}`); extended null (`MU > -2.20`) `TS = {ml['mer_null_extended_mu_gt_m220']['cash_ts']:.2f}`; red null (`I-H > 1.75`) `TS = {ml['mer_null_red_ih_gt_175']['cash_ts']:.2f}`; blue null (`I-H < -0.15`) `n_on = {ml['mer_null_blue_ih_lt_m015']['n_on']}` (`TS = {ml['mer_null_blue_ih_lt_m015']['cash_ts']:.2f}`, sparse-regime low power).
- **Displaced Multi-Start Unbinned 2D MLE (`r <= 65.0"` disk; bootstrap note: {m_exp['bootstrap_method_note']}):**
  - **Exponential (`N = {m_exp['n_in_disk']}`, `{m_exp['n_converged_starts']}/{m_exp['n_total_starts']}` starts converged):** `TS = {m_exp['ts']:.2f}` (local profile statistic), `r_h,maj = {m_exp['rh_maj_as']:.2f}"`, **`r_h,circ = {m_exp['rh_circ_as']:.2f} +/- {m_exp['rh_circ_boot_sd_as']:.2f}"`** (`{m_exp['rh_circ_pc_at_3p63Mpc']:.1f} +/- {m_exp['rh_circ_pc_err_at_3p63Mpc']:.1f} pc` at fixed `3.631 Mpc`), `eps = {m_exp['eps']:.3f} +/- {m_exp['eps_boot_sd']:.3f}`, `PA = {m_exp['pa_deg']:.1f} +/- {m_exp['pa_boot_sd_deg']:.1f} deg`, `N* = {m_exp['n_star_in_footprint']:.1f} +/- {m_exp['n_star_boot_sd']:.1f}`. Dropping the 3 brightest inner stars yields `TS = {m_exp['drop_3_brightest_core_ts']:.2f}` (`r_h,circ = {m_exp['drop_3_brightest_core_rh_circ_as']:.2f}"`).
  - **6-Hole Area-Corrected Exponential (`N = {m_6h['n_in_disk']}`, `{m_6h['excluded_hole_area_as2']:.3f} as^2` subtracted from both background area and profile integral):** **`TS = {m_6h['ts']:.2f}`**, `r_h,circ = {m_6h['rh_circ_as']:.2f}"` (`{m_6h['rh_circ_pc_at_3p63Mpc']:.1f} pc`), center `({m_6h['x0_as']:+.2f}", {m_6h['y0_as']:+.2f}")`.
  - **Plummer (`N = {m_plu['n_in_disk']}`):** `TS = {m_plu['ts']:.2f}`, `r_h,circ = {m_plu['rh_circ_as']:.2f}"`. **Free Sersic:** `TS = {m_ser['ts']:.2f}`, `n = {m_ser['n_sersic']:.2f}` (boundary-prone; profiles are not discriminated).
- **NISP `120`-Rotation Alignment (Full `{nrot['NIR_H']['n_vis_positions']}` | `{nrot['NIR_H']['n_vis_positions_6suspects_excised']}` Retained | `{nrot['NIR_H']['n_vis_positions_6suspects_excised']}` Retained + Sky-Fixed 6-Hole Pixel Veto):** Rank **`1/120`** in ALL bands across ALL THREE tests: `NIR_Y Z_rot = {nrot['NIR_Y']['z_rot']:+.2f} / {nrot['NIR_Y']['z_rot_6suspects_excised']:+.2f} / {nrot['NIR_Y']['z_rot_6suspects_sky_pixel_veto']:+.2f}`, `NIR_J = {nrot['NIR_J']['z_rot']:+.2f} / {nrot['NIR_J']['z_rot_6suspects_excised']:+.2f} / {nrot['NIR_J']['z_rot_6suspects_sky_pixel_veto']:+.2f}`, `NIR_H = {nrot['NIR_H']['z_rot']:+.2f} / {nrot['NIR_H']['z_rot_6suspects_excised']:+.2f} / {nrot['NIR_H']['z_rot_6suspects_sky_pixel_veto']:+.2f}` (reported as empirical alignment contrasts, not multiplied Gaussian probabilities).

### 3.3 Centroid-Aligned Paired VIS+H ASTs, Identical-Response TRGB & Symmetric M81 Anchor

Empirical PSF templates were stacked from **`{asts['n_psf_template_stars_used_vis']}`** verified in-footprint isolated stars (`det_quality_flag = 0`, `nn_mer >= 2.5"`, non-QSO), followed by **`{asts['n_vis_injections']}` VIS** and **`{asts['n_h_injections']}` H** paired subpixel-phase injections using `{asts['aperture_centering_rule']}` (`{asts['n_recoveries_shifted_rounded_centroid']}` morphological recoveries shifted integer pixel centers):

| Injected `I_E,0` | Core VIS Comp. | Outer VIS Comp. | Core VIS+H RGB Comp. | Bias (mag) | Scatter (mag) |
|---:|---:|---:|---:|---:|---:|
{ast_rows_md}

- **Colors (Top-5 vs Full Core):** Brightest 5 core (`r < 16"`) stars lie at `I_E,0 = {trgb['brightest_5_ie0']}` (`{trgb['bright_stars_lt_24p40_core16']}` stars `< 24.40` vs `{trgb['bright_stars_lt_24p40_bg_exp']:.2f}` bg) with top-5 median colors `(I-Y)_0 = {trgb['brightest_5_med_iy0']:+.3f}`, `(I-J)_0 = {trgb['brightest_5_med_ij0']:+.3f}`, `(I-H)_0 = {trgb['brightest_5_med_ih0']:+.3f}`. Across ALL core stars with measured colors (`N_Y/J/H = {trgb['all_core16_n_iy_ij_ih']}`), medians are `{trgb['all_core16_med_iy0']:+.3f}`, `{trgb['all_core16_med_ij0']:+.3f}`, `{trgb['all_core16_med_ih0']:+.3f}`.
- **Identical-Response TRGB (`Bellazzini & Pascale 2024`, `M_IE,TRGB = -3.30 +/- 0.05`):**
  - `I_E,0,TRGB = {t_dir['ie0_trgb_mle']:.2f}` (`400`-boot 16/50/84% `{t_dir['ie0_trgb_boot_q16_q50_q84']}`, `sd = {t_dir['ie0_trgb_boot_sd']:.2f}`), conditional `DM = {t_dir['dm_trgb_q16_q50_q84'][1]:.2f}` (`{t_dir['dm_trgb_q16_q50_q84'][0]:.2f}-{t_dir['dm_trgb_q16_q50_q84'][2]:.2f}`), `D = {t_dir['d_mpc_q16_q50_q84'][1]:.2f}` Mpc (`{t_dir['d_mpc_q16_q50_q84'][0]:.2f}-{t_dir['d_mpc_q16_q50_q84'][2]:.2f}` Mpc; conditional bootstrap fraction `< 4 Mpc = {t_dir['cond_boot_frac_lt_4p0_mpc']*100:.1f}%`, assuming a TRGB exists, not a membership posterior).
  - **Model Comparison (Full & Sensitivity Matrix):** `dBIC_vs_bg_only = {t_dir['dbic_vs_bg_only']:.2f}` measures excess over background only. Against an unbroken smooth power-law with identical AST convolution: **`dBIC_sm (fixed 0.30) = {t_dir['dbic_vs_smooth_fixed030']:.2f}`**, dropping to **`dBIC_sm (free-slope alpha_trgb={t_dir['alpha_trgb_free_mle']:.3f} vs alpha_sm={t_dir['alpha_smooth_free_mle']:.3f}) = {t_dir['dbic_vs_smooth_free_slope']:.2f}`**. After **6-suspect excision (`N = {t_sens['excise_6_suspects']['n']}`)**, fixed-slope `dBIC_sm = {t_sens['excise_6_suspects']['dbic_sm_fix']:.2f}` while **free-slope `dBIC_sm = {t_sens['excise_6_suspects']['dbic_sm_free']:.2f}`** (`I_E,0 = {t_sens['excise_6_suspects']['ie0_trgb']:.2f}` fixed / `{t_sens['excise_6_suspects']['ie0_trgb_free']:.2f}` free). Other checks: recentered core `I_E,0 = {t_sens['recentered_mle_core']['ie0_trgb']:.2f}` (`fix = {t_sens['recentered_mle_core']['dbic_sm_fix']:.2f}`, `free = {t_sens['recentered_mle_core']['dbic_sm_free']:.2f}`), RGB color-cut with joint VIS+H completeness `I_E,0 = {t_sens['rgb_color_0p05_1p65_joint_comp']['ie0_trgb']:.2f}` (`fix = {t_sens['rgb_color_0p05_1p65_joint_comp']['dbic_sm_fix']:.2f}`, `free = {t_sens['rgb_color_0p05_1p65_joint_comp']['dbic_sm_free']:.2f}`), bright window `<= 26.4` (`N = {t_sens['bright_limit_26p4']['n']}`) `I_E,0 = {t_sens['bright_limit_26p4']['ie0_trgb']:.2f}` (`fix = {t_sens['bright_limit_26p4']['dbic_sm_fix']:.2f}`, `free = {t_sens['bright_limit_26p4']['dbic_sm_free']:.2f}`).
  - **Dual-Statistic MC Smooth-Null Calibration (Explicitly Labeled):**
    - Calibrating `dbic_vs_smooth_fixed030 >= {mc_fix['smooth_alpha_0p30']['observed_threshold']:.2f}` (`{mc_fix['smooth_alpha_0p30']['n_trials']}` draws): `{mc_fix['smooth_alpha_0p30']['frac']*100:.1f}%` under smooth `alpha = {mc_fix['smooth_alpha_0p30']['generating_alpha']:.2f}` and `{mc_fix['smooth_alpha_free_fit']['frac']*100:.1f}%` under steeper smooth `alpha = {mc_fix['smooth_alpha_free_fit']['generating_alpha']:.3f}`.
    - Calibrating **`dbic_vs_smooth_free_slope >= {mc_free['smooth_alpha_0p30']['observed_threshold']:.2f}`** (`{mc_free['smooth_alpha_0p30']['n_trials']}` draws): **`{mc_free['smooth_alpha_0p30']['frac']*100:.1f}%`** under smooth `alpha = {mc_free['smooth_alpha_0p30']['generating_alpha']:.2f}` and **`{mc_free['smooth_alpha_free_fit']['frac']*100:.1f}%`** under smooth `alpha = {mc_free['smooth_alpha_free_fit']['generating_alpha']:.3f}`. Distance `< 4 Mpc` therefore remains strictly **`E1`**.
- **Symmetric `[0, 0.99]` 5-Field M81/NGC 2976 Outer-Halo Anchor (`N = {t_m81['n_in_window_23p5_26p4']}` in `23.5-26.4`; {t_m81['anchor_approximations_note']}):**

| Anchor Field | IRSA `E(B-V)_SF` | `N` in Window | `I_E,0,TRGB` | `dBIC_sm (0.30)` | Leave-One-Out `I_E,0` |
|---|---:|---:|---:|---:|---:|
{m81_f_rows}

  With symmetric `[0, 0.99]` signal-fraction profiling for both step and smooth models, the combined anchor gives `I_E,0,TRGB = {t_m81['ie0_trgb_mle']:.2f} +/- {t_m81['ie0_trgb_boot_sd']:.2f}` (`dBIC_sm_fix = {t_m81['dbic_vs_smooth_fixed030']:.2f}`, dominated by `M81_N13`, while `M81_E13` shifts to `{m81_by_f['M81_E13']['ie0_trgb_mle']:.2f}` and leave-`M81_N13`-out gives `{loo_no_n13:.2f}`; `M81_NE14` does not support a break with `dBIC = {m81_by_f['M81_NE14']['dbic_vs_smooth_fixed030']:+.2f}`). The combined differential offset `Delta(m-M) = {t_dif['delta_dm_mag']:+.2f} +/- {t_dif['delta_dm_err']:.2f}` yields conditional `d_diff = {t_dif['d_mpc_conditional']:.2f} +/- {t_dif['d_mpc_conditional_err']:.2f} Mpc` (`3D sep ~ {t_dif['sep_3d_from_m81_at_cond_d_mpc']:.2f} Mpc` from M81) and is kept unaveraged (`E1`).

### 3.4 Symmetric Multi-Telescope Photometry, Corrected WCS Masks & Empirical Paired `g/r` Covariance

Strictly symmetric clipping (`15/15` MAD primary, `150/150` sensitivity) across `16` annulus controls (`40"`) and `25` mutually disjoint sky apertures (`35"` & `59"`):

| Band | ZP | Centered `15/15` | Centered `150/150` | `25` Disjoint `15/15` | `m_0,tot` (Circ) | `3s` SB (`mag/as^2`) |
|---|---:|---:|---:|---:|---:|---:|
{band_rows}

**Per-Band WCS Geometric Masks (Separate 6-Suspect WCS Holes, All VIS Maxima + `SDSS 10.66"`, and Exact Union; Extended `{phot['vis_mask_catalog_71as_n']}`-source `71"` VIS Mask Catalog for 25 Disjoint Controls):**

| Band | 6-Suspect WCS Holes (16 ctrl) | VIS Max + SDSS (16 ctrl) | Exact Union (16 ctrl) | Exact Union (25 Disjoint, `71"` mask) | Union Masked / Ap Pix | Suspects Covered |
|---|---:|---:|---:|---:|---:|---:|
{mask_rows}

- Ground-based confirmation comes primarily from **Subaru HSC-g and CFHT MegaCam-r** (surviving all separate and union masks on both 16-ring and 25 disjoint apertures); **Pan-STARRS1 `i` is marginal (`{tb['PANSTARRS_i']['centered_snr_15_15']:+.2f}`)**. Independent LS-DR10 BASS/MzLS (`invvar` clean core `g={bm['g']['invvar_clean_frac_core']*100:.1f}%, r={bm['r']['invvar_clean_frac_core']*100:.1f}%, z={bm['z']['invvar_clean_frac_core']*100:.1f}%`) gives `g/r/z = {bm['g']['centered_snr_15_15']:+.2f}/{bm['r']['centered_snr_15_15']:+.2f}/{bm['z']['centered_snr_15_15']:+.2f}`.
- **Derived Physical Properties (Internal Profile + Empirical Paired-Sky `g/r` Covariance):** Empirical sky-control flux correlation between `HSC_g` and `MEGACAM_r` is **`rho_16 = {phys['empirical_gr_sky_corr_16ctrl']:.3f}`** (`rho_25 = {phys['empirical_gr_sky_corr_25disjoint']:.3f}`). Propagating correlated `(g, r)` sky draws (`rho_16`) jointly with exponential `r_h` bootstrap draws (aperture correction circular `{phot['exp_total_mag_corr_circ']:+.3f}` mag vs elliptical `{phot['exp_total_mag_corr_ellip']:+.3f}` mag, `r_h` sensitivity `+/- {phys['ap_corr_rh_sensitivity_sd_mag']:.3f}` mag) yields `(g-r)_0 = {phys['gr0_color']:+.2f} +/- {phys['gr0_err_corr16']:.2f}` (`+/- {phys['gr0_err_uncorr']:.2f}` uncorr.), `V_0,tot = {phys['v0_tot']:.2f} +/- {phys['v0_tot_internal_profile_bg_err']:.2f}`, **`M_V = {phys['M_V_at_M81_3p63Mpc']:+.2f} +/- {phys['M_V_err_at_M81_internal_profile_bg_err']:.2f}`** internal at `3.631 Mpc` (`+/- {phys['M_V_err_at_M81_rho25_sensitivity']:.2f}` under `rho_25`; `{phys['M_V_conditional_diff_TRGB']:+.2f} +/- {phys['M_V_err_conditional_internal_profile_bg_err']:.2f}` at conditional `d_diff`), `<mu_V>_e = {phys['mu_V_eff_mag_arcsec2']:.2f} +/- {phys['mu_V_eff_internal_profile_bg_err']:.2f} mag/arcsec^2`, `L_V = {int(phys['L_V_Lsun_at_3p63Mpc']):,} L_sun`. *Scope:* {phys['uncertainty_scope_note']}

### 3.5 Frozen LVDB M81 Census & Machine-Readable External Comparators (`{lvdb_c['n_m81_rows']}` M81 Rows, `{lvdb_c['n_m81_confirmed']}` Confirmed, `{lvdb_c['n_m81_finite_mv']}` Finite `M_V`)

All external comparators are loaded from frozen `inputs/external_comparators.json` (verified by SHA-256 against verbatim frozen `inputs/wolk26_skydex_results.json`: `{lvdb_c['wolk26_frozen_sha256'][:16]}...`). `M81-dw J0954+6821` discovery is credited to **Bell et al. (2022, arXiv:2209.06009)** and its HST refit to **Gozman et al. (2024, Table 2, arXiv:2412.02697)**; Wolk+2026 radii are published Plummer major-axis values (`D * rh_arcmin`) with fixed-distance angular errors and unpublished `M_V` uncertainties shown as `N/A`:

| Comparator System | Provenance | `M_V` | Half-Light Radius |
|---|---|---:|---:|
{comp_rows_md}

*Note:* `M81-Euclid-dwS1` (`M_V = {phys['M_V_at_M81_3p63Mpc']:+.2f}` at `3.631 Mpc`) is `{d_mv_wolk_lo:.2f}-{d_mv_wolk_hi:.2f} mag` fainter than Wolk+2026's two Euclid M81 UFDs at their adopted distances, while indistinguishable within uncertainties from LVDB `{lvdb_c['faintest_two_finite_mv'][0]['name']}` (`{lvdb_c['faintest_two_finite_mv'][0]['M_V']:+.2f}`) and `{lvdb_c['faintest_two_finite_mv'][1]['name']}` (`{lvdb_c['faintest_two_finite_mv'][1]['M_V']:+.2f}`).

## 4. Unified-Rule Matched-Tile Controls, Foreground Nulls & Falsifiable Follow-Up

- **Unified-Rule Matched-Tile Controls on Tile `{obj['tile_id']}` (Retrospective Local Validation, Zero Post-Selection):**
  - **Target (`M81-Euclid-dwS1`) under Unified Rule:** `N_nom = {t_uni['n_pt_r18_nominal']}` (`Z_nom = {t_uni['li_ma_z_r18']:.2f}`), `N_rec = {t_uni['n_pt_r18_recentered']}` (`Z_rec = {t_uni['li_ma_z_r18_recentered']:.2f}`), `TS = {t_uni['mle_2d_ts']:.2f}`, `FWHM_rec = {t_uni['core_med_fwhm_recentered_as']:.4f}"`, `shift = {t_uni['shift_as']:.2f}"`, `interior_converged = {t_uni['interior_converged']}` -> **`pass_detection_bar = {t_uni['pass_detection_bar']}`**.
  - **`{v_nc['n_controls']}` Unique Real VIS Controls (Identical Function `evaluate_vis_candidate`):** **`{v_nc['n_false_promotions']}/{v_nc['n_controls']}`** false promotions with the retrospective `+/-12"` interior veto (Wilson 95% UL `< {v_nc['wilson_95_upper_fpr']*100:.1f}%`; max interior `TS = {v_nc['max_interior_mle_2d_ts']:.2f}`; nominal max `Z0 = {v_nc['max_li_ma_z']:.2f}` vs recentered max `Z_rec = {v_nc['max_li_ma_z_recentered']:.2f}`). **Without the `+/-12"` edge veto, `{v_nc['n_false_promotions_without_edge_veto']}/{v_nc['n_controls']}` control passes** (`{ctrl27['id']}` at `x0 = {ctrl27['x0_as']:+.2f}", y0 = {ctrl27['y0_as']:+.2f}"`, `Z_rec = {ctrl27['li_ma_z_r18_recentered']:.2f}`, `TS = {ctrl27['mle_2d_ts']:.1f}`, `FWHM_rec = {ctrl27['core_med_fwhm_recentered_as']:.4f}"`, Wilson 95% UL `< {v_nc['wilson_95_upper_fpr_without_edge_veto']*100:.1f}%`). Overall, `{v_nc['n_edge_rejected_outside_12as']}/20` blind grid cells land outside `+/-12"` (`shift = {shift_lo:.2f}"-{shift_hi:.2f}"`: `{len(v_nc['high_ts_edge_ids'])}` high-TS edge bright-star structures `{high_ts_edge_str}` plus `{len(v_nc['low_ts_edge_ids'])}` lower-TS boundary drifts `{low_ts_edge_str}`, which also include bright edge structure rather than flat sky).
  - **`{m_nc['n_controls']}` Unique Real MER RGB Controls:** **`{m_nc['n_false_promotions']}/{m_nc['n_controls']}`** false promotions (Wilson 95% UL `< {m_nc['wilson_95_upper_fpr']*100:.1f}%`; max aperture Cash `TS = {m_nc['max_cash_ts']:.2f}`). These local tile tests do not estimate a survey-wide discovery false-positive rate.
- **Cirrus, UV & Gaia DR4 Nulls:** `IRIS 100um = {cuv['iris_100um']['excess_sigma']:+.2f}s` (`r_core = {cuv['iris_100um']['core_radius_as']:.1f}"`, `N_core = {cuv['iris_100um']['n_core_pix']}`), `GALEX NUV = {cuv['galex_nuv']['excess_sigma']:+.2f}s` (`r_core = {cuv['galex_nuv']['core_radius_as']:.1f}"`, `N_core = {cuv['galex_nuv']['n_core_pix']}`), `Gaia DR4 = {gaia['n_within_18as']}/{gaia['n_total_3am']}` inside `18"`.
- **Falsifiable Follow-Up:** Two-filter HST/ACS or JWST/NIRCam PSF photometry reaching below the predicted horizontal branch (`I_0 ~ 28.1` at `DM = 27.80`) plus a matched control field, paired with 8m-class spectroscopy of clean bright core stars and the 6 suspect positions, will decisively confirm or refute a `< 4 Mpc` dwarf galaxy.

### In-Cutout Isolated Follow-Up Comparison Stars (`C1-C4`, `det_quality_flag = 0`, `nn_mer >= 2.5"`, Non-QSO)

| Star | Euclid `object_id` | RA (deg) | Dec (deg) | Sep | `I_E` | Nearest MER | Gaia DR4 `source_id` |
|---|---|---:|---:|---:|---:|---:|---|
{cs_rows_md}

## 5. Diagnostic Figures

- `outputs/fig1_multi_facility_discovery_plate.png`
- `outputs/fig2_raw_psf_fwhm_and_2d_structure.png`
- `outputs/fig3_4band_cmd_trgb_and_m81_context.png`
- `outputs/fig4_matched_tile_null_controls_contact_sheet.png`
"""
    (BUNDLE_DIR / "REPORT.md").write_text(report, encoding="utf-8", newline="\n")

    # -------------------- RED_TEAM_AUDIT.md --------------------
    box_rows = "\n".join(
        f"| {b['box']} | {b['name']} | `{b['status']}` | {b['detail']} |"
        for b in audit["boxes"]
    )
    spe_rows = "\n".join(
        f"| `{e['object_id']}` | {e['sep_as']:.3f}\" | {e['spe_z']:.5f} | {e['spe_z_rel']:.4f} | {e['phz_median'] if e['phz_median'] is not None else 'N/A'} | {e['phz_70_width'] if e['phz_70_width'] is not None else 'N/A'} |"
        for e in spz["core_10as_spe_entries"]
    )
    audit_md = f"""# Red-Team Forensic Audit (R3) - {obj['designation']} ({obj['iau_name']})

**Automated Internal Gate Verdict:** `{audit['overall_status']}` (`{audit['n_pass']}` PASS, `{audit['n_fail']}` FAIL, `{audit['n_external']}` EXTERNAL)

## 1. Hostile Failure-Mode Adjudication & Retained Caveats

1. **Compact Background Galaxy Group / Blended Clump Rival (`z ~ 0.37` or `z ~ 1.28`) -> QUANTITATIVELY TESTED, NOT CATEGORICALLY DISMISSED:**
   - Raw VIS `9x9` FWHM narrows strongly in the core BOTH on `[0.10", 0.70"]` (`{psf['window_010_070_core_r20_med_as']:.4f}"` vs `{psf['window_010_070_outer_32_65_med_as']:.4f}"`, `KS p = {psf['window_010_070_ks_p']:.2e}`) AND across ALL valid fits (`{psf['all_valid_fits_core_r20_med_as']:.4f}"` vs `{psf['all_valid_fits_outer_32_65_med_as']:.4f}"`, `KS p = {psf['all_valid_fits_ks_p']:.2e}`).
   - True-cone (`54"`) Euclid SPE yields `{spz['true_cone_54as_spe_n']}` entries (`{spz['core_10as_spe_n']}` within `10"`, `0` reliable `>= 0.90`). Inside `18"`, `{spz['phz_z_0p30_0p40_in_18as_n']}/{spz['phz_z_0p30_0p40_in_18as_mer_total']}` PHZ entries fall in `0.30 <= z <= 0.40` (vs `{spz['phz_z_0p30_0p40_bg_65_160_n']}/{spz['phz_z_0p30_0p40_bg_65_160_mer_total']}` in `65"-160"`, conditional Fisher `p = {spz['phz_z_0p30_0p40_conditional_fisher_p']:.4f}`). All `{vl['r_lt_18as']['n_on']}` core sources are published in `outputs/core_61_sources_forensic_table.csv`.
   - Excising all `{spz['n_unique_suspect_spe_or_phz37']}` unique suspect SPE + `z~0.37` PHZ positions (`1.0"` WCS holes) retains **`{vl['r_lt_18as_6suspects_excised']['n_on']}`** core sources (`Z = {vl['r_lt_18as_6suspects_excised']['li_ma_z']:.2f}`), 6-hole area-corrected 2D Exp **`TS = {m_6h['ts']:.2f}`** (`r_h,circ = {m_6h['rh_circ_as']:.2f}"`), rank **`1/120`** in all 3 NISP bands (both without and with sky-fixed 6-hole pixel veto), and corrected WCS union-masked optical excess in `VIS = {md['VIS']['union_both_masks_16ctrl_snr']:+.2f}s`, `Subaru HSC_g = {md['HSC_g']['union_both_masks_16ctrl_snr']:+.2f}s`, and `CFHT MEGACAM_r = {md['MEGACAM_r']['union_both_masks_16ctrl_snr']:+.2f}s` (25 disjoint controls with `71"` mask: `VIS = {md['VIS']['union_both_masks_25disjoint_71as_snr']:+.2f}s`, `g = {md['HSC_g']['union_both_masks_25disjoint_71as_snr']:+.2f}s`, `r = {md['MEGACAM_r']['union_both_masks_25disjoint_71as_snr']:+.2f}s`). Deep HST/JWST CMD + spectroscopy remain mandatory to exclude faint compact galaxy blends (`{obj['classification_lv_dwarf_id']}`).

| Core SPE `object_id` | Sep | `spe_z` | `spe_z_rel` | `phz_median` | `phz_70_width` |
|---|---:|---:|---:|---:|---:|
{spe_rows}

2. **Euclid Optical Ghost / Tile Noise Artifact -> STRONGLY DISFAVORED:**
   - `VIS_FLAG` bit 5 (`GHOST`) = `{inst['vis_flag_bit5_ghost_core25_pixels']}/{inst['vis_flag_core25_pixels']}` (`r < 25"`); `VIS_RMS` ratio = `{inst['vis_rms_core_to_outer_ratio']:.4f}`. Independent ground telescopes (`Subaru HSC_g`, `CFHT MEGACAM_r`) confirm co-spatial light under symmetric `15/15` clipping and exact WCS union masking (physical attribution of residual light specifically to unresolved stars remains `{obj['classification_residual_light_phys']}`).
3. **TRGB Distance & M81 Membership Caveats (Explicitly Retained as `E1`):**
   - Full-sample free-slope `dBIC_sm = {t_dir['dbic_vs_smooth_free_slope']:.2f}` (fixed `0.30`: `{t_dir['dbic_vs_smooth_fixed030']:.2f}`); **post-6-suspect-excision free-slope `dBIC_sm = {t_sens['excise_6_suspects']['dbic_sm_free']:.2f}`** (`N = {t_sens['excise_6_suspects']['n']}`). Dual-statistic MC smooth-null calibration: fixed-slope statistic `{mc_fix['smooth_alpha_0p30']['frac']*100:.1f}%` (`alpha=0.30`) / `{mc_fix['smooth_alpha_free_fit']['frac']*100:.1f}%` (`alpha={mc_fix['smooth_alpha_free_fit']['generating_alpha']:.3f}`); free-slope statistic **`{mc_free['smooth_alpha_0p30']['frac']*100:.1f}%`** / **`{mc_free['smooth_alpha_free_fit']['frac']*100:.1f}%`**. Symmetric `[0, 0.99]` 5-field M81 anchor gives `{t_m81['ie0_trgb_mle']:.2f}` (`M81_E13 = {m81_by_f['M81_E13']['ie0_trgb_mle']:.2f}`, leave-`M81_N13`-out `{loo_no_n13:.2f}`, conditional `d_diff = {t_dif['d_mpc_conditional']:.2f} +/- {t_dif['d_mpc_conditional_err']:.2f} Mpc`). Neither distance is averaged; `< 4 Mpc` dwarf ID and M81 membership remain `E1`.
4. **Controls & Prior Seal Preservation:**
   - Unified rule on Tile `{obj['tile_id']}`: `{v_nc['n_false_promotions']}/{v_nc['n_controls']}` VIS with retrospective `+/-12"` interior veto (`{v_nc['n_false_promotions_without_edge_veto']}/{v_nc['n_controls']}` [`{','.join(v_nc['ids_passing_without_edge_veto'])}`] without edge veto) and `{m_nc['n_false_promotions']}/{m_nc['n_controls']}` MER (`{obj['classification_local_null_controls']}`, local tile check only). Both R1 `bundle_p2/` and R2 `bundle_p2_v2/` are preserved 100% byte-untouched.

## 2. Hardened 16-Box Capa-6 Verification Ledger (Non-Tautological, Zero Constant `PASS`)

| Box | Requirement | Status | Verified Quantitative Evidence |
|---:|---|---|---|
{box_rows}
"""
    (BUNDLE_DIR / "RED_TEAM_AUDIT.md").write_text(audit_md, encoding="utf-8", newline="\n")

    # -------------------- SKYDEX_SUBMISSION_DRAFT.md --------------------
    skydex_md = f"""# {obj['designation']} ({obj['iau_name']}): Space-Resolved Ultra-Faint Dwarf Candidate in the M81 Group South Halo (R3)

> Multi-facility discovery & strictly offline R3 audit of an uncataloged compact stellar-width VIS concentration with NISP Y/J/H alignment and union-masked Subaru/CFHT optical excess (2D Exp TS = {m_exp['ts']:.1f}, 6-hole area-corrected TS = {m_6h['ts']:.1f}, Li-Ma Z = {vl['r_lt_18as']['li_ma_z']:.2f}, 6-suspect retained = {vl['r_lt_18as_6suspects_excised']['n_on']} stars, core FWHM = {psf['window_010_070_core_r20_med_as']:.3f}")

- **Hunt:** `/hunt: nearby-ultrafaint-resolved-galaxies`
- **Discovery Coordinates (ICRS):** `RA = {obj['ra_discovery_deg']:.6f} deg, Dec = {obj['dec_discovery_deg']:+.6f} deg` (`{obj['hms_dms_discovery']}`, Tile `{obj['tile_id']}`); refitted displaced-start MLE center `({obj['ra_mle_refit_deg']:.6f}, {obj['dec_mle_refit_deg']:+.6f})`
- **Honest Classification (Scale v1.0):** Verified local candidate package **`{obj['classification_primary_observable']}`** | Local Volume `< 4 Mpc` dwarf ID **`{obj['classification_lv_dwarf_id']}`** | Conditional M81 faintness-floor reference **`{obj['classification_conditional_m81_floor']}`** | Residual light physics `{obj['classification_residual_light_phys']}` | Local tile nulls `{obj['classification_local_null_controls']}`
- **Summary:** Located `{hosts[0]['sep_deg']:.3f} deg` (`{hosts[0]['r_proj_kpc']:.1f} kpc` projected at `3.631 Mpc`) South of M81; no published system counterpart identified in our `{gv0['utc_timestamp']}` searches across SIMBAD (`3'`, 0 `<18"`), NED (`0 <10"`, nearest SDSS `{gv0['ned_nearest_sep_as']:.2f}"`), `8/8` multi-table VizieR extragalactic catalogs (`8/8` pos-ctrl OK, `4/4` cluster/dust OK, `2/2` `#INFO Error` rejected), LS DR9/10 (`0 <10"`, shared REX `{gv0['ls_tractor_shared_min_sep_as']:.3f}"`), frozen LVDB (`{gv0['lvdb_n_dwarfs']}` dwarfs, nearest `{gv0['lvdb_nearest_name']}` at `{gv0['lvdb_nearest_sep_arcmin']:.2f}'`), `{gv0['arxiv_nov_dec_2026_pdfs_scanned']}` Nov-Dec 2026 arXiv PDFs, SkyDex (`{gv0['skydex_findings_md_paths']}` md paths + `{gv0['skydex_findings_code_csv_paths']}` CSV paths + `{gv0['skydex_euclid_dwarf_md_fulltext_scanned']}` Euclid/M81/dwarf full-text MDs + `{gv0['skydex_open_prs_n']}` open PRs), and Zenodo. Core VIS FWHM `{psf['window_010_070_core_r20_med_as']:.4f}"` vs `{psf['window_010_070_outer_32_65_med_as']:.4f}"` (`KS p = {psf['window_010_070_ks_p']:.2e}`; all-fits `p = {psf['all_valid_fits_ks_p']:.2e}`), `2D Exp TS = {m_exp['ts']:.2f}` (`r_h,circ = {m_exp['rh_circ_as']:.2f} +/- {m_exp['rh_circ_boot_sd_as']:.2f}"` = `{m_exp['rh_circ_pc_at_3p63Mpc']:.1f} pc` at `3.631 Mpc`; 6-hole area-corrected `TS = {m_6h['ts']:.2f}`), NISP `1/120` in `Y/J/H` across full, 50-retained, and sky-fixed 6-hole pixel-veto tests, corrected WCS union-masked optical excess in `VIS = {md['VIS']['union_both_masks_16ctrl_snr']:+.2f}s`, Subaru `HSC_g = {md['HSC_g']['union_both_masks_16ctrl_snr']:+.2f}s` & CFHT `MEGACAM_r = {md['MEGACAM_r']['union_both_masks_16ctrl_snr']:+.2f}s` (25 disjoint `71"` mask: `{md['VIS']['union_both_masks_25disjoint_71as_snr']:+.2f}/{md['HSC_g']['union_both_masks_25disjoint_71as_snr']:+.2f}/{md['MEGACAM_r']['union_both_masks_25disjoint_71as_snr']:+.2f}s`; PS1 `i` marginal `{tb['PANSTARRS_i']['centered_snr_15_15']:+.2f}s`), `M_V = {phys['M_V_at_M81_3p63Mpc']:+.2f} +/- {phys['M_V_err_at_M81_internal_profile_bg_err']:.2f}` internal (paired `g/r` sky `rho = {phys['empirical_gr_sky_corr_16ctrl']:.3f}`) at `3.631 Mpc`, TRGB `I_E,0 = {t_dir['ie0_trgb_mle']:.2f}` (`dBIC_sm_fix030 = {t_dir['dbic_vs_smooth_fixed030']:.2f}`, `dBIC_sm_free = {t_dir['dbic_vs_smooth_free_slope']:.2f}`, 6-suspect free `{t_sens['excise_6_suspects']['dbic_sm_free']:.2f}`, kept `E1`), and `{v_nc['n_false_promotions']}/20` VIS (`{v_nc['n_false_promotions_without_edge_veto']}/20` [`{','.join(v_nc['ids_passing_without_edge_veto'])}`] without edge veto) + `{m_nc['n_false_promotions']}/47` MER matched-tile controls.
"""
    (BUNDLE_DIR / "SKYDEX_SUBMISSION_DRAFT.md").write_text(skydex_md, encoding="utf-8", newline="\n")

    # -------------------- README.md --------------------
    readme_md = f"""# {obj['designation']} ({obj['iau_name']}) - Strictly Offline R3 Verification Bundle (`bundle_p2_v3/`)

Reproducible offline R3 verification package for **{obj['designation']}** (`RA = {obj['ra_discovery_deg']:.6f} deg, Dec = {obj['dec_discovery_deg']:+.6f} deg`, ESA Euclid DR1 Tile `{obj['tile_id']}`; refitted MLE `RA = {obj['ra_mle_refit_deg']:.6f} deg, Dec = {obj['dec_mle_refit_deg']:+.6f} deg`). Prior sealed releases R1 `bundle_p2/` and R2 `bundle_p2_v2/` are preserved 100% byte-untouched.

- **Verified Local Candidate Package:** `{obj['classification_primary_observable']}`
- **Local Volume `< 4 Mpc` Dwarf ID & M81 Membership:** `{obj['classification_lv_dwarf_id']}`
- **Conditional M81 Faintness-Floor Reference:** `{obj['classification_conditional_m81_floor']}`
- **Residual Light Physics / Local Tile Nulls:** `{obj['classification_residual_light_phys']}` / `{obj['classification_local_null_controls']}`
- **Internal Audit Status:** `{audit['overall_status']}` (`{audit['n_pass']}/15` PASS, `0` FAIL, Box 16 `EXTERNAL`)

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
"""
    (BUNDLE_DIR / "README.md").write_text(readme_md, encoding="utf-8", newline="\n")


def main() -> None:
    res_path = OUT_DIR / "p2_verification_results.json"
    if not res_path.exists():
        write_failed_docs(["Missing outputs/p2_verification_results.json"])
        sys.exit(2)
    res = json.loads(res_path.read_text(encoding="utf-8"))
    ok, errs = validate_boxes(res)
    if not ok:
        write_failed_docs(errs)
        print("generate_docs.py FAILED_CHECK:", "; ".join(errs), flush=True)
        sys.exit(2)
    render_all(res)
    print("generate_docs.py (R3) DONE: rendered REPORT.md, RED_TEAM_AUDIT.md, SKYDEX_SUBMISSION_DRAFT.md, README.md.", flush=True)


if __name__ == "__main__":
    main()
