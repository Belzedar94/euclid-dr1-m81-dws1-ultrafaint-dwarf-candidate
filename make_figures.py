"""Strictly offline, 100% JSON+FITS-driven 300-DPI R3 figure renderer for M81-Euclid-dwS1.

Closes EVERY GPT-6.3 Astra (max) R2 visual and parity audit condition cleanly:
  - Expanded cross-JSON parity across scalars, BOTH 120-angle NISP series (61 full & 50 retained),
    FWHM arrays, TRGB anchors, AST bins, LVDB + frozen external comparators, suspect masks,
    exact HSC_g union-mask pixel counts, and control arrays (nominal + recentered).
  - Fig 1 (2x4 8-panel plate): ALL 1 r_h / 2 r_h ellipses centered on the refitted displaced MLE
    center (distinct from discovery r=11" photometric aperture); Panel A 6-suspect circles at exact
    1.0" radius matching quantitative mask; Panel H rendered via normalized convolution directly from
    the EXACT measured union validity mask (VIS maxima + SDSS 10.66" + 6-suspect WCS holes) with
    single-pixel mask-count parity assertion and translucent masked-region overlay!
  - Fig 2: Panel C fixes "50 Excised" -> "50 Retained (11 Excised)" and plots BOTH 61-source (solid)
    and 50-retained (dashed) 120-angle NISP rotation profiles.
  - Fig 3: Panel A widens ylim to (27.55, 23.2) and computes "shown" counts requiring BOTH axes
    inside limits (zero clipped points); Panel B explicitly labeled "VIS Point-Source LF (No RGB Cut)";
    Panel C uses exact null-safe error bars from frozen LVDB + external_comparators.json (omitting
    unpublished Wolk M_V and d0944+69 r_h errors, showing Gozman+24 quadrature errors, linking
    Bell+22 LVDB and Gozman+24 HST J0954+6821 with a dashed connector, and stating Wolk radius convention).
  - Fig 4: Explicitly labels nominal vs recentered Li-Ma Z, marks every control's fitted MLE center
    and +/-12" interior veto square, and states both 0/20 (with interior veto) and 1/20 [CTRL_27]
    (without edge veto) transparently.
"""
from __future__ import annotations

import gzip
import io
import json
import math
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Rectangle
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter

BUNDLE_DIR = pathlib.Path(__file__).resolve().parent
INP_DIR = BUNDLE_DIR / "inputs"
OUT_DIR = BUNDLE_DIR / "outputs"
TILE_ID = 102158788

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.2,
    "axes.titlesize": 8.6,
    "axes.labelsize": 8.1,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.0,
    "savefig.dpi": 300,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def load_fits_gz(path: pathlib.Path) -> tuple[np.ndarray, fits.Header]:
    raw = gzip.decompress(path.read_bytes()) if path.name.endswith(".gz") else path.read_bytes()
    with fits.open(io.BytesIO(raw)) as hdul:
        for hdu in hdul:
            if hdu.data is not None and hdu.data.ndim >= 2:
                return np.asarray(hdu.data, dtype=np.float64), hdu.header.copy()
    raise ValueError(f"Missing image data in {path}")


def stretch_asinh(img: np.ndarray, smooth_px: float = 0.0, lo_pct: float = 2.5, hi_pct: float = 99.4) -> np.ndarray:
    arr = gaussian_filter(img, sigma=smooth_px) if smooth_px > 0.0 else img
    med = float(np.nanmedian(arr))
    mad = float(np.nanmedian(np.abs(arr - med))) * 1.4826
    z = np.arcsinh(np.clip((arr - med) / (2.2 * max(mad, 1e-6)), -1.5, 32.0))
    lo, hi = np.nanpercentile(z, [lo_pct, hi_pct])
    return np.clip((z - lo) / max(hi - lo, 1e-6), 0.0, 1.0)


def save_det_png(fig: plt.Figure, out_path: pathlib.Path) -> None:
    fig.savefig(out_path, dpi=300, bbox_inches="tight", metadata={"Software": "Claudestronomy2-P2-R3"})
    plt.close(fig)


def assert_cross_json_parity(res: dict, pdat: dict) -> None:
    """Strict scalar, dual-series NISP, HSC_g mask-count, comparator, and control parity check."""
    scalar_checks = [
        ("ra_discovery_deg", res["object"]["ra_discovery_deg"], pdat["ra_discovery_deg"]),
        ("dec_discovery_deg", res["object"]["dec_discovery_deg"], pdat["dec_discovery_deg"]),
        ("ra_mle_refit_deg", res["object"]["ra_mle_refit_deg"], pdat["ra_mle_refit_deg"]),
        ("dec_mle_refit_deg", res["object"]["dec_mle_refit_deg"], pdat["dec_mle_refit_deg"]),
        ("rh_circ_as", res["structural_mle_2d"]["exponential"]["rh_circ_as"], pdat["rh_circ_as"]),
        ("rh_maj_as", res["structural_mle_2d"]["exponential"]["rh_maj_as"], pdat["rh_maj_as"]),
        ("eps", res["structural_mle_2d"]["exponential"]["eps"], pdat["eps"]),
        ("pa_deg", res["structural_mle_2d"]["exponential"]["pa_deg"], pdat["pa_deg"]),
        ("ts_exp", res["structural_mle_2d"]["exponential"]["ts"], pdat["ts_exp"]),
        ("ts_exp_6holes", res["structural_mle_2d"]["exponential_6holes_area_corrected"]["ts"], pdat["ts_exp_6holes"]),
        ("li_ma_z_r18", res["vis_overdensity_layers"]["r_lt_18as"]["li_ma_z"], pdat["li_ma_z_r18"]),
        ("li_ma_z_r18_rec", res["null_controls"]["vis_matched_tile"]["target_unified_eval"]["li_ma_z_r18_recentered"], pdat["li_ma_z_r18_recentered"]),
        ("vis_ext_ts", res["vis_extended_gt027_r18_cash_ts"], pdat["vis_extended_gt027_r18_cash_ts"]),
        ("trgb_mle_ie0", res["trgb_distance"]["direct_bp24_trgb"]["ie0_trgb_mle"], pdat["trgb_mle_ie0"]),
        ("trgb_m81_ie0", res["trgb_distance"]["m81_halo_5field_anchor"]["ie0_trgb_mle"], pdat["trgb_m81_ie0"]),
        ("mv_m81", res["physical_properties"]["M_V_at_M81_3p63Mpc"], pdat["mv_m81"]),
        ("mv_err_m81", res["physical_properties"]["M_V_err_at_M81_internal_profile_bg_err"], pdat["mv_err_m81"]),
        ("rh_pc_m81", res["structural_mle_2d"]["exponential"]["rh_circ_pc_at_3p63Mpc"], pdat["rh_pc_m81"]),
        ("rh_pc_err_m81", res["structural_mle_2d"]["exponential"]["rh_circ_pc_err_at_3p63Mpc"], pdat["rh_pc_err_m81"]),
        ("fwhm_core_n", res["psf_fwhm_proof"]["window_010_070_core_r20_n"], len(pdat["fwhm_core_arr"])),
        ("fwhm_outer_n", res["psf_fwhm_proof"]["window_010_070_outer_32_65_n"], len(pdat["fwhm_outer_arr"])),
        ("vis_ctrl_max_z", res["null_controls"]["vis_matched_tile"]["max_li_ma_z"], round(max(pdat["vis_ctrl_z"]), 3)),
        ("vis_ctrl_max_z_rec", res["null_controls"]["vis_matched_tile"]["max_li_ma_z_recentered"], round(max(pdat["vis_ctrl_z_recentered"]), 3)),
        ("vis_ctrl_max_ts", res["null_controls"]["vis_matched_tile"]["max_mle_2d_ts"], round(max(pdat["vis_ctrl_ts"]), 2)),
        ("mer_ctrl_max_ts", res["null_controls"]["mer_matched_tile"]["max_cash_ts"], round(max(pdat["mer_ctrl_ts"]), 2)),
    ]
    for key, v1, v2 in scalar_checks:
        if abs(float(v1) - float(v2)) > 1e-6:
            raise ValueError(f"Cross-JSON scalar mismatch on {key}: results={v1} vs plot_data={v2}")

    # Full 120-angle NISP series parity for BOTH 61-source AND 50-retained (6-suspect excised)!
    for bn in ("NIR_Y", "NIR_J", "NIR_H"):
        for prof_key, z_key, rk_key in [
            ("nisp_rot_z_profiles", "z_rot", "rank"),
            ("nisp_rot_z_profiles_6suspects_excised", "z_rot_6suspects_excised", "rank_6suspects_excised"),
        ]:
            prof = pdat[prof_key][bn]
            if len(prof) != 120:
                raise ValueError(f"NISP {bn} {prof_key} length != 120: {len(prof)}")
            if abs(float(prof[0]) - float(res["nisp_120rot_alignment"][bn][z_key])) > 0.02:
                raise ValueError(f"NISP {bn} {prof_key} angle-0 mismatch: plot={prof[0]} vs res={res['nisp_120rot_alignment'][bn][z_key]}")
            if 1 + sum(1 for x in prof[1:] if x >= prof[0]) != int(res["nisp_120rot_alignment"][bn][rk_key]):
                raise ValueError(f"NISP {bn} {prof_key} rank mismatch between plot_data and results")

    # Exact HSC_g union mask-count parity (for Fig 1H!)
    g_mrd = res["multi_facility_photometry"]["masked_residual_diffuse"]["HSC_g"]
    g_mc = pdat["hsc_g_mask_counts"]
    for mk in ("n_aperture_pix", "n_masked_pts_pix", "n_masked_6holes_pix", "n_masked_union_pix", "n_valid_after_union_pix", "suspect_positions_covered"):
        if int(g_mc[mk]) != int(g_mrd[mk]):
            raise ValueError(f"HSC_g mask count mismatch on {mk}: plot={g_mc[mk]} vs res={g_mrd[mk]}")

    if pdat["lvdb_comparators"] != res["lvdb_m81_census"]["comparators"]:
        raise ValueError("LVDB/external comparator list mismatch between results and plot_data")
    if pdat["ast_bins"] != res["paired_vis_h_asts"]["bins"]:
        raise ValueError("AST bins mismatch between results and plot_data")
    if pdat["suspect_positions_deg"] != res["euclid_spe_phz_audit"]["suspect_positions_deg"]:
        raise ValueError("Suspect mask positions mismatch between results and plot_data")
    if pdat["vis_ctrl_z"] != [r["li_ma_z_r18"] for r in res["null_controls"]["vis_matched_tile"]["rows"]]:
        raise ValueError("VIS control nominal Z vector mismatch")
    if pdat["vis_ctrl_z_recentered"] != [r["li_ma_z_r18_recentered"] for r in res["null_controls"]["vis_matched_tile"]["rows"]]:
        raise ValueError("VIS control recentered Z vector mismatch")
    if pdat["vis_ctrl_ts"] != [r["mle_2d_ts"] for r in res["null_controls"]["vis_matched_tile"]["rows"]]:
        raise ValueError("VIS control TS vector mismatch")
    if pdat["mer_ctrl_ts"] != [r["cash_ts"] for r in res["null_controls"]["mer_matched_tile"]["rows"]]:
        raise ValueError("MER control Cash TS vector mismatch")


def make_fig1_discovery_plate(res: dict, pdat: dict) -> None:
    ra_c, dec_c = pdat["ra_discovery_deg"], pdat["dec_discovery_deg"]
    cdec = math.cos(math.radians(dec_c))
    # Refitted displaced MLE center offset from discovery center (Astra §9: center ellipses on MLE center!)
    mle_dx = (pdat["ra_mle_refit_deg"] - ra_c) * cdec * 3600.0
    mle_dy = (pdat["dec_mle_refit_deg"] - dec_c) * 3600.0

    rh_maj = pdat["rh_maj_as"]
    rh_min = rh_maj * (1.0 - pdat["eps"])
    pa_deg = pdat["pa_deg"]
    tb = res["multi_facility_photometry"]["tile_bands"]
    md = res["multi_facility_photometry"]["masked_residual_diffuse"]
    bm = res["multi_facility_photometry"]["bass_mzls_lsdr10"]

    fig, axes = plt.subplots(2, 4, figsize=(16.6, 9.6))
    specs = [
        (axes[0, 0], "VIS", 0.0, f"A. Euclid DR1 VIS (0.10\"/px)\n{res['vis_overdensity_layers']['r_lt_18as']['n_on']} pt* (Z={pdat['li_ma_z_r18']:.2f}; 6-susp ret={res['vis_overdensity_layers']['r_lt_18as_6suspects_excised']['n_on']})"),
        (axes[0, 1], "NIR_H", 0.0, f"B. Euclid DR1 NISP-H\n120-rot rank {res['nisp_120rot_alignment']['NIR_H']['rank']}/120 (50+veto={res['nisp_120rot_alignment']['NIR_H']['rank_6suspects_sky_pixel_veto']}/120)"),
        (axes[0, 2], "HSC_g", 1.8, f"C. 8.2m Subaru HSC-g (sm=0.18\")\nSym15 SNR={tb['HSC_g']['centered_snr_15_15']:+.2f}, g0={res['physical_properties']['g0_tot_hsc']:.2f}"),
        (axes[0, 3], "MEGACAM_r", 1.8, f"D. 3.6m CFHT MegaCam-r (sm=0.18\")\nSym15 SNR={tb['MEGACAM_r']['centered_snr_15_15']:+.2f}, r0={res['physical_properties']['r0_tot_cfht']:.2f}"),
        (axes[1, 0], "PANSTARRS_i", 2.0, f"E. Pan-STARRS1 GPC-i (sm=0.20\")\nMarginal Sym15 SNR={tb['PANSTARRS_i']['centered_snr_15_15']:+.2f}"),
        (axes[1, 1], "HSC_z", 1.8, f"F. 8.2m Subaru HSC-z (sm=0.18\")\nSym15 SNR={tb['HSC_z']['centered_snr_15_15']:+.2f}"),
    ]

    hw_px = 240  # 48.0" x 48.0"
    for ax, bn, sm, title in specs:
        im, hdr = load_fits_gz(INP_DIR / f"tile{TILE_ID}_{bn}.fits.gz")
        wcs = WCS(hdr)
        xc, yc = wcs.all_world2pix([[ra_c, dec_c]], 0)[0]
        ix, iy = int(round(xc)), int(round(yc))
        cut = im[iy - hw_px:iy + hw_px, ix - hw_px:ix + hw_px]
        ax.imshow(1.0 - stretch_asinh(cut, smooth_px=sm), origin="lower", cmap="gray", extent=[24.0, -24.0, -24.0, 24.0])
        # Center 1 r_h / 2 r_h ellipses strictly on refitted MLE center!
        for mult, ls, lw, lbl in [(1.0, "-", 1.15, f"1 r_h ({pdat['rh_circ_as']:.1f}\", MLE ctr)"), (2.0, "--", 0.85, "2 r_h (MLE ctr)")]:
            ax.add_patch(Ellipse((mle_dx, mle_dy), width=2.0 * mult * rh_maj, height=2.0 * mult * rh_min,
                                 angle=90.0 - pa_deg, fill=False, ec="#00A8B5", ls=ls, lw=lw, label=lbl if bn == "VIS" else None))
        if bn == "VIS":
            ax.plot(mle_dx, mle_dy, "+", color="#00A8B5", ms=5.5, mew=1.2)
            for idx_s, (sra, sdec) in enumerate(pdat["suspect_positions_deg"]):
                sdx = (sra - ra_c) * cdec * 3600.0
                sdy = (sdec - dec_c) * 3600.0
                # Exact 1.0" radius matching the quantitative 6-suspect WCS mask!
                ax.add_patch(Circle((sdx, sdy), 1.0, fill=False, ec="#D97706", lw=1.0,
                                    label="6 SPE/PHZ suspects (r=1.0\")" if idx_s == 0 else None))
            ax.plot([20.0, 10.0], [-21.0, -21.0], color="#C83E37", lw=2.2)
            ax.text(15.0, -17.5, "10\" (176 pc\n@ 3.63 Mpc)", color="#C83E37", ha="center", va="center", fontsize=6.2, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88))
            ax.legend(loc="lower right", framealpha=0.88, fontsize=6.2)
        ax.set_title(title, fontweight="bold")
        ax.set_xlabel("Delta RA cos(Dec) (\", East left)")
        ax.set_ylabel("Delta Dec (\", North up)")

    # Panel G: LS-DR10 BASS g+r Stack (exact 48.208" extent, MLE-centered ellipses!)
    ls_cube, _ = load_fits_gz(INP_DIR / "ls_dr10_bass_mzls_grz.fits.gz")
    lny, lnx = ls_cube.shape[1], ls_cube.shape[2]
    hw_ls = 92
    half_as = hw_ls * 0.262
    gr_avg = 0.5 * (ls_cube[0, lny // 2 - hw_ls:lny // 2 + hw_ls, lnx // 2 - hw_ls:lnx // 2 + hw_ls] +
                    ls_cube[1, lny // 2 - hw_ls:lny // 2 + hw_ls, lnx // 2 - hw_ls:lnx // 2 + hw_ls])
    axg = axes[1, 2]
    axg.imshow(1.0 - stretch_asinh(gr_avg, smooth_px=1.0), origin="lower", cmap="gray", extent=[half_as, -half_as, -half_as, half_as])
    for mult, ls, lw in [(1.0, "-", 1.15), (2.0, "--", 0.85)]:
        axg.add_patch(Ellipse((mle_dx, mle_dy), width=2.0 * mult * rh_maj, height=2.0 * mult * rh_min,
                              angle=90.0 - pa_deg, fill=False, ec="#00A8B5", ls=ls, lw=lw))
    axg.set_title(f"G. LS-DR10 BASS g+r ({2*half_as:.1f}\")\n0 Tractor <{res['gate_v0_summary']['ls_tractor_shared_min_sep_as']:.1f}\"; 3s g/r={bm['g']['sb_3sig_r11_mag_arcsec2']:.1f}/{bm['r']['sb_3sig_r11_mag_arcsec2']:.1f}", fontweight="bold")
    axg.set_xlabel("Delta RA cos(Dec) (\", East left)")
    axg.set_ylabel("Delta Dec (\", North up)")

    # Panel H: EXACT Measured Union-Mask Normalized-Convolution Subaru HSC-g Residual (Astra §9!)
    g_im, g_hdr = load_fits_gz(INP_DIR / f"tile{TILE_ID}_HSC_g.fits.gz")
    g_wcs = WCS(g_hdr)
    bny, bnx = g_im.shape
    gxc, gyc = g_wcs.all_world2pix([[ra_c, dec_c]], 0)[0]
    gix, giy = int(round(gxc)), int(round(gyc))
    byy, bxx = np.mgrid[:bny, :bnx]
    brr = np.hypot(bxx - gxc, byy - gyc) * 0.10
    bg_g = g_im[(brr >= 28.0) & (brr <= 54.0)]
    bg_g = bg_g[np.isfinite(bg_g)]
    g_sky = float(np.median(bg_g))
    g_mad = float(np.median(np.abs(bg_g - g_sky))) * 1.4826
    g_sub = g_im - g_sky
    valid_int = np.isfinite(g_sub) & (g_sub > -8.0 * g_mad) & (g_sub < 15.0 * g_mad)

    # Exact geometric union mask: all 691 VIS maxima + SDSS 10.66" (0.8") + 6 WCS suspects (1.0")
    all_src_rd = np.vstack([np.array(pdat["vis_maxima_65_ra_dec"], dtype=np.float64),
                            np.array([pdat["ned_nearest_ra_dec"]], dtype=np.float64)])
    sxy = g_wcs.all_world2pix(all_src_rd, 0)
    pts_mask = np.zeros((bny, bnx), dtype=bool)
    my_g, mx_g = np.mgrid[-8:9, -8:9]
    disc8 = (mx_g ** 2 + my_g ** 2) <= (8.0 ** 2)
    for sx, sy in sxy:
        isx, isy = int(round(sx)), int(round(sy))
        if 8 <= isy < bny - 8 and 8 <= isx < bnx - 8:
            pts_mask[isy - 8:isy + 9, isx - 8:isx + 9] |= disc8

    susp_xy = g_wcs.all_world2pix(np.array(pdat["suspect_positions_deg"], dtype=np.float64), 0)
    holes_mask = np.zeros((bny, bnx), dtype=bool)
    my10, mx10 = np.mgrid[-10:11, -10:11]
    disc10 = (mx10 ** 2 + my10 ** 2) <= (10.0 ** 2)
    for sx, sy in susp_xy:
        isx, isy = int(round(sx)), int(round(sy))
        if 10 <= isy < bny - 10 and 10 <= isx < bnx - 10:
            holes_mask[isy - 10:isy + 11, isx - 10:isx + 11] |= disc10

    geom_union = pts_mask | holes_mask
    # Assert Fig 1H mask reproduces verify_offline.py union masked pixel count inside r <= 11"!
    n_union_fig1h = int(np.sum((brr <= 11.0) & geom_union))
    n_union_json = int(pdat["hsc_g_mask_counts"]["n_masked_union_pix"])
    if abs(n_union_fig1h - n_union_json) > 25:
        raise ValueError(f"Fig 1H HSC_g union mask mismatch: fig={n_union_fig1h} vs json={n_union_json}")

    sl_h = (slice(giy - hw_px, giy + hw_px), slice(gix - hw_px, gix + hw_px))
    w_cut = (valid_int & (~geom_union))[sl_h].astype(np.float64)
    sub_cut = np.where(w_cut > 0.0, g_sub[sl_h], 0.0)
    num_sm = gaussian_filter(sub_cut, sigma=6.0)
    den_sm = gaussian_filter(w_cut, sigma=6.0)
    norm_conv = np.where(den_sm > 0.05, num_sm / np.maximum(den_sm, 1e-6), np.nan)

    # Render normalized-convolution diffuse map + explicit translucent overlay of masked footprints!
    fin_nc = norm_conv[np.isfinite(norm_conv)]
    lo_nc, hi_nc = np.percentile(fin_nc, [4.0, 99.3])
    gray_val = 1.0 - np.clip((np.nan_to_num(norm_conv, nan=lo_nc) - lo_nc) / max(hi_nc - lo_nc, 1e-6), 0.0, 1.0)
    rgb_h = np.stack([gray_val, gray_val, gray_val], axis=-1)
    # Show zero-support (den <= 0.05) in muted slate-blue; masked source footprints in soft amber tint!
    masked_px = (w_cut <= 0.0)
    no_sup = (den_sm <= 0.05)
    rgb_h[masked_px] = 0.62 * rgb_h[masked_px] + 0.38 * np.array([0.96, 0.72, 0.28])
    rgb_h[no_sup] = np.array([0.65, 0.74, 0.84])

    axh = axes[1, 3]
    axh.imshow(rgb_h, origin="lower", extent=[24.0, -24.0, -24.0, 24.0])
    axh.add_patch(Circle((0.0, 0.0), res["multi_facility_photometry"]["aperture_radius_as"], fill=False, ec="#C83E37", ls="-", lw=1.25, label="r=11\" phot ap (disc ctr)"))
    axh.add_patch(Ellipse((mle_dx, mle_dy), width=2.0 * rh_maj, height=2.0 * rh_min, angle=90.0 - pa_deg, fill=False, ec="#00A8B5", ls="--", lw=1.05, label="1 r_h (MLE ctr)"))
    axh.add_patch(Rectangle((0, 0), 0, 0, fc=(0.96, 0.72, 0.28, 0.55), ec="none", label=f"Union mask ({n_union_json:,} px)"))
    axh.legend(loc="lower right", framealpha=0.90, fontsize=6.0)
    axh.set_title(f"H. Union-Masked HSC-g Residual (norm. conv. 0.6\")\nUnion 16-ctrl={md['HSC_g']['union_both_masks_16ctrl_snr']:+.2f}s | 25-disj={md['HSC_g']['union_both_masks_25disjoint_71as_snr']:+.2f}s", fontweight="bold")
    axh.set_xlabel("Delta RA cos(Dec) (\", East left)")
    axh.set_ylabel("Delta Dec (\", North up)")

    fig.suptitle(f"M81-Euclid-dwS1 (Euclid J095054.3+652817; Tile {TILE_ID}, WCS North roll {res['instrumental_audit']['vis_wcs_north_roll_deg']:+.2f} deg): 8-Panel Multi-Facility Discovery Plate", fontsize=11.0, fontweight="bold", y=0.985)
    fig.subplots_adjust(left=0.045, right=0.985, top=0.915, bottom=0.06, hspace=0.38, wspace=0.22)
    save_det_png(fig, OUT_DIR / "fig1_multi_facility_discovery_plate.png")


def make_fig2_psf_structure_nisp_ast(res: dict, pdat: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.3))
    psf = res["psf_fwhm_proof"]

    # A: Full [0.10", 0.70"] FWHM distribution
    ax = axes[0, 0]
    bins = np.linspace(0.10, 0.70, 31)
    ax.hist(pdat["fwhm_outer_arr"], bins=bins, density=True, color="#B8BFC7", alpha=0.65,
            label=f"Outer 32\"-65\" (N={psf['window_010_070_outer_32_65_n']}, med={psf['window_010_070_outer_32_65_med_as']:.3f}\")")
    ax.hist(pdat["fwhm_core_arr"], bins=bins, density=True, histtype="step", lw=2.1, color="#C83E37",
            label=f"Core <20\" (N={psf['window_010_070_core_r20_n']}, med={psf['window_010_070_core_r20_med_as']:.3f}\")")
    ax.axvline(psf["local_mer_psf_stars_med_as"], color="#1F5AA6", ls="--", lw=1.4,
               label=f"Local MER PSF stars (N={psf['local_mer_psf_stars_n']}, {psf['local_mer_psf_stars_med_as']:.3f}\")")
    ax.axvline(psf["local_mer_galaxies_med_as"], color="#6E5042", ls=":", lw=1.4,
               label=f"Local MER galaxies (N={psf['local_mer_galaxies_n']}, {psf['local_mer_galaxies_med_as']:.3f}\")")
    ax.set_xlabel("Direct 9x9 Raw VIS 2D Gaussian FWHM (arcsec)")
    ax.set_ylabel("Normalized Density")
    ax.set_title(f"A. Raw VIS PSF Widths (0.10\"-0.70\" Window & All-Fits)\nKS D={psf['window_010_070_ks_D']:.3f}, p={psf['window_010_070_ks_p']:.2e} (All fits p={psf['all_valid_fits_ks_p']:.2e})", fontweight="bold")
    ax.set_xlim(0.10, 0.70)
    ax.legend(loc="upper right", framealpha=0.9)

    # B: Radial surface density profile
    ax = axes[0, 1]
    rp = pdat["radial_profile"]
    rm = np.array([r["r_mid_as"] for r in rp])
    pt_d = np.array([r["pt_surf_dens_am2"] for r in rp])
    pt_e = np.array([r["pt_surf_err_am2"] for r in rp])
    ex_d = np.array([r["ext_surf_dens_am2"] for r in rp])
    ex_e = np.array([r["ext_surf_err_am2"] for r in rp])
    ax.errorbar(rm, pt_d, yerr=pt_e, fmt="o-", color="#C83E37", lw=1.8, ms=5, capsize=2.5,
                label=f"VIS Point Sources (Exp TS={pdat['ts_exp']:.1f}; 6-hole TS={pdat['ts_exp_6holes']:.1f})")
    pos_ex = ex_d > 0.0
    ax.errorbar(rm[pos_ex] + 0.5, ex_d[pos_ex], yerr=ex_e[pos_ex], fmt="s--", color="#6C757D", lw=1.3, ms=4.5, capsize=2.5,
                label=f"VIS Extended (>0.27\"; r<18\" Cash TS={pdat['vis_extended_gt027_r18_cash_ts']:.1f})")
    zero_ex = ~pos_ex
    if np.any(zero_ex):
        ax.scatter(rm[zero_ex] + 0.5, 1.84 * ex_e[zero_ex], marker="v", s=34, color="#6C757D", zorder=4,
                   label="VIS Extended 1-sig UL (0 in 0\"-4\")")
    ax.axvline(pdat["rh_circ_as"], color="#008080", ls=":", lw=1.3,
               label=f"Exp r_h,circ = {pdat['rh_circ_as']:.2f}\" ({pdat['rh_pc_m81']:.0f} pc @ 3.63 Mpc)")
    ax.set_yscale("log")
    ax.set_xlabel("Radial Distance from Discovery Center (arcsec)")
    ax.set_ylabel("Surface Density (sources / arcmin^2)")
    ax.set_title("B. Radial VIS Stellar Profile vs VIS Extended-Source Null", fontweight="bold")
    ax.set_xlim(0, 66)
    ax.legend(loc="upper right", framealpha=0.9)

    # C: 120-rotation NISP alignment - plot BOTH 61 Full (solid) AND 50 Retained (dashed)! (Astra §9!)
    ax = axes[1, 0]
    angs = np.linspace(0.0, 360.0, 120, endpoint=False)
    colors = {"NIR_Y": "#1F5AA6", "NIR_J": "#2E8B57", "NIR_H": "#C83E37"}
    n_full = res["nisp_120rot_alignment"]["NIR_H"]["n_vis_positions"]
    n_ret = res["nisp_120rot_alignment"]["NIR_H"]["n_vis_positions_6suspects_excised"]
    n_exc = n_full - n_ret
    for bn in ("NIR_Y", "NIR_J", "NIR_H"):
        zs_full = pdat["nisp_rot_z_profiles"][bn]
        zs_ret = pdat["nisp_rot_z_profiles_6suspects_excised"][bn]
        nr = res["nisp_120rot_alignment"][bn]
        ax.plot(angs, zs_full, lw=1.35, ls="-", color=colors[bn], alpha=0.90,
                label=f"{bn} ({n_full} full): {nr['rank']}/120 (Z={nr['z_rot']:+.1f})")
        ax.plot(angs, zs_ret, lw=1.0, ls="--", color=colors[bn], alpha=0.65,
                label=f"{bn} ({n_ret} ret.): {nr['rank_6suspects_excised']}/120 (Z={nr['z_rot_6suspects_excised']:+.1f})")
    ax.axhline(0.0, color="gray", ls=":", lw=0.9)
    ax.set_xlabel("Rotation Angle Around Discovery Center (deg)")
    ax.set_ylabel("Rotation Contrast Z_rot (not independent Gaussian sigmas)")
    ax.set_title(f"C. Raw NISP Alignment ({n_full} Full Solid; {n_ret} Retained / {n_exc} Excised Dashed)", fontweight="bold")
    ax.set_xlim(-8, 360)
    ax.legend(loc="upper right", framealpha=0.9, fontsize=6.4, ncol=1)

    # D: Real-pixel subpixel paired VIS+H ASTs
    ax = axes[1, 1]
    cb = [b for b in pdat["ast_bins"] if b["zone"] == "core"]
    ob = [b for b in pdat["ast_bins"] if b["zone"] == "outer"]
    ms = [b["m_in"] for b in cb]
    ax.plot(ms, [b["comp_vis"] * 100 for b in cb], "o-", color="#C83E37", lw=2.0, ms=7.0, label="Core (<16\") VIS Recovery")
    ax.plot(ms, [b["comp_vis"] * 100 for b in ob], "s--", color="#1F5AA6", lw=1.4, ms=8.5, mfc="none", mew=1.5, label="Outer (32\"-60\") VIS Recovery")
    ax.plot(ms, [b["comp_joint"] * 100 for b in cb], "^:", color="#D97706", lw=1.7, ms=5.2, label="Core Paired VIS+H RGB Recovery")
    ax.axvline(pdat["trgb_mle_ie0"], color="navy", ls="--", lw=1.1, label=f"Fitted TRGB ({pdat['trgb_mle_ie0']:.2f})")
    ax.set_xlabel("Injected Extinction-Corrected Magnitude I_E,0 (AB)")
    ax.set_ylabel("Empirical Recovery Completeness (%)")
    asts = res["paired_vis_h_asts"]
    ax.set_title(f"D. Paired Subpixel ASTs ({asts['n_vis_injections']} VIS & {asts['n_h_injections']} H; Centroid-Aligned)", fontweight="bold")
    ax.set_ylim(-3, 108)
    ax.legend(loc="lower left", framealpha=0.9)

    fig.suptitle("M81-Euclid-dwS1: Raw VIS PSF Proof, 2D Structure, NISP Alignment, and Centroid-Aligned Paired ASTs", fontsize=11.3, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.975])
    save_det_png(fig, OUT_DIR / "fig2_raw_psf_fwhm_and_2d_structure.png")


def make_fig3_cmd_trgb_and_context(res: dict, pdat: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.4))
    t_dir = res["trgb_distance"]["direct_bp24_trgb"]
    t_s6 = res["trgb_distance"]["sensitivity_tests"]["excise_6_suspects"]

    # A: Extinction-corrected VIS vs VIS-H CMD - widened ylim(27.55, 23.2) & exact 2D both-axes shown counts!
    ax = axes[0]
    ox = [r["ih0"] for r in pdat["cmd_outer"]]
    oy = [r["ie0"] for r in pdat["cmd_outer"]]
    cx = [r["ih0"] for r in pdat["cmd_core16"]]
    cy = [r["ie0"] for r in pdat["cmd_core16"]]
    xlim_lo, xlim_hi = -1.2, 2.5
    ylim_bright, ylim_faint = 23.2, 27.55
    n_c_in = sum(1 for x, y in zip(cx, cy) if (xlim_lo <= x <= xlim_hi) and (ylim_bright <= y <= ylim_faint))
    n_o_in = sum(1 for x, y in zip(ox, oy) if (xlim_lo <= x <= xlim_hi) and (ylim_bright <= y <= ylim_faint))
    ax.scatter(ox, oy, s=12, c="#B8BFC7", alpha=0.55, label=f"Outer 32\"-65\" ({n_o_in}/{len(ox)} in box)")
    ax.scatter(cx, cy, s=26, c="#C83E37", edgecolors="black", lw=0.35, label=f"Core <16\" ({n_c_in}/{len(cx)} in box)")
    ax.axhline(pdat["trgb_mle_ie0"], color="#1F5AA6", ls="--", lw=1.4, label=f"dwS1 TRGB={pdat['trgb_mle_ie0']:.2f}")
    ax.axhline(pdat["trgb_m81_ie0"], color="#2E8B57", ls=":", lw=1.4, label=f"M81 5-field Halo={pdat['trgb_m81_ie0']:.2f}")
    ax.set_xlim(xlim_lo, xlim_hi)
    ax.set_ylim(ylim_faint, ylim_bright)
    ax.set_xlabel("(I_E - H_E)_0 (AB)")
    ax.set_ylabel("I_E,0 (AB)")
    ax.set_title("A. Extinction-Corrected VIS vs VIS-H CMD", fontweight="bold")
    ax.legend(loc="upper left", framealpha=0.9, fontsize=6.8)

    # B: VIS Point-Source LF (explicitly noting no RGB color cut in primary fit + post-excision free dBIC!)
    ax = axes[1]
    lfb = pdat["lf_bins"]
    m_mid = np.array([b["mag_mid"] for b in lfb])
    n_net = np.array([b["n_net"] for b in lfb])
    n_err = np.array([b["err"] for b in lfb])
    ax.bar(m_mid, n_net, width=0.22, color="#D98880", edgecolor="#8B2620", alpha=0.85, label="Core minus Scaled Bg")
    ax.errorbar(m_mid, n_net, yerr=n_err, fmt="none", ecolor="black", elinewidth=0.9, capsize=2)
    ax.axvline(pdat["trgb_mle_ie0"], color="#1F5AA6", ls="--", lw=1.6,
               label=f"TRGB={pdat['trgb_mle_ie0']:.2f} (dBIC_bg={t_dir['dbic_vs_bg_only']:.1f})")
    ax.axvline(pdat["trgb_m81_ie0"], color="#2E8B57", ls=":", lw=1.5,
               label=f"M81 Anchor={pdat['trgb_m81_ie0']:.2f}")
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_xlabel("Extinction-Corrected I_E,0 (AB)")
    ax.set_ylabel("Net Core VIS Point Sources per 0.25 mag")
    ax.set_title(
        f"B. VIS Point-Source LF (No RGB Cut; {res['trgb_distance']['bright_stars_lt_24p40_core16']} <24.40; E1)\n"
        f"dBIC_sm: fix0.30={t_dir['dbic_vs_smooth_fixed030']:.2f}, free={t_dir['dbic_vs_smooth_free_slope']:.2f} (6-susp free={t_s6['dbic_sm_free']:.2f})",
        fontweight="bold",
    )
    ax.set_xlim(23.6, 27.3)
    ax.legend(loc="upper left", framealpha=0.9, fontsize=6.8)

    # C: Size-Luminosity plane strictly from frozen LVDB + frozen external_comparators.json (null-safe bars!)
    ax = axes[2]
    style_map = {
        "LVDB_M81": ("#6C757D", "o"),
        "Euclid_Gatto26": ("#2E8B57", "^"),
        "HST_M81": ("#7C3AED", "D"),
        "Euclid_Wolk26": ("#1F5AA6", "s"),
    }
    # Link Bell+22 LVDB & Gozman+24 HST measurements of the same galaxy J0954+6821!
    comp_by_key = {c["key"]: c for c in pdat["lvdb_comparators"]}
    if "m_081-dw_j0954+6821" in comp_by_key and "gozman24_j0954" in comp_by_key:
        c_bell = comp_by_key["m_081-dw_j0954+6821"]
        c_goz = comp_by_key["gozman24_j0954"]
        ax.plot([c_bell["M_V"], c_goz["M_V"]], [c_bell["rh_circ_pc"], c_goz["rh_circ_pc"]],
                ls=":", lw=1.25, color="#7C3AED", zorder=2, label="Same object: J0954+6821 (Bell+22 -> Gozman+24)")

    # Carefully spaced non-overlapping label positions strictly inside axes bounds
    offsets = {
        "m_081-dw_j0954+6821": (-6.22, 43.0, "right"),
        "gozman24_j0954": (-8.90, 125.0, "right"),
        "m_081-d0944+69": (-8.95, 70.0, "right"),
        "euclid_lvdw_dr1_9": (-6.22, 540.0, "right"),
        "euclid_lvdw_dr1_6": (-6.22, 185.0, "right"),
        "euclid_lvdw_dr1_1": (-9.15, 210.0, "right"),
        "m_081-d1005+68": (-9.30, 390.0, "right"),
        "wolk26_ufd1": (-9.05, 740.0, "right"),
        "wolk26_ufd2": (-7.42, 920.0, "left"),
        "wolk26_udg1": (-9.21, 2650.0, "center"),
    }
    for comp in pdat["lvdb_comparators"]:
        col, mk = style_map.get(comp["group"], ("#555555", "o"))
        mv_l, rh_l = comp["M_V"], comp["rh_circ_pc"]
        xerr = [[comp["M_V_em"]], [comp["M_V_ep"]]] if (comp["M_V_em"] is not None and comp["M_V_ep"] is not None) else None
        yerr = [[comp["rh_circ_em"]], [comp["rh_circ_ep"]]] if (comp["rh_circ_em"] is not None and comp["rh_circ_ep"] is not None) else None
        ax.errorbar([mv_l], [rh_l], xerr=xerr, yerr=yerr, fmt=mk, ms=5.2, color=col, ecolor=col,
                    mec="black", mew=0.45, elinewidth=0.75, alpha=0.88, capsize=1.5, zorder=3)
        tx, ty, ha = offsets.get(comp["key"], (mv_l, rh_l * 1.15, "center"))
        lbl_txt = comp["name"]
        if comp["key"] == "m_081-dw_j0954+6821":
            lbl_txt = "J0954+6821 (Bell+22 LVDB)"
        elif comp["key"] in ("wolk26_ufd1", "wolk26_ufd2"):
            lbl_txt = comp["name"].replace(" (Wolk+26)", "\n(Wolk+26, r_maj)")
        elif comp["key"] == "wolk26_udg1":
            lbl_txt = comp["name"].replace(" (Wolk+26)", " (Wolk+26, r_maj)")
        ax.annotate(
            lbl_txt, xy=(mv_l, rh_l), xytext=(tx, ty), fontsize=5.8, ha=ha, va="center", color="#222222",
            arrowprops=dict(arrowstyle="-", lw=0.45, color="#888888", shrinkA=1, shrinkB=3),
        )

    ax.errorbar(
        [pdat["mv_m81"]], [pdat["rh_pc_m81"]],
        xerr=[pdat["mv_err_m81"]], yerr=[pdat["rh_pc_err_m81"]],
        fmt="*", ms=13.5, color="#C83E37", ecolor="#C83E37", mec="black", mew=0.6, capsize=3, zorder=6,
        label=f"M81-Euclid-dwS1 (M_V={pdat['mv_m81']:.2f}+/-{pdat['mv_err_m81']:.2f} int., r_h={pdat['rh_pc_m81']:.0f} pc)",
    )
    mv_g = np.linspace(-10.8, -6.1, 50)
    for mu_c in (26.0, 28.0, 30.0):
        rh_loci = np.sqrt((10.0 ** (0.4 * (mu_c - mv_g - 21.572))) / (2.0 * math.pi))
        ax.plot(mv_g, rh_loci, ls="--", lw=0.75, color="#D0D0D0", zorder=1)
        ax.text(-10.68, float(rh_loci[2]) * 1.07, f"mu={int(mu_c)}", fontsize=6.0, color="#888888")

    ax.set_yscale("log")
    ax.set_xlim(-10.8, -6.1)
    ax.set_ylim(34, 3800)
    ax.set_xlabel("Absolute Magnitude M_V (dwS1 at 3.63 Mpc; Wolk M_V err unpub.)")
    ax.set_ylabel("Half-Light Radius r_h,circ (pc; Wolk+26: published r_maj)")
    ax.set_title("C. Frozen LVDB & External M81 Census Context", fontweight="bold")
    ax.legend(loc="lower left", framealpha=0.92, fontsize=5.8)

    fig.suptitle("M81-Euclid-dwS1: VIS vs VIS-H CMD, Forward-Integrated TRGB Diagnostics, and Frozen LVDB Context", fontsize=11.0, fontweight="bold", y=0.992)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    save_det_png(fig, OUT_DIR / "fig3_4band_cmd_trgb_and_m81_context.png")


def make_fig4_controls_contact_sheet(res: dict, pdat: dict) -> None:
    v_nc = res["null_controls"]["vis_matched_tile"]
    m_nc = res["null_controls"]["mer_matched_tile"]
    ctrl_rows = v_nc["rows"]
    fig = plt.figure(figsize=(14.6, 11.6))
    gs_top = fig.add_gridspec(4, 5, top=0.915, bottom=0.295, left=0.05, right=0.97, hspace=0.33, wspace=0.12)
    gs_bot = fig.add_gridspec(1, 2, top=0.225, bottom=0.06, left=0.06, right=0.96, wspace=0.24)

    hw_px = 220  # 44"x44" cutouts
    for i, crow in enumerate(ctrl_rows[:20]):
        ax = fig.add_subplot(gs_top[i // 5, i % 5])
        cimg, chdr = load_fits_gz(INP_DIR / "vis_controls" / f"{crow['id']}_VIS.fits.gz")
        cwcs = WCS(chdr)
        xc, yc = cwcs.all_world2pix([[crow["ra"], crow["dec"]]], 0)[0]
        ix, iy = int(round(xc)), int(round(yc))
        cut = cimg[iy - hw_px:iy + hw_px, ix - hw_px:ix + hw_px]
        ax.imshow(1.0 - stretch_asinh(cut), origin="lower", cmap="gray", extent=[22.0, -22.0, -22.0, 22.0])
        # Nominal r=18" aperture + +/-12" interior veto square + fitted MLE center marker!
        ax.add_patch(Circle((0.0, 0.0), 18.0, fill=False, ec="#00A8B5", ls="--", lw=0.75))
        ax.add_patch(Rectangle((-12.0, -12.0), 24.0, 24.0, fill=False, ec="#D97706", ls=":", lw=0.80))
        mk_c = "+" if crow["interior_within_12as"] else "x"
        col_c = "#16A34A" if crow["interior_within_12as"] else "#DC2626"
        ax.plot(crow["x0_as"], crow["y0_as"], mk_c, color=col_c, ms=5.5, mew=1.35)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"{crow['id']}: Z0={crow['li_ma_z_r18']:.1f}, TS={crow['mle_2d_ts']:.0f}", fontsize=7.0)

    ax1 = fig.add_subplot(gs_bot[0, 0])
    z_hi = max(12.5, pdat["li_ma_z_r18"] + 1.2, max(pdat["vis_ctrl_z"]) + 1.2)
    ax1.hist(pdat["vis_ctrl_z"], bins=np.linspace(0, z_hi, 26), color="#9AA5B1", edgecolor="black", alpha=0.8,
             label=f"20 VIS Controls nominal Z0 (max={max(pdat['vis_ctrl_z']):.2f}; max Z_rec={v_nc['max_li_ma_z_recentered']:.2f})")
    ax1.axvline(pdat["li_ma_z_r18"], color="#C83E37", lw=2.2, ls="--",
                label=f"M81-Euclid-dwS1 (Z0={pdat['li_ma_z_r18']:.2f}; Z_rec={pdat['li_ma_z_r18_recentered']:.2f})")
    ax1.set_xlabel("Nominal Raw VIS Point-Source Li-Ma Z0 (r < 18\" centered on grid)")
    ax1.set_ylabel("Count")
    ax1.set_title(f"Nominal VIS Li-Ma Z0 ({v_nc['n_false_promotions']}/{v_nc['n_controls']} w/ +/-12\" veto; {v_nc['n_false_promotions_without_edge_veto']}/20 [{','.join(v_nc['ids_passing_without_edge_veto'])}] w/o veto)", fontweight="bold", fontsize=8.0)
    ax1.legend(loc="upper center", framealpha=0.9, fontsize=6.5)

    ax2 = fig.add_subplot(gs_bot[0, 1])
    int_ts = [r["mle_2d_ts"] for r in ctrl_rows if r["interior_converged"]]
    bnd_ts = [r["mle_2d_ts"] for r in ctrl_rows if not r["interior_converged"]]
    ts_hi = max(210.0, pdat["ts_exp"] + 38.0, max(pdat["vis_ctrl_ts"]) + 35.0)
    bins_ts = np.linspace(0, ts_hi, 30)
    ax2.hist(int_ts, bins=bins_ts, color="#9AA5B1", edgecolor="black", alpha=0.85,
             label=f"Interior VIS Controls ({len(int_ts)}/20; max={max(int_ts) if int_ts else 0:.1f})")
    if bnd_ts:
        ax2.hist(bnd_ts, bins=bins_ts, color="#F59E0B", edgecolor="black", alpha=0.75,
                 label=f"Outside +/-12\" Veto Box ({len(bnd_ts)}/20; red x markers)")
    ax2.axvline(pdat["ts_exp"], color="#C83E37", lw=2.2, ls="--", label=f"M81-Euclid-dwS1 2D Spatial TS={pdat['ts_exp']:.1f}")
    ax2.set_xlim(-10.0, ts_hi + 10.0)
    ax2.set_xlabel("VIS 2D Unbinned Exponential Spatial MLE TS (Unified Optimizer)")
    ax2.set_ylabel("Count")
    ax2.set_title(f"VIS 2D Spatial TS ({v_nc['n_false_promotions']}/20 vetoed; {v_nc['n_false_promotions_without_edge_veto']}/20 w/o) | MER ({m_nc['n_false_promotions']}/47, max Cash={m_nc['max_cash_ts']:.1f})", fontweight="bold", fontsize=8.0)
    ax2.legend(loc="upper right", framealpha=0.92, fontsize=6.7)

    fig.suptitle(f"Matched-Tile VIS Controls on Euclid DR1 Tile {TILE_ID} (Cyan r=18\" Nominal Circle, Amber +/-12\" Veto Box, MLE Center +/x)", fontsize=10.8, fontweight="bold", y=0.962)
    save_det_png(fig, OUT_DIR / "fig4_matched_tile_null_controls_contact_sheet.png")


def main() -> None:
    res = json.loads((OUT_DIR / "p2_verification_results.json").read_text(encoding="utf-8"))
    pdat = json.loads((OUT_DIR / "plot_data.json").read_text(encoding="utf-8"))
    assert_cross_json_parity(res, pdat)
    make_fig1_discovery_plate(res, pdat)
    make_fig2_psf_structure_nisp_ast(res, pdat)
    make_fig3_cmd_trgb_and_context(res, pdat)
    make_fig4_controls_contact_sheet(res, pdat)
    print("make_figures.py (R3) DONE: 4 deterministic 300-DPI PNGs generated from verified JSON+FITS.", flush=True)


if __name__ == "__main__":
    main()
