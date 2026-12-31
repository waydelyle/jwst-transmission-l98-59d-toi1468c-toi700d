#!/usr/bin/env python3
"""
Generate all 4 publication figures for the JWST transmission spectroscopy
release (L 98-59 d, TOI-1468 c, TOI-700 d, and WASP-39 b positive control)
plus machine-readable figures/figure_data.json.

Visual design invariants:
- Fig 1: Both H2O bands (1.4 & 1.9 um) labeled, unobstructed legend, explicit
  method-specific title (Joint Pipeline A SOSS+G395H v3_ch4fixed, Pass-1 Post-R2 SOSS Amendment).
- Fig 2: Explicit +101 ppm display shift label, both retained-channel (88.5x) and
  full-order (137.5x) flux-loss ratios stated, raised y-axis headroom so legend clears all error bars.
- Fig 3: Explicit separation of fitted (<=11.0 um) vs extracted MIRI ranges, ascending
  min-max range labels for both MIRI series, extra headroom below legend.
- Fig 4: Provisional target-specific first framing; grouped non-overlapping histogram
  bars for all 40 blind spectral trials with exact bin edge at lnB = 5.0 and explicit
  cross-target (no TOI-700 d LC injection) subtitle.

Zero Python assert statements; zero U+2013/U+2014 dashes.
"""

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

WS = Path(__file__).resolve().parent.parent
SPEC_DIR = WS / "ROUND_1" / "spectra"
R2_DIR = WS / "ROUND_2"
R3_DIR = WS / "ROUND_3"
FIG_DIR = WS / "figures"

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 180,
})


def load_spec_bins(fname: str, ch_key: str, var_key: str = "spectrum_cm", w_max: float = 99.0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    d = json.loads((SPEC_DIR / fname).read_text(encoding="utf-8"))
    bins = [b for b in d["channels"][ch_key][var_key] if b["wave_um"] <= w_max]
    w = np.array([b["wave_um"] for b in bins], dtype=float)
    y = np.array([b["depth_ppm"] for b in bins], dtype=float)
    e = np.array([b["err_ppm"] for b in bins], dtype=float)
    return w, y, e


def main() -> int:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    pa = json.loads((R2_DIR / "pipelineA_converged_retrieval.json").read_text(encoding="utf-8"))
    ctrl = json.loads((R3_DIR / "controls_validation.json").read_text(encoding="utf-8"))
    spec_inj = json.loads((R3_DIR / "blind_injection_audit.json").read_text(encoding="utf-8"))

    fig_data = {}

    # ------------------------------------------------------------------
    # Figure 1: WASP-39 b Positive Control (SOSS + G395H)
    # ------------------------------------------------------------------
    w_s, y_s, e_s = load_spec_bins("jw01366-o001_t001_niriss_clear-gr700xd-substrip256_pipelineA.json", "NIS_ord1", "spectrum_cm", 2.55)
    w_n1, y_n1, e_n1 = load_spec_bins("jw01366-o003_t001_nirspec_f290lp-g395h-s1600a1-sub2048_pipelineA.json", "NRS1_ord-1", "spectrum_cm")
    w_n2, y_n2, e_n2 = load_spec_bins("jw01366-o003_t001_nirspec_f290lp-g395h-s1600a1-sub2048_pipelineA.json", "NRS2_ord-1", "spectrum_cm")

    wasp_pos = ctrl["positive_control_wasp39b"]
    co2_sig = wasp_pos["co2_sigma"]
    h2o_sig = wasp_pos["h2o_sigma"]
    lnb_co2 = wasp_pos["ln_B_co2"]
    lnb_h2o = wasp_pos["ln_B_h2o"]
    base_w = wasp_pos["baseline_depth_ppm"]

    fig, ax = plt.subplots(figsize=(9.2, 4.6))
    ax.axvspan(1.30, 1.55, color="#d0e8ff", alpha=0.55, label="H2O 1.4 & 1.9 um bands")
    ax.axvspan(1.80, 2.05, color="#d0e8ff", alpha=0.55)
    ax.axvspan(4.18, 4.48, color="#ffd8c4", alpha=0.60, label="CO2 4.3 um band")
    ax.errorbar(w_s, y_s, yerr=e_s, fmt="o", ms=4.5, color="#1f77b4", ecolor="#1f77b4", elinewidth=1.0, capsize=2, label="ERS 1366 NIRISS/SOSS O1 (<=2.55 um)")
    ax.errorbar(w_n1, y_n1, yerr=e_n1, fmt="s", ms=4.5, color="#2ca02c", ecolor="#2ca02c", elinewidth=1.0, capsize=2, label="ERS 1366 NIRSpec/G395H NRS1")
    ax.errorbar(w_n2, y_n2, yerr=e_n2, fmt="D", ms=4.5, color="#d62728", ecolor="#d62728", elinewidth=1.0, capsize=2, label="ERS 1366 NIRSpec/G395H NRS2")
    ax.axhline(base_w, color="#555555", ls="--", lw=1.0, alpha=0.75, label=f"Joint median baseline ({base_w:.1f} ppm)")

    ax.set_xlabel("Wavelength (um)")
    ax.set_ylabel("Transit Depth (ppm)")
    ax.set_xlim(0.80, 5.25)
    y_lo = min(float(np.min(y_s - e_s)), float(np.min(y_n1 - e_n1)), float(np.min(y_n2 - e_n2))) - 250
    y_hi = max(float(np.max(y_s + e_s)), float(np.max(y_n1 + e_n1)), float(np.max(y_n2 + e_n2))) + 520
    ax.set_ylim(y_lo, y_hi)
    ax.set_title(
        f"WASP-39 b Positive Control (Joint Pipeline A Retrieval, v3_ch4fixed)\n"
        f"CO2: {co2_sig:.2f} sigma (lnB={lnb_co2:+.1f}) | H2O: {h2o_sig:.2f} sigma (lnB={lnb_h2o:+.1f}) | Pass-1 Post-R2 SOSS Amendment",
        pad=10,
    )
    ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25, ls=":")
    fig.tight_layout(pad=1.2)
    fig.savefig(FIG_DIR / "fig1_wasp39b_positive_control.png", dpi=180)
    plt.close(fig)

    fig_data["fig1_wasp39b"] = {
        "soss_wave_um": w_s.tolist(), "soss_depth_ppm": y_s.tolist(), "soss_err_ppm": e_s.tolist(),
        "nrs1_wave_um": w_n1.tolist(), "nrs1_depth_ppm": y_n1.tolist(), "nrs1_err_ppm": e_n1.tolist(),
        "nrs2_wave_um": w_n2.tolist(), "nrs2_depth_ppm": y_n2.tolist(), "nrs2_err_ppm": e_n2.tolist(),
        "co2_sigma": co2_sig, "h2o_sigma": h2o_sig, "ln_B_co2": lnb_co2, "ln_B_h2o": lnb_h2o, "baseline_ppm": base_w,
    }

    # ------------------------------------------------------------------
    # Figure 2: L 98-59 d Multi-Epoch Repeatability (3 Usable Visits)
    # ------------------------------------------------------------------
    wl_s, yl_s, el_s = load_spec_bins("jw01201-o311_t019_niriss_clear-gr700xd-substrip96_pipelineA.json", "NIS_ord1", "spectrum_cm", 2.52)
    wl_v1a, yl_v1a, el_v1a = load_spec_bins("jw01224-o001_t009_nirspec_f290lp-g395h-s1600a1-sub2048_pipelineA.json", "NRS1_ord-1", "spectrum_cm")
    wl_v1b, yl_v1b, el_v1b = load_spec_bins("jw01224-o001_t009_nirspec_f290lp-g395h-s1600a1-sub2048_pipelineA.json", "NRS2_ord-1", "spectrum_cm")
    wl_v2a, yl_v2a, el_v2a = load_spec_bins("jw04098-o002_t011_nirspec_f290lp-g395h-s1600a1-sub2048_pipelineA.json", "NRS1_ord-1", "spectrum_cm")
    wl_v2b, yl_v2b, el_v2b = load_spec_bins("jw04098-o002_t011_nirspec_f290lp-g395h-s1600a1-sub2048_pipelineA.json", "NRS2_ord-1", "spectrum_cm")

    wl_v1 = np.concatenate([wl_v1a, wl_v1b])
    yl_v1 = np.concatenate([yl_v1a, yl_v1b])
    el_v1 = np.concatenate([el_v1a, el_v1b])
    wl_v2 = np.concatenate([wl_v2a, wl_v2b])
    yl_v2 = np.concatenate([yl_v2a, yl_v2b])
    el_v2 = np.concatenate([el_v2a, el_v2b])

    l98_cons = pa["targets"]["L 98-59 d"]["consensus"]
    l98_lnb = l98_cons["lnB_atmo_vs_tlse_gp_mean"]
    l98_h2s = l98_cons["H2S_lnB_mean"]
    l98_so2 = l98_cons["SO2_lnB_mean"]
    disp_shift = 101.0

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4), gridspec_kw={"width_ratios": [1.0, 1.35]})
    ax1.errorbar(wl_s, yl_s, yerr=el_s, fmt="o", ms=4.2, color="#1f77b4", capsize=2, label="GTO 1201 SOSS V1 (jw01201-o311)")
    ax1.axvspan(1.32, 1.50, color="#ffe8cc", alpha=0.5, label="Stellar H2O / TLSE regions")
    ax1.axvspan(1.80, 2.02, color="#ffe8cc", alpha=0.5)
    ax1.axhline(float(np.median(yl_s)), color="#555555", ls="--", lw=1.0)
    ax1.set_xlabel("Wavelength (um)")
    ax1.set_ylabel("Transit Depth (ppm)")
    ax1.set_title("L 98-59 d: Unpublished SOSS V1 (0.85-2.52 um)\n(jw04098-o001 excluded: 88.5x retained / 137.5x full-order loss)", fontsize=9.8)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)
    ax1.grid(alpha=0.25, ls=":")

    ax2.axvspan(3.30, 4.15, color="#e6f5d0", alpha=0.55, label="H2S / SO2 3.3-4.15 um region")
    ax2.axvspan(4.00, 4.80, color="#fde0ef", alpha=0.35, label="SO2 / CO2 4.0-4.8 um region")
    ax2.errorbar(wl_v1, yl_v1, yerr=el_v1, fmt="o", ms=4.2, color="#d95f02", capsize=2, label="G395H V1 jw01224-o001 (0.33 h pre-transit)")
    ax2.errorbar(wl_v2, yl_v2 + disp_shift, yerr=el_v2, fmt="s", ms=4.2, color="#7570b3", capsize=2, label=f"G395H V2 jw04098-o002 (+{int(disp_shift)} ppm display shift)")
    ax2.set_xlabel("Wavelength (um)")
    ax2.set_ylabel("Transit Depth (ppm)")
    ax2.set_title(
        f"L 98-59 d: G395H V1 vs V2 Repeatability (3-Visit Joint)\n"
        f"Converged 3-Seed Pipeline A: lnB={l98_lnb:+.3f} (H2S={l98_h2s:+.2f}, SO2={l98_so2:+.2f})"
    )
    ax2.set_ylim(1760, 2245)
    ax2.legend(loc="upper right", fontsize=8.0, frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.25, ls=":")
    fig.tight_layout(pad=1.2)
    fig.savefig(FIG_DIR / "fig2_l98_59d_repeatability_and_tlse.png", dpi=180)
    plt.close(fig)

    fig_data["fig2_l98_59d"] = {
        "soss_wave_um": wl_s.tolist(), "soss_depth_ppm": yl_s.tolist(), "soss_err_ppm": el_s.tolist(),
        "v1_wave_um": wl_v1.tolist(), "v1_depth_ppm": yl_v1.tolist(), "v1_err_ppm": el_v1.tolist(),
        "v2_wave_um": wl_v2.tolist(), "v2_depth_ppm": yl_v2.tolist(), "v2_err_ppm": el_v2.tolist(),
        "v2_display_shift_ppm": disp_shift,
        "converged_pa_lnB_mean": l98_lnb, "converged_pa_h2s_lnB": l98_h2s, "converged_pa_so2_lnB": l98_so2,
    }

    # ------------------------------------------------------------------
    # Figure 3: TOI-1468 c Full 0.85-11.0 um Spectrum & MIRI Ramp Diagnostic
    # ------------------------------------------------------------------
    wt_s, yt_s, et_s = load_spec_bins("jw03557-o007_t005_niriss_clear-gr700xd-substrip256_pipelineA.json", "NIS_ord1", "spectrum_cm", 2.52)
    wt_n1, yt_n1, et_n1 = load_spec_bins("jw03557-o008_t005_nirspec_f290lp-g395h-s1600a1-sub2048_pipelineA.json", "NRS1_ord-1", "spectrum_cm")
    wt_n2, yt_n2, et_n2 = load_spec_bins("jw03557-o008_t005_nirspec_f290lp-g395h-s1600a1-sub2048_pipelineA.json", "NRS2_ord-1", "spectrum_cm")
    wt_m, yt_m, et_m = load_spec_bins("jw03557-o009_t005_miri_p750l-slitlessprism_pipelineA.json", "MIRIMAGE_ord1", "spectrum_cm", 11.0)
    wt_md, yt_md, et_md = load_spec_bins("jw03557-o009_t005_miri_p750l-slitlessprism_pipelineA.json", "MIRIMAGE_ord1", "spectrum_direct", 11.0)

    t1468_lnb = pa["targets"]["TOI-1468 c"]["bayes_factors"]["lnB_atmo_vs_tlse_gp"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), gridspec_kw={"width_ratios": [1.35, 1.0]})
    ax1.axvspan(3.15, 3.55, color="#d9f0d3", alpha=0.55, label="CH4 / DMS 3.15-3.55 um")
    ax1.axvspan(6.50, 7.60, color="#fddbc7", alpha=0.45, label="DMS / DMDS 6.50-7.60 um")
    ax1.errorbar(wt_s, yt_s, yerr=et_s, fmt="o", ms=3.8, color="#1f77b4", capsize=1.5, label="SOSS O1 (0.85-2.52 um)")
    ax1.errorbar(wt_n1, yt_n1, yerr=et_n1, fmt="s", ms=3.8, color="#2ca02c", capsize=1.5, label="G395H NRS1")
    ax1.errorbar(wt_n2, yt_n2, yerr=et_n2, fmt="D", ms=3.8, color="#ff7f0e", capsize=1.5, label="G395H NRS2")
    ax1.errorbar(wt_m, yt_m, yerr=et_m, fmt="^", ms=4.8, color="#d62728", capsize=2.0, label="MIRI/LRS (5-11 um, debl.)")
    ax1.set_xscale("log")
    ax1.set_xticks([1, 2, 3, 5, 8, 11])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.set_xlabel("Wavelength (um, log scale)")
    ax1.set_ylabel("Transit Depth (ppm)")
    ax1.set_ylim(2390, 3450)
    ax1.set_title(
        f"TOI-1468 c: 0.85-11.0 um Fitted Spectrum (MIRI extracted <=11.6 um)\n"
        f"Converged Pipeline A (v3_ch4fixed): lnB={t1468_lnb:+.3f} (Calibrated Null)"
    )
    ax1.legend(loc="lower left", ncol=2, fontsize=7.5, frameon=True, framealpha=0.92)
    ax1.grid(alpha=0.25, ls=":")

    ax2.errorbar(wt_md, yt_md, yerr=et_md, fmt="o--", ms=4.5, color="#7f7f7f", alpha=0.85, capsize=2, label="Naive WL common-mode division (no per-bin ramp)")
    ax2.errorbar(wt_m, yt_m, yerr=et_m, fmt="^-", ms=5.0, color="#d62728", capsize=2, label="Per-bin exp. ramp + planet-b eclipse deblended")
    ax2.set_xlabel("MIRI/LRS Wavelength (um)")
    ax2.set_ylabel("Transit Depth (ppm)")
    ax2.set_ylim(1920, 4120)
    ax2.set_title("MIRI/LRS Chromatic Ramp Diagnostic (jw03557-o009)\nDirect: 2082.6-3668.9 vs Per-Bin: 2721.3-3027.2 ppm", fontsize=9.8)
    ax2.legend(loc="upper right", fontsize=8.0, frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.25, ls=":")
    fig.tight_layout(pad=1.2)
    fig.savefig(FIG_DIR / "fig3_toi1468c_full_0p85_11um_and_miri_eclipse.png", dpi=180)
    plt.close(fig)

    fig_data["fig3_toi1468c"] = {
        "soss_wave_um": wt_s.tolist(), "soss_depth_ppm": yt_s.tolist(), "soss_err_ppm": et_s.tolist(),
        "nrs1_wave_um": wt_n1.tolist(), "nrs1_depth_ppm": yt_n1.tolist(), "nrs1_err_ppm": et_n1.tolist(),
        "nrs2_wave_um": wt_n2.tolist(), "nrs2_depth_ppm": yt_n2.tolist(), "nrs2_err_ppm": et_n2.tolist(),
        "miri_deblended_wave_um": wt_m.tolist(), "miri_deblended_depth_ppm": yt_m.tolist(), "miri_deblended_err_ppm": et_m.tolist(),
        "miri_direct_cm_wave_um": wt_md.tolist(), "miri_direct_cm_depth_ppm": yt_md.tolist(), "miri_direct_cm_err_ppm": et_md.tolist(),
        "converged_pa_lnB": t1468_lnb,
    }

    # ------------------------------------------------------------------
    # Figure 4: TOI-700 d Transmission Spectrum & Blind Injection Audit
    # ------------------------------------------------------------------
    w7, y7, e7 = load_spec_bins("jw06193-o001_t001_niriss_clear-gr700xd-substrip256_pipelineA.json", "NIS_ord1", "spectrum_cm", 2.52)
    t700_v3_lnb = pa["targets"]["TOI-700 d"]["bayes_factors"]["lnB_atmo_vs_tlse_gp"]
    t700_v2_lnb = pa["targets"]["TOI-700 d (CH4-gap v2 sensitivity)"]["bayes_factors"]["lnB_atmo_vs_tlse_gp"]

    null_lnbs = [t["ln_B_atmo_vs_null"] for t in spec_inj["trials"] if t["truth_kind"] == "null"]
    strong_lnbs = [t["ln_B_atmo_vs_null"] for t in spec_inj["trials"] if t["truth_kind"] == "injection" and t["is_strong_injection"]]
    weak_lnbs = [t["ln_B_atmo_vs_null"] for t in spec_inj["trials"] if t["truth_kind"] == "injection" and not t["is_strong_injection"]]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))
    ax1.axvspan(1.592, 2.072, color="#fff2cc", alpha=0.65, label="Repaired CH4 opacity gap (1.59-2.07 um)")
    ax1.errorbar(w7, y7, yerr=e7, fmt="o", ms=4.5, color="#1f77b4", capsize=2, label="GO 6193 SOSS O1 (0.85-2.52 um)")
    ax1.axhline(667.9, color="#555555", ls="--", lw=1.0, label="Pipeline A WL depth (667.9 +- 23.3 ppm)")
    ax1.set_xlabel("Wavelength (um)")
    ax1.set_ylabel("Transit Depth (ppm)")
    ax1.set_title(
        f"TOI-700 d: 0.85-2.52 um Transmission Spectrum (Provisional First)\n"
        f"Pipeline A lnB={t700_v3_lnb:+.3f} (v3_ch4fixed) vs {t700_v2_lnb:+.3f} (v2)",
        fontsize=9.8,
    )
    ax1.legend(loc="lower left", fontsize=8.0, frameon=True, framealpha=0.92)
    ax1.grid(alpha=0.25, ls=":")

    # Grouped non-overlapping histogram with exact bin edge at lnB = 5.0
    bins_h = np.arange(-4.0, 86.0, 3.0)
    ax2.hist(
        [null_lnbs, weak_lnbs, strong_lnbs],
        bins=bins_h,
        color=["#4daf4a", "#ff7f00", "#377eb8"],
        alpha=0.88,
        edgecolor="#222222",
        linewidth=0.6,
        rwidth=0.92,
        label=[
            f"24 Blind Nulls (0/24 >= 5, max={max(null_lnbs):+.2f})",
            f"4 Weaker/Cloudy Inj. ({sum(v >= 5 for v in weak_lnbs)}/4 >= 5)",
            f"12 Strong Inj. ({sum(v >= 5 for v in strong_lnbs)}/12 >= 5)",
        ],
    )
    ax2.axvline(5.0, color="#e41a1c", ls="--", lw=1.5, label="Pre-registered gate (lnB = 5.0)")
    ax2.set_xlabel("Bayes Factor lnB (Full Atmo vs TLSE+GP Null)")
    ax2.set_ylabel("Trial Count")
    ax2.set_title(
        "Blind Spectral Audit (40 Trials: 24 Null, 12 Strong, 4 Weak)\n"
        "Cross-Target LC Audit (No TOI-700 d LC Inj.): 0/70 Nulls, 35/52 (67.3%) Grid",
        fontsize=9.5,
    )
    ax2.legend(loc="upper right", fontsize=7.8, frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.25, ls=":")

    fig.tight_layout(pad=1.2)
    fig.savefig(FIG_DIR / "fig4_toi700d_and_blind_audit.png", dpi=180)
    plt.close(fig)

    fig_data["fig4_toi700d"] = {
        "wave_um": w7.tolist(), "depth_ppm": y7.tolist(), "err_ppm": e7.tolist(),
        "pa_lnB_v3_ch4fixed": t700_v3_lnb, "pa_lnB_v2_ch4gap": t700_v2_lnb,
        "spectral_blind_null_lnBs": null_lnbs,
        "spectral_blind_strong_lnBs": strong_lnbs,
        "spectral_blind_weak_lnBs": weak_lnbs,
    }

    (FIG_DIR / "figure_data.json").write_text(json.dumps(fig_data, indent=2) + "\n", encoding="utf-8")
    print("Generated all 4 figures and figures/figure_data.json successfully.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
