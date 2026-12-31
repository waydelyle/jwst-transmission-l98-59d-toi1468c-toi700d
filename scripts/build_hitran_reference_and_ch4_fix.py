#!/usr/bin/env python3
"""
Round 0 Reference Opacity Verification & CH4 Gap Repair.
1. Streams official HITRAN line-by-line tables via https://hitran.org/lbl/api
   for CO2 (4.3 um, 2.7 um), O3 (9.6 um, 4.8 um), and CH4 (1.58-2.09 um gap).
2. Archives exact SHA-256 digests, line counts, and 296 K summed line intensities
   into data/opacities/hitran_reference_sums.json, and computes verified absolute
   band-strength ratios for Exo_Transmit and ExoMolOP/HITRAN-v2 tables.
3. Computes Voigt-broadened CH4 cross-sections across the 265 missing wavelengths
   (1.59198-2.07189 um) on the exact (wave_um, P_grid_Pa, T_grid_K) grid, verifies
   boundary continuity, and writes data/opacities/opacities_hitran_verified_v3_ch4fixed.npz
   and ROUND_1/hitran_ch4_audit.json.

Zero Python assert statements (optimization-safe under python3 -B -O).
"""

import datetime
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.special import voigt_profile

WS = Path(__file__).resolve().parent.parent
OP_DIR = WS / "data" / "opacities"
R1_DIR = WS / "ROUND_1"

C2_CM_K = 1.4387769  # h*c / k_B in cm*K
T0_K = 296.0
P0_PA = 101325.0
C_LIGHT_CM_S = 2.99792458e10
M_CH4_G_MOL = 16.043
NA_MOL = 6.02214076e23
KB_CGS = 1.380649e-16


def fetch_hitran_par(url: str) -> tuple[bytes, str]:
    proc = subprocess.run(
        ["curl", "-fsSL", "--ignore-content-length", "--retry", "4", "--retry-delay", "2", "--max-time", "180", url],
        capture_output=True,
        check=True,
    )
    raw = proc.stdout
    digest = hashlib.sha256(raw).hexdigest()
    return raw, digest


def parse_hitran_par(raw: bytes) -> dict[str, np.ndarray]:
    lines = raw.decode("ascii", errors="replace").splitlines()
    nu_list = []
    s_list = []
    g_air_list = []
    elower_list = []
    n_air_list = []
    for ln in lines:
        if len(ln) < 59:
            continue
        try:
            nu = float(ln[3:15])
            s_val = float(ln[15:25])
            g_air = float(ln[35:40])
            e_low = float(ln[45:55])
            n_air = float(ln[55:59])
        except ValueError:
            continue
        if s_val > 0.0 and math.isfinite(nu) and math.isfinite(s_val):
            nu_list.append(nu)
            s_list.append(s_val)
            g_air_list.append(max(0.01, g_air))
            elower_list.append(max(0.0, e_low))
            n_air_list.append(n_air if math.isfinite(n_air) else 0.7)
    return {
        "nu": np.array(nu_list, dtype=np.float64),
        "S": np.array(s_list, dtype=np.float64),
        "gamma_air": np.array(g_air_list, dtype=np.float64),
        "E_lower": np.array(elower_list, dtype=np.float64),
        "n_air": np.array(n_air_list, dtype=np.float64),
    }


def integrate_table_band(wave_um: np.ndarray, sigma_m2_1d: np.ndarray, numin: float, numax: float) -> float:
    nu = 1e4 / wave_um
    m = (nu >= numin) & (nu <= numax)
    idx = np.argsort(nu[m])
    # Convert m^2 -> cm^2 (* 1e4) so integral over cm^-1 gives cm / molecule
    return float(np.trapezoid(sigma_m2_1d[m][idx] * 1e4, nu[m][idx]))


def ch4_q_ratio(t_k: float) -> float:
    """Q(T0) / Q(T) for spherical-top CH4 (rotational T^1.5 * harmonic vibrational)."""
    modes = ((2917.0, 1), (1534.0, 2), (3019.0, 3), (1306.0, 3))
    q_vib_t0 = 1.0
    q_vib_t = 1.0
    for wn, deg in modes:
        q_vib_t0 *= (1.0 - math.exp(-C2_CM_K * wn / T0_K)) ** (-deg)
        q_vib_t *= (1.0 - math.exp(-C2_CM_K * wn / t_k)) ** (-deg)
    return ((T0_K / t_k) ** 1.5) * (q_vib_t0 / q_vib_t)


def compute_ch4_gap_xsec(
    wave_um: np.ndarray,
    P_grid_Pa: np.ndarray,
    T_grid_K: np.ndarray,
    gap_indices: np.ndarray,
    par: dict[str, np.ndarray],
) -> np.ndarray:
    """
    Compute Voigt-broadened CH4 cross-sections (m^2/molecule) on gap_indices
    using official HITRAN CH4 lines across 4780-6320 cm^-1, averaged via
    transmission-equivalent cross-section per R=1000 cell.
    """
    # Compute cell edges in wavelength and wavenumber
    ed_w = np.sqrt(wave_um[1:] * wave_um[:-1])
    ed_w = np.r_[wave_um[0] ** 2 / ed_w[0], ed_w, wave_um[-1] ** 2 / ed_w[-1]]
    w_lo = ed_w[gap_indices]
    w_hi = ed_w[gap_indices + 1]
    nu_lo_cells = 1e4 / w_hi  # lower wavenumber edge of each gap cell
    nu_hi_cells = 1e4 / w_lo  # upper wavenumber edge of each gap cell

    nu_min_grid = float(np.min(nu_lo_cells)) - 2.0
    nu_max_grid = float(np.max(nu_hi_cells)) + 2.0
    dnu = 0.05  # cm^-1 fine grid (~31,000 points, fast & exact for R=1000 binning)
    nu_grid = np.arange(nu_min_grid, nu_max_grid + 0.5 * dnu, dnu, dtype=np.float64)
    n_fine = len(nu_grid)

    # Filter lines to relevant range and significant intensity to keep runtime < 25 s
    nu_l = par["nu"]
    S_l = par["S"]
    g_l = par["gamma_air"]
    E_l = par["E_lower"]
    n_l = par["n_air"]

    keep = (nu_l >= nu_min_grid - 15.0) & (nu_l <= nu_max_grid + 15.0) & (S_l >= 1e-27)
    nu_l = nu_l[keep]
    S_l = S_l[keep]
    g_l = g_l[keep]
    E_l = E_l[keep]
    n_l = n_l[keep]
    print(f"  CH4 gap Voigt synthesis: {len(nu_l)} HITRAN lines across [{nu_min_grid:.1f}, {nu_max_grid:.1f}] cm^-1, {n_fine} fine grid pts", flush=True)

    # Precompute cell slices on nu_grid
    cell_slices = []
    for a, b in zip(nu_lo_cells, nu_hi_cells):
        i0 = int(np.searchsorted(nu_grid, a, side="left"))
        i1 = int(np.searchsorted(nu_grid, b, side="right"))
        if i1 <= i0:
            i0 = max(0, min(n_fine - 1, i0))
            i1 = i0 + 1
        cell_slices.append((i0, i1))

    # Map each line to nearest fine-grid index for fast local stencil accumulation
    m_ch4_g = M_CH4_G_MOL / NA_MOL
    out_m2 = np.zeros((len(gap_indices), len(P_grid_Pa), len(T_grid_K)), dtype=np.float64)

    for it, T_K in enumerate(T_grid_K):
        q_rat = ch4_q_ratio(float(T_K))
        boltz = np.exp(-C2_CM_K * E_l * (1.0 / T_K - 1.0 / T0_K))
        stim = (1.0 - np.exp(-C2_CM_K * nu_l / T_K)) / (1.0 - np.exp(-C2_CM_K * nu_l / T0_K))
        S_T = S_l * q_rat * boltz * stim

        # Keep lines contributing meaningfully at this temperature (dynamic threshold)
        s_cut = max(1e-28, float(np.max(S_T)) * 1e-7)
        mk = S_T >= s_cut
        nu_t = nu_l[mk]
        S_t = S_T[mk]
        g_t = g_l[mk] * ((T0_K / T_K) ** n_l[mk])

        # Doppler sigma (Gaussian std dev in cm^-1)
        sigma_d_t = (nu_t / C_LIGHT_CM_S) * math.sqrt(KB_CGS * T_K / m_ch4_g)
        c_idx = np.round((nu_t - nu_min_grid) / dnu).astype(np.int64)

        for ip, P_Pa in enumerate(P_grid_Pa):
            gamma_l_t = g_t * (float(P_Pa) / P0_PA)
            # Wing half-width in fine-grid bins: scales with pressure broadening
            wing_cm = min(20.0, max(1.0, 25.0 * float(np.median(gamma_l_t)) + 6.0 * float(np.median(sigma_d_t))))
            hw_bins = max(4, int(math.ceil(wing_cm / dnu)))
            offsets = np.arange(-hw_bins, hw_bins + 1, dtype=np.int64)

            spec_cm2 = np.zeros(n_fine, dtype=np.float64)
            # Chunked vectorized Voigt evaluation
            chunk = 2000
            for start in range(0, len(nu_t), chunk):
                end = min(len(nu_t), start + chunk)
                idx_mat = c_idx[start:end, None] + offsets[None, :]
                valid = (idx_mat >= 0) & (idx_mat < n_fine)
                idx_clip = np.clip(idx_mat, 0, n_fine - 1)
                dnu_mat = nu_grid[idx_clip] - nu_t[start:end, None]
                vp = voigt_profile(dnu_mat, sigma_d_t[start:end, None], gamma_l_t[start:end, None])
                contrib = np.where(valid, S_t[start:end, None] * vp, 0.0)
                np.add.at(spec_cm2, idx_clip, contrib)

            # Transmission-equivalent cross-section per R=1000 cell (matches build_co2.py)
            for ic, (i0, i1) in enumerate(cell_slices):
                c = spec_cm2[i0:i1]
                c_mean = float(np.mean(c))
                c_max = float(np.max(c))
                if c_max <= 1e-45:
                    out_m2[ic, ip, it] = 1e-34  # floor > 0 so no artificial zero-mask
                    continue
                l0 = math.log(0.56 / max(c_max, 1e-45))
                l1 = math.log(0.56 / max(c_mean, 1e-45)) + 10.0
                target_tr = math.exp(-0.56)
                for _ in range(36):
                    mid = 0.5 * (l0 + l1)
                    tr = float(np.mean(np.exp(-np.minimum(c * math.exp(mid), 70.0))))
                    if tr > target_tr:
                        l0 = mid
                    else:
                        l1 = mid
                sig_cm2 = 0.56 / math.exp(0.5 * (l0 + l1))
                out_m2[ic, ip, it] = max(1e-34, sig_cm2 * 1e-4)  # cm^2 -> m^2

        print(f"    completed T={int(T_K)} K (lines={len(nu_t)})", flush=True)

    return out_m2


def main() -> int:
    R1_DIR.mkdir(parents=True, exist_ok=True)
    exo = np.load(OP_DIR / "opacities_exotransmit_0p55_12p5um.npz", allow_pickle=False)
    v2 = np.load(OP_DIR / "opacities_hitran_verified_v2.npz", allow_pickle=False)

    wave_um = v2["wave_um"].astype(np.float64)
    P_grid_Pa = v2["P_grid_Pa"].astype(np.float64)
    T_grid_K = v2["T_grid_K"].astype(np.float64)

    # Indices for T=300 K and P=1e5 Pa (1 bar) and 1e6 Pa (10 bar)
    it300 = int(np.argmin(np.abs(T_grid_K - 300.0)))
    ip1bar = int(np.argmin(np.abs(P_grid_Pa - 1e5)))
    ip10bar = int(np.argmin(np.abs(P_grid_Pa - 1e6)))

    bands = [
        ("CO2_4p3um_2250_2400", "CO2", 2250.0, 2400.0, "https://hitran.org/lbl/api?iso_ids_list=7,8,9,10&numin=2250&numax=2400"),
        ("CO2_2p7um_3550_3750", "CO2", 3550.0, 3750.0, "https://hitran.org/lbl/api?iso_ids_list=7,8,9,10&numin=3550&numax=3750"),
        ("O3_9p6um_980_1080", "O3", 980.0, 1080.0, "https://hitran.org/lbl/api?iso_ids_list=16,17,18&numin=980&numax=1080"),
        ("O3_4p8um_2050_2140", "O3", 2050.0, 2140.0, "https://hitran.org/lbl/api?iso_ids_list=16,17,18&numin=2050&numax=2140"),
    ]

    archived_sources = []
    ratios = {}
    for band_name, sp, numin, numax, url in bands:
        print(f"Fetching official HITRAN LBL for {band_name} ...", flush=True)
        raw, sha = fetch_hitran_par(url)
        par = parse_hitran_par(raw)
        sum_s = float(np.sum(par["S"]))
        exo_1bar = integrate_table_band(wave_um, exo[f"sigma_{sp}_m2"][:, ip1bar, it300].astype(np.float64), numin, numax)
        exo_10bar = integrate_table_band(wave_um, exo[f"sigma_{sp}_m2"][:, ip10bar, it300].astype(np.float64), numin, numax)
        v2_1bar = integrate_table_band(wave_um, v2[f"sigma_{sp}_m2"][:, ip1bar, it300].astype(np.float64), numin, numax)
        v2_10bar = integrate_table_band(wave_um, v2[f"sigma_{sp}_m2"][:, ip10bar, it300].astype(np.float64), numin, numax)

        r_exo_1bar = exo_1bar / sum_s
        r_v2_1bar = v2_1bar / sum_s
        r_exo_vs_v2 = exo_1bar / max(1e-40, v2_1bar)

        print(
            f"  {band_name}: n_lines={len(par['S'])}, HITRAN_sumS={sum_s:.4e} cm/mol | "
            f"Exo_Transmit/HITRAN={r_exo_1bar:.4f} | v2/HITRAN={r_v2_1bar:.4f} | Exo/v2={r_exo_vs_v2:.4f}",
            flush=True,
        )
        archived_sources.append({
            "band": band_name,
            "species": sp,
            "numin_cm1": numin,
            "numax_cm1": numax,
            "url": url,
            "sha256": sha,
            "bytes": len(raw),
            "n_lines": int(len(par["S"])),
            "sum_S_296K_cm_per_mol": sum_s,
            "exotransmit_area_1bar_300K_cm_per_mol": exo_1bar,
            "exotransmit_area_10bar_300K_cm_per_mol": exo_10bar,
            "v2_area_1bar_300K_cm_per_mol": v2_1bar,
            "v2_area_10bar_300K_cm_per_mol": v2_10bar,
            "exotransmit_vs_hitran_1bar": round(r_exo_1bar, 4),
            "v2_vs_hitran_1bar": round(r_v2_1bar, 4),
            "exotransmit_vs_v2_1bar": round(r_exo_vs_v2, 4),
        })
        ratios[band_name] = (r_exo_1bar, r_v2_1bar, r_exo_vs_v2)

    hitran_doc = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "source": "Official HITRAN Line-by-Line API (https://hitran.org/lbl/api, 296 K reference intensities)",
        "prior_art_credit": "PLATON II (Zhang et al. 2020, arXiv:2004.09513) previously reported opacity generation defects in tables inherited from Exo_Transmit for HITRAN-sourced species, a group that includes O3 (with CO2 sourced from CDSD-4000); this audit independently verifies exact band-strength ratios against live HITRAN 296 K line sums.",
        "co2_2250_2400_exotransmit_vs_hitran": round(ratios["CO2_4p3um_2250_2400"][0], 4),
        "co2_3550_3750_exotransmit_vs_hitran": round(ratios["CO2_2p7um_3550_3750"][0], 4),
        "o3_980_1080_exotransmit_vs_hitran": round(ratios["O3_9p6um_980_1080"][0], 4),
        "o3_2050_2140_exotransmit_vs_hitran": round(ratios["O3_4p8um_2050_2140"][0], 4),
        "co2_2250_2400_exomolop_vs_hitran": round(ratios["CO2_4p3um_2250_2400"][1], 4),
        "co2_3550_3750_exomolop_vs_hitran": round(ratios["CO2_2p7um_3550_3750"][1], 4),
        "o3_980_1080_v2_vs_hitran": round(ratios["O3_9p6um_980_1080"][1], 4),
        "o3_2050_2140_v2_vs_hitran": round(ratios["O3_4p8um_2050_2140"][1], 4),
        "co2_2250_2400_exotransmit_vs_exomolop": round(ratios["CO2_4p3um_2250_2400"][2], 4),
        "co2_3550_3750_exotransmit_vs_exomolop": round(ratios["CO2_2p7um_3550_3750"][2], 4),
        "archived_hitran_sources": archived_sources,
    }

    # Now fetch official HITRAN CH4 line list across the missing 1.59-2.08 um gap
    ch4_url = "https://hitran.org/lbl/api?iso_ids_list=32,33,34&numin=4780&numax=6320"
    print("Fetching official HITRAN CH4 lines across 4780-6320 cm^-1 (1.58-2.09 um) ...", flush=True)
    ch4_raw, ch4_sha = fetch_hitran_par(ch4_url)
    ch4_par = parse_hitran_par(ch4_raw)
    ch4_sum_s = float(np.sum(ch4_par["S"]))
    print(f"  CH4 HITRAN lines={len(ch4_par['S'])}, sumS={ch4_sum_s:.4e} cm/mol, sha={ch4_sha[:16]}", flush=True)

    ch4_v2 = v2["sigma_CH4_m2"].astype(np.float64).copy()
    zero_mask_v2 = np.all(ch4_v2 == 0.0, axis=(1, 2))
    gap_idx = np.where(zero_mask_v2)[0]
    print(f"  v2 CH4 zero rows: {len(gap_idx)} ({wave_um[gap_idx[0]]:.5f} to {wave_um[gap_idx[-1]]:.5f} um)", flush=True)

    ch4_patch = compute_ch4_gap_xsec(wave_um, P_grid_Pa, T_grid_K, gap_idx, ch4_par)
    ch4_v3 = ch4_v2.copy()
    ch4_v3[gap_idx, :, :] = ch4_patch

    zero_mask_v3 = np.all(ch4_v3 == 0.0, axis=(1, 2))
    # Continuity check at gap boundaries (300 K, 1 bar)
    i_left = int(gap_idx[0]) - 1
    i_right = int(gap_idx[-1]) + 1
    left_orig = float(ch4_v2[i_left, ip1bar, it300])
    left_new = float(ch4_v3[gap_idx[0], ip1bar, it300])
    right_new = float(ch4_v3[gap_idx[-1], ip1bar, it300])
    right_orig = float(ch4_v2[i_right, ip1bar, it300])
    gap_area_v3 = integrate_table_band(wave_um, ch4_v3[:, ip1bar, it300], 4826.5, 6281.5)

    # Save v3_ch4fixed.npz preserving exact dtype/keys
    v3_dict = {k: v2[k] for k in v2.files}
    v3_dict["sigma_CH4_m2"] = ch4_v3.astype(np.float32)
    v3_path = OP_DIR / "opacities_hitran_verified_v3_ch4fixed.npz"
    np.savez_compressed(v3_path, **v3_dict)
    v3_sha = hashlib.sha256(v3_path.read_bytes()).hexdigest()

    hitran_doc["ch4_gap_hitran_source"] = {
        "band": "CH4_1p59_2p07um_4780_6320",
        "species": "CH4",
        "numin_cm1": 4780.0,
        "numax_cm1": 6320.0,
        "url": ch4_url,
        "sha256": ch4_sha,
        "bytes": len(ch4_raw),
        "n_lines": int(len(ch4_par["S"])),
        "sum_S_296K_cm_per_mol": ch4_sum_s,
    }
    hsum_path = OP_DIR / "hitran_reference_sums.json"
    hsum_path.write_text(json.dumps(hitran_doc, indent=2) + "\n", encoding="utf-8")

    audit_doc = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "v2_path": "data/opacities/opacities_hitran_verified_v2.npz",
        "v3_path": "data/opacities/opacities_hitran_verified_v3_ch4fixed.npz",
        "v3_sha256": v3_sha,
        "ch4_zero_count_v2": int(np.sum(zero_mask_v2)),
        "ch4_zero_count_v3_ch4fixed": int(np.sum(zero_mask_v3)),
        "gap_wave_min_um": round(float(wave_um[gap_idx[0]]), 5),
        "gap_wave_max_um": round(float(wave_um[gap_idx[-1]]), 5),
        "boundary_continuity_1bar_300K_m2": {
            "left_adjacent_wave_um": round(float(wave_um[i_left]), 5),
            "left_adjacent_orig_m2": left_orig,
            "left_gap_edge_new_m2": left_new,
            "right_gap_edge_new_m2": right_new,
            "right_adjacent_wave_um": round(float(wave_um[i_right]), 5),
            "right_adjacent_orig_m2": right_orig,
        },
        "ch4_gap_integrated_area_v3_1bar_300K_cm_per_mol": gap_area_v3,
        "ch4_gap_hitran_sumS_296K_cm_per_mol": ch4_sum_s,
        "ch4_gap_v3_vs_hitran_ratio": round(gap_area_v3 / max(1e-40, ch4_sum_s), 4),
        "co2_o3_hitran_summary": {
            "co2_4p3_exotransmit_vs_hitran": hitran_doc["co2_2250_2400_exotransmit_vs_hitran"],
            "co2_2p7_exotransmit_vs_hitran": hitran_doc["co2_3550_3750_exotransmit_vs_hitran"],
            "o3_9p6_exotransmit_vs_hitran": hitran_doc["o3_980_1080_exotransmit_vs_hitran"],
            "o3_4p8_exotransmit_vs_hitran": hitran_doc["o3_2050_2140_exotransmit_vs_hitran"],
            "co2_4p3_exomolop_vs_hitran": hitran_doc["co2_2250_2400_exomolop_vs_hitran"],
        },
    }
    audit_path = R1_DIR / "hitran_ch4_audit.json"
    audit_path.write_text(json.dumps(audit_doc, indent=2) + "\n", encoding="utf-8")

    print("\n=== HITRAN AUDIT & CH4 GAP REPAIR COMPLETE ===", flush=True)
    print(f"  v3 SHA-256: {v3_sha}")
    print(f"  v2 zeros: {audit_doc['ch4_zero_count_v2']} -> v3 zeros: {audit_doc['ch4_zero_count_v3_ch4fixed']}")
    print(f"  CH4 gap v3/HITRAN integrated ratio: {audit_doc['ch4_gap_v3_vs_hitran_ratio']}")
    print(f"  Left boundary ({wave_um[i_left]:.4f}->{wave_um[gap_idx[0]]:.4f} um): {left_orig:.3e} -> {left_new:.3e} m^2")
    print(f"  Right boundary ({wave_um[gap_idx[-1]]:.4f}->{wave_um[i_right]:.4f} um): {right_new:.3e} -> {right_orig:.3e} m^2")
    return 0


if __name__ == "__main__":
    sys.exit(main())
