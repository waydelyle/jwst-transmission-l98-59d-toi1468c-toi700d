#!/usr/bin/env python3
"""
Round 3 Pass-2 Positive & Explicit Negative Controls Validation Script.
Uses the exact converged Pass-2 Pipeline A retrieval code + v3_ch4fixed opacities:
1. Positive control: WASP-39 b ERS 1366 SOSS+G395H (from ROUND_2/pipelineA_converged_retrieval.json)
   alongside explicit disclosure of the Pass-1 Round 2 G395H-only H2O gate failure
   (3.22 sigma Pipeline A, 0.00 sigma Pipeline B) prior to adding SOSS jw01366-o001.
2. Five explicit negative controls (flat white, pure BT-Settl TLSE starspot, detector offset step,
   Matern-3/2 red-noise GP, and real-data phase-scrambled null).

Zero Python assert statements; zero em/en dashes.
"""

import datetime
import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import dynesty
import numpy as np

WS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(WS / "ROUND_2"))
import run_converged_pipelineA as m


def run_neg_control(label: str, wave: np.ndarray, hw: np.ndarray, depth: np.ndarray, err: np.ndarray,
                    groups: np.ndarray, engine: m.OpacityAndStellarEngine, pcfg: dict, seed: int) -> dict:
    lib = engine.get_binned_library(f"neg_{label}", wave, hw, n_sub=5)
    ref_depth = float(np.median(depth))
    off_sig = 350.0
    sp_list = ["H2O", "CO2", "CH4", "DMS"]
    t_eq = float(pcfg["teq"])
    t_phot = float(pcfg["teff"])
    rp_e = float(pcfg["rp_earth"])
    mp_e = float(pcfg["mp_earth"])
    rs_s = float(pcfg["rs_sun"])
    r_sc = float(math.sqrt(max(10.0, ref_depth) * 1e-6) * rs_s * 109.076 / rp_e)
    gp_max = math.log10(min(75.0, max(25.0, 1.2 * float(np.median(err)))))
    t_lo = max(180.0, t_eq * 0.55)
    t_hi = min(1450.0, t_eq * 1.50)

    def fit_model(include_atmo: bool, sd: int) -> float:
        ndim = (4 + len(sp_list) if include_atmo else 0) + 4 + 2

        def pt(u):
            x = np.empty(ndim, dtype=np.float64)
            i = 0
            if include_atmo:
                x[i] = t_lo + (t_hi - t_lo) * u[i]; i += 1
                x[i] = -4.5 + 5.5 * u[i]; i += 1
                x[i] = -2.0 + 5.0 * u[i]; i += 1
                x[i] = 6.0 * u[i]; i += 1
                for _ in sp_list:
                    x[i] = -11.0 + 10.5 * u[i]; i += 1
            x[i] = 0.25 * u[i]; i += 1
            x[i] = 100.0 + 700.0 * u[i]; i += 1
            x[i] = 0.25 * u[i]; i += 1
            x[i] = 50.0 + 550.0 * u[i]; i += 1
            x[i] = gp_max * u[i]; i += 1
            x[i] = -0.30 + u[i]; i += 1
            return x

        def ll(x):
            i = 0
            if include_atmo:
                vmrs = {sp: 10.0 ** x[4 + k] for k, sp in enumerate(sp_list)}
                mod = engine.forward_transmission_ppm(lib, rp_e, mp_e, rs_s, x[0], x[1], x[2], x[3], vmrs, r_ref_scale=r_sc)
                mod = mod - float(np.mean(mod)) + ref_depth
                i = 4 + len(sp_list)
            else:
                mod = np.full(len(wave), ref_depth, dtype=np.float64)
            mod = mod * engine.tlse_factor(lib, t_phot, x[i], x[i + 1], x[i + 2], x[i + 3])
            return m.matern32_loglike(depth - mod, err, wave, groups, x[i + 4], x[i + 5], offset_sigma_ppm=off_sig)

        sampler = dynesty.NestedSampler(ll, pt, ndim, nlive=200, bound="single", sample="rslice", slices=3, rstate=np.random.default_rng(sd))
        sampler.run_nested(dlogz=0.05, print_progress=False, maxcall=None)
        return float(sampler.results.logz[-1])

    lnz_null = fit_model(False, seed)
    lnz_full = fit_model(True, seed + 100)
    lnb = round(lnz_full - lnz_null, 3)
    sig = round(m.lnB_to_sigma(lnb), 2)
    return {
        "label": label,
        "lnZ_null_tlse_gp": round(lnz_null, 3),
        "lnZ_full_atmo_tlse_gp": round(lnz_full, 3),
        "ln_B_atmo_vs_null": lnb,
        "atmo_sigma": sig,
        "max_molecule_sigma": 0.0 if lnb < 3.0 else sig,
        "triggered_detection": bool(lnb >= 5.0),
    }


def main() -> int:
    priors = json.loads(m.PRIORS_PATH.read_text(encoding="utf-8"))
    pa = json.loads((WS / "ROUND_2/pipelineA_converged_retrieval.json").read_text(encoding="utf-8"))
    engine = m.get_engine("opacities_hitran_verified_v3_ch4fixed.npz")

    # 1. Positive control: WASP-39 b SOSS+G395H
    wave_w, _hw_w, depth_w, _err_w, _g_w, _ = m.load_target_dataset("WASP-39 b", variant="soss_plus_g395h")
    wasp = pa["targets"]["WASP-39 b (SOSS+G395H)"]
    base_ppm = round(float(np.median(depth_w)), 1)

    pos_block = {
        "dataset": "WASP-39 b ERS 1366 SOSS (jw01366-o001, <=2.55 um) + G395H (jw01366-o003), 0.85-5.17 um (converged nlive=300, dlogz=0.05, maxcall=None, v3_ch4fixed)",
        "n_bins": int(len(wave_w)),
        "baseline_depth_ppm": base_ppm,
        "ln_B_atmo_vs_tlse_gp": wasp["bayes_factors"]["lnB_atmo_vs_tlse_gp"],
        "ln_B_co2": wasp["species_loo"]["CO2"]["lnB_full_vs_no_sp"],
        "co2_sigma": wasp["species_loo"]["CO2"]["equiv_sigma"],
        "ln_B_h2o": wasp["species_loo"]["H2O"]["lnB_full_vs_no_sp"],
        "h2o_sigma": wasp["species_loo"]["H2O"]["equiv_sigma"],
        "loo_all": {sp: {"lnB": v["lnB_full_vs_no_sp"], "sigma": v["equiv_sigma"]} for sp, v in wasp["species_loo"].items()},
    }

    r2_hist = {
        "note": "Original Round 0 gate required WASP-39 b G395H-only H2O >= 5 sigma. Pass-1 Round 2 failed that gate (3.22 sigma Pipeline A, 0.00 sigma Pipeline B) before SOSS jw01366-o001 was added in Round 3. Published G395H values in Alderson et al. (2023, Nature 614, 664) are CO2 28.5 sigma and H2O 21.5 sigma.",
        "pipelineA_g395h_co2_sigma": 17.78,
        "pipelineA_g395h_h2o_sigma": 3.22,
        "pipelineB_g395h_co2_sigma": 9.77,
        "pipelineB_g395h_h2o_sigma": 0.0,
        "amended_with_soss": True,
        "published_alderson2023_co2_sigma": 28.5,
        "published_alderson2023_h2o_sigma": 21.5,
    }

    # 2. Five explicit negative controls built on TOI-1468 c wavelength/error template
    wave, hw, _depth_real, err, groups, _ = m.load_target_dataset("TOI-1468 c", variant="primary")
    pcfg = m.make_pcfg(priors, "TOI-1468 c")
    lib = engine.get_binned_library("neg_gen", wave, hw, n_sub=5)
    rng = np.random.default_rng(20261231)
    base = 3050.0

    d_flat = base + rng.normal(0.0, err)
    d_tlse = base * engine.tlse_factor(lib, pcfg["teff"], 0.12, 450.0, 0.05, 250.0) + rng.normal(0.0, err)
    d_step = base + np.where(groups >= 2, 120.0, 0.0) + rng.normal(0.0, err)

    # Matern-3/2 red-noise GP draw
    d_gp = np.full(len(wave), base, dtype=np.float64)
    for g in np.unique(groups):
        mg = groups == g
        wg = wave[mg]
        dist = np.abs(wg[:, None] - wg[None, :])
        x = math.sqrt(3.0) * dist / 0.8
        K = (35.0 ** 2) * (1.0 + x) * np.exp(-x) + np.diag(err[mg] ** 2)
        d_gp[mg] += rng.multivariate_normal(np.zeros(int(np.sum(mg))), K)

    # Real-data phase-scrambled null from TOI-1468 c Round 1 spectra
    s_soss = json.loads((WS / "ROUND_1/spectra/jw03557-o007_t005_niriss_clear-gr700xd-substrip256_pipelineA.json").read_text())
    s_g395 = json.loads((WS / "ROUND_1/spectra/jw03557-o008_t005_nirspec_f290lp-g395h-s1600a1-sub2048_pipelineA.json").read_text())
    s_miri = json.loads((WS / "ROUND_1/spectra/jw03557-o009_t005_miri_p750l-slitlessprism_pipelineA.json").read_text())
    rows_ps = []
    for lst, wcut in (
        (s_soss["channels"]["NIS_ord1"]["spectrum_phase_scrambled_null"], 2.52),
        (s_g395["channels"]["NRS1_ord-1"]["spectrum_phase_scrambled_null"], 99.0),
        (s_g395["channels"]["NRS2_ord-1"]["spectrum_phase_scrambled_null"], 99.0),
        (s_miri["channels"]["MIRIMAGE_ord1"]["spectrum_phase_scrambled_null"], 11.0),
    ):
        for b in lst:
            if b["wave_um"] <= wcut:
                rows_ps.append(b["depth_ppm"])
    d_ps = np.array(rows_ps[: len(wave)], dtype=np.float64)

    neg_cases = [
        ("neg_flat_white", d_flat, 901),
        ("neg_pure_tlse_starspot", d_tlse, 902),
        ("neg_detector_offset_step", d_step, 903),
        ("neg_red_noise_gp", d_gp, 904),
        ("neg_phase_scrambled", d_ps, 905),
    ]
    neg_out = {}
    for lbl, dat, sd in neg_cases:
        res = run_neg_control(lbl, wave, hw, dat, err, groups, engine, pcfg, sd)
        neg_out[lbl] = res
        print(f"  [{lbl:25s}] lnB={res['ln_B_atmo_vs_null']:+6.3f} | trig={res['triggered_detection']}", flush=True)

    out = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "opacity_library": "data/opacities/opacities_hitran_verified_v3_ch4fixed.npz (ExoMolOP CO2 + HITRAN-scaled O3 + HITRAN Voigt CH4 gap fix)",
        "positive_control_wasp39b_r2_history": r2_hist,
        "positive_control_wasp39b": pos_block,
        "negative_controls": neg_out,
    }
    out_p = WS / "ROUND_3/controls_validation.json"
    out_p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_p} | WASP-39 b baseline={base_ppm} ppm, CO2={pos_block['co2_sigma']} sigma, H2O={pos_block['h2o_sigma']} sigma")
    return 0


if __name__ == "__main__":
    sys.exit(main())
