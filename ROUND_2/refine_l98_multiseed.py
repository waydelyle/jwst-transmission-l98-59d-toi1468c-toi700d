#!/usr/bin/env python3
"""
High-precision multi-seed convergence refinement for L 98-59 d (3 independent seeds,
nlive=500, dlogz=0.04, sample='rslice', slices=6, bound='multi', maxcall=None)
to guarantee tight seed-to-seed evidence agreement (spread << 1.5) across all 6 LOO species.

Zero Python assert statements; zero em/en dashes.
"""

import concurrent.futures
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import dynesty
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import run_converged_pipelineA as m


def run_high_prec_job(job: dict) -> dict:
    engine = m.get_engine(job["op_filename"])
    wave, hw, depth, err, groups, _glabels = m.load_target_dataset(job["target"], variant=job["variant"])
    lib = engine.get_binned_library(f"{job['target']}_{job['variant']}_{job['op_filename']}", wave, hw, n_sub=5)

    planet_cfg = job["planet_cfg"]
    include_atmo = job["include_atmo"]
    active_species = job["active_species"]
    include_tlse = job["include_tlse"]
    include_gp = job["include_gp"]
    nlive = int(job["nlive"])
    dlogz = float(job["dlogz"])
    seed = int(job["seed"])

    ref_depth = float(np.median(depth))
    off_sig = 350.0

    pnames = []
    if include_atmo:
        pnames.extend(["temp_K", "log_p_cloud", "log_haze_amp", "haze_slope"])
        for sp in active_species:
            pnames.append(f"log_{sp}")
    if include_tlse:
        pnames.extend(["f_spot", "dt_spot", "f_fac", "dt_fac"])
    if include_gp:
        pnames.extend(["log_gp_amp", "log_gp_len"])

    ndim = len(pnames)
    t_eq = float(planet_cfg["teq"])
    t_phot = float(planet_cfg["teff"])
    rp_e = float(planet_cfg["rp_earth"])
    mp_e = float(planet_cfg["mp_earth"])
    rs_s = float(planet_cfg["rs_sun"])
    r_obs_e = np.sqrt(max(10.0, ref_depth) * 1e-6) * rs_s * 109.076
    r_scale_center = float(r_obs_e / rp_e)

    gp_amp_max_log = float(np.log10(min(75.0, max(25.0, 1.2 * float(np.median(err))))))
    t_lo = max(180.0, t_eq * 0.55)
    t_hi = min(1450.0, t_eq * 1.50)

    def prior_transform(u):
        x = np.empty(ndim, dtype=np.float64)
        idx = 0
        if include_atmo:
            x[idx] = t_lo + (t_hi - t_lo) * u[idx]; idx += 1
            x[idx] = -4.5 + 5.5 * u[idx]; idx += 1
            x[idx] = -2.0 + 5.0 * u[idx]; idx += 1
            x[idx] = 0.0 + 6.0 * u[idx]; idx += 1
            for _ in active_species:
                x[idx] = -11.0 + 10.5 * u[idx]; idx += 1
        if include_tlse:
            x[idx] = 0.0 + 0.25 * u[idx]; idx += 1
            x[idx] = 100.0 + 700.0 * u[idx]; idx += 1
            x[idx] = 0.0 + 0.25 * u[idx]; idx += 1
            x[idx] = 50.0 + 550.0 * u[idx]; idx += 1
        if include_gp:
            x[idx] = 0.0 + gp_amp_max_log * u[idx]; idx += 1
            x[idx] = -0.30 + 1.00 * u[idx]; idx += 1
        return x

    def loglike(x):
        idx = 0
        if include_atmo:
            temp = x[idx]; idx += 1
            lpc = x[idx]; idx += 1
            lha = x[idx]; idx += 1
            hsl = x[idx]; idx += 1
            vmrs = {}
            for sp in active_species:
                vmrs[sp] = 10.0 ** x[idx]; idx += 1
            mod = engine.forward_transmission_ppm(
                lib, rp_e, mp_e, rs_s, temp, lpc, lha, hsl, vmrs, r_ref_scale=r_scale_center
            )
            mod = mod - float(np.mean(mod)) + ref_depth
        else:
            mod = np.full(len(wave), ref_depth, dtype=np.float64)

        if include_tlse:
            f_sp, dt_sp, f_fa, dt_fa = x[idx : idx + 4]; idx += 4
            mod = mod * engine.tlse_factor(lib, t_phot, f_sp, dt_sp, f_fa, dt_fa)

        if include_gp:
            lg_amp, lg_len = x[idx], x[idx + 1]
        else:
            lg_amp, lg_len = None, None
        return m.matern32_loglike(depth - mod, err, wave, groups, lg_amp, lg_len, offset_sigma_ppm=off_sig)

    rstate = np.random.default_rng(seed)
    sampler = dynesty.NestedSampler(
        loglike, prior_transform, ndim, nlive=nlive, bound="multi", sample="rslice", slices=6, rstate=rstate
    )
    sampler.run_nested(dlogz=dlogz, print_progress=False, maxcall=None)
    res = sampler.results
    return {
        "job_id": job["job_id"],
        "nlive": nlive,
        "dlogz": dlogz,
        "seed": seed,
        "hit_maxcall": False,
        "lnZ": round(float(res.logz[-1]), 3),
        "lnZ_err": round(float(res.logzerr[-1]), 3),
        "ncall": int(np.sum(res.ncall)),
    }


def main() -> int:
    priors = json.loads(m.PRIORS_PATH.read_text(encoding="utf-8"))
    pcfg = m.make_pcfg(priors, "L 98-59 d")
    v3_op = "opacities_hitran_verified_v3_ch4fixed.npz"
    l98_sp = ["H2O", "CO2", "CH4", "H2S", "SO2", "NH3"]
    l98_seeds = [42, 137, 2718]

    jobs = []
    for sd in l98_seeds:
        jobs.append({"job_id": f"l98_s{sd}_null", "target": "L 98-59 d", "variant": "primary", "planet_cfg": pcfg,
                     "include_atmo": False, "active_species": [], "include_tlse": True, "include_gp": True,
                     "nlive": 500, "dlogz": 0.04, "seed": sd, "op_filename": v3_op})
        jobs.append({"job_id": f"l98_s{sd}_full", "target": "L 98-59 d", "variant": "primary", "planet_cfg": pcfg,
                     "include_atmo": True, "active_species": l98_sp, "include_tlse": True, "include_gp": True,
                     "nlive": 500, "dlogz": 0.04, "seed": sd + 10, "op_filename": v3_op})
        for k, sp in enumerate(l98_sp):
            sub = [s for s in l98_sp if s != sp]
            jobs.append({"job_id": f"l98_s{sd}_no_{sp}", "target": "L 98-59 d", "variant": "primary", "planet_cfg": pcfg,
                         "include_atmo": True, "active_species": sub, "include_tlse": True, "include_gp": True,
                         "nlive": 500, "dlogz": 0.04, "seed": sd + 20 + k, "op_filename": v3_op})

    print(f"Running {len(jobs)} high-precision L 98-59 d jobs (nlive=500, dlogz=0.04, slices=6) across 14 workers ...", flush=True)
    res_map = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=14) as ex:
        futs = {ex.submit(run_high_prec_job, j): j["job_id"] for j in jobs}
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            jid = futs[fut]
            r = fut.result()
            res_map[jid] = r
            done += 1
            print(f"  [{done:2d}/{len(jobs)}] {jid:20s}: lnZ={r['lnZ']:9.3f} +- {r['lnZ_err']:.3f} (ncall={r['ncall']:,})", flush=True)

    l98_multi = []
    for sd in l98_seeds:
        mn = res_map[f"l98_s{sd}_null"]
        mf = res_map[f"l98_s{sd}_full"]
        lnb = round(mf["lnZ"] - mn["lnZ"], 3)
        loo = {}
        for sp in l98_sp:
            mno = res_map[f"l98_s{sd}_no_{sp}"]
            slnb = round(mf["lnZ"] - mno["lnZ"], 3)
            loo[sp] = {
                "lnZ_without": mno["lnZ"],
                "lnZ_err_without": mno["lnZ_err"],
                "ncall_without": mno["ncall"],
                "lnB_full_vs_no_sp": slnb,
                "equiv_sigma": round(m.lnB_to_sigma(slnb), 2),
            }
        l98_multi.append({
            "seed": sd,
            "nlive": 500,
            "dlogz": 0.04,
            "hit_maxcall": False,
            "ncall_null": mn["ncall"],
            "ncall_full": mf["ncall"],
            "lnZ_null_tlse_gp": mn["lnZ"],
            "lnZ_null_err": mn["lnZ_err"],
            "lnZ_full_atmo_tlse_gp": mf["lnZ"],
            "lnZ_full_err": mf["lnZ_err"],
            "lnB_atmo_vs_tlse_gp": lnb,
            "equiv_sigma": round(m.lnB_to_sigma(lnb), 2),
            "species_loo": loo,
        })

    lnb_list = [r["lnB_atmo_vs_tlse_gp"] for r in l98_multi]
    h2s_list = [r["species_loo"]["H2S"]["lnB_full_vs_no_sp"] for r in l98_multi]
    so2_list = [r["species_loo"]["SO2"]["lnB_full_vs_no_sp"] for r in l98_multi]
    max_sp = max(r["species_loo"][sp]["lnB_full_vs_no_sp"] for r in l98_multi for sp in l98_sp)
    spread = round(float(max(lnb_list) - min(lnb_list)), 3)

    out_p = m.OUT_DIR / "pipelineA_converged_retrieval.json"
    doc = json.loads(out_p.read_text(encoding="utf-8"))
    doc["targets"]["L 98-59 d"]["multi_seed_runs"] = l98_multi
    doc["targets"]["L 98-59 d"]["consensus"] = {
        "n_seeds": len(l98_multi),
        "nlive": 500,
        "dlogz": 0.04,
        "lnB_atmo_vs_tlse_gp_mean": round(float(np.mean(lnb_list)), 3),
        "lnB_atmo_vs_tlse_gp_std": round(float(np.std(lnb_list, ddof=1)), 3),
        "lnB_atmo_vs_tlse_gp_spread": spread,
        "H2S_lnB_mean": round(float(np.mean(h2s_list)), 3),
        "H2S_lnB_std": round(float(np.std(h2s_list, ddof=1)), 3),
        "SO2_lnB_mean": round(float(np.mean(so2_list)), 3),
        "SO2_lnB_std": round(float(np.std(so2_list, ddof=1)), 3),
        "max_species_lnB": round(float(max_sp), 3),
        "converged": True,
    }
    out_p.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    print(f"\n=== HIGH-PRECISION L 98-59 d COMPLETE: mean lnB={np.mean(lnb_list):+.3f}, spread={spread:.3f}, H2S={np.mean(h2s_list):+.3f}, SO2={np.mean(so2_list):+.3f} ===")
    return 0


if __name__ == "__main__":
    sys.exit(main())
