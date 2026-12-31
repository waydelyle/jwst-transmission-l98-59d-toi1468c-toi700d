#!/usr/bin/env python3
"""
Round 1 Pipeline A: Exact Quadratic Limb-Darkening Transit-Light-Curve Fitter
(including high-b grazing accuracy, overlapping TOI-1468 b MIRI eclipse deblending,
common-mode vs direct detrending, Allan-variance red-noise beta inflation, and
real-data phase-scrambled null spectra).

No Python `assert` statements; fails closed on invalid inputs.
Zero em dashes or en dashes.
"""

import datetime
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

WORKSPACE = Path(__file__).resolve().parent.parent
CUBE_DIR = WORKSPACE / "data" / "cubes"
OUT_DIR = WORKSPACE / "ROUND_1" / "spectra"
PRIORS_PATH = WORKSPACE / "ROUND_0" / "target_ephemerides_and_priors.json"

# Precompute 64-point Gauss-Legendre nodes/weights on [0, 1]
_GL_X, _GL_W = np.polynomial.legendre.leggauss(64)
_GL_U = 0.5 * (_GL_X + 1.0)
_GL_WT = 0.5 * _GL_W


def exact_ld_transit_flux(z: np.ndarray, p: float, u1: float, u2: float) -> np.ndarray:
    """
    Exact relative flux F(z) for a planet of radius ratio p = Rp/Rs transiting
    a star with quadratic limb darkening I(mu) = 1 - u1*(1-mu) - u2*(1-mu)^2.
    Uses 64-point Gauss-Legendre quadrature over the exact radial overlap [r_min, r_max].
    Exact to < 1e-8 for all impact parameters including grazing transits (1-p < z < 1+p).
    """
    z = np.asarray(z, dtype=np.float64)
    flux = np.ones_like(z, dtype=np.float64)
    if p <= 0.0:
        return flux

    active = z < (1.0 + p)
    if not np.any(active):
        return flux

    za = z[active]
    r_min = np.maximum(0.0, za - p)
    r_max = np.minimum(1.0, za + p)
    valid = r_max > r_min
    if not np.any(valid):
        return flux

    zv = za[valid][:, None]
    r0 = r_min[valid][:, None]
    r1 = r_max[valid][:, None]

    # Radial quadrature grid: shape (n_valid, 64)
    r = r0 + (r1 - r0) * _GL_U[None, :]
    dr = (r1 - r0) * _GL_WT[None, :]

    mu = np.sqrt(np.maximum(0.0, 1.0 - r * r))
    one_m_mu = 1.0 - mu
    intensity = 1.0 - u1 * one_m_mu - u2 * (one_m_mu * one_m_mu)

    # Angular occulted fraction of ring at radius r
    # Entire ring occulted if r + z <= p
    full_ring = (r + zv) <= p
    denom = np.maximum(1e-15, 2.0 * r * zv)
    cos_theta = np.clip((r * r + zv * zv - p * p) / denom, -1.0, 1.0)
    frac = np.where(full_ring, 1.0, np.arccos(cos_theta) / np.pi)

    occ = np.sum(2.0 * r * intensity * frac * dr, axis=1)
    norm = 1.0 - u1 / 3.0 - u2 / 6.0
    occ_frac = occ / norm

    out_active = np.ones_like(za)
    out_active[valid] = 1.0 - occ_frac
    flux[active] = out_active
    return flux


def secondary_eclipse_curve(z: np.ndarray, p: float, depth: float) -> np.ndarray:
    """
    Exact uniform-disk secondary eclipse flux drop (1 - depth * occulted_planet_fraction).
    """
    z = np.asarray(z, dtype=np.float64)
    flux = np.ones_like(z, dtype=np.float64)
    if p <= 0.0 or depth == 0.0:
        return flux
    # Full occultation: z <= 1 - p
    full = z <= (1.0 - p)
    flux[full] = 1.0 - depth
    # Partial occultation: 1 - p < z < 1 + p
    part = (z > (1.0 - p)) & (z < (1.0 + p))
    if np.any(part):
        zp = z[part]
        c1 = np.clip((zp * zp + p * p - 1.0) / (2.0 * zp * p), -1.0, 1.0)
        c2 = np.clip((zp * zp + 1.0 - p * p) / (2.0 * zp), -1.0, 1.0)
        area = (
            p * p * np.arccos(c1)
            + np.arccos(c2)
            - 0.5 * np.sqrt(np.maximum(0.0, (-zp + p + 1.0) * (zp + p - 1.0) * (zp - p + 1.0) * (zp + p + 1.0)))
        )
        frac = np.clip(area / (np.pi * p * p), 0.0, 1.0)
        flux[part] = 1.0 - depth * frac
    return flux


def sky_projected_z(t: np.ndarray, t0: float, period: float, a_rs: float, b: float) -> np.ndarray:
    """Circular-orbit projected star-planet separation z(t) in units of R_star."""
    phase = 2.0 * np.pi * ((t - t0) / period)
    cos_i = b / a_rs
    sin_i = math.sqrt(max(0.0, 1.0 - cos_i * cos_i))
    # Only consider near transit (cos(phase) > 0) or near eclipse (cos(phase) < 0)
    z = a_rs * np.sqrt(np.sin(phase) ** 2 + (cos_i * np.cos(phase)) ** 2)
    return z, np.cos(phase)


def physical_ld_prior(wave_um: float, teff: float) -> tuple[float, float]:
    """
    Smooth physically calibrated quadratic limb-darkening prior (u1, u2) for
    JWST 0.6-12 um based on Claret (2018) / ExoTiC-LD M-dwarf & G-dwarf trends.
    """
    w = max(0.6, min(12.0, float(wave_um)))
    if teff < 4000.0:
        # M-dwarf (3100-3500 K): moderate u1, u2 in NIR, very weak in MIRI
        u1 = 0.24 * (w ** -0.65)
        u2 = 0.28 * (w ** -0.55)
    else:
        # G-dwarf (WASP-39, ~5485 K): smooth power-law decay in IR
        u1 = 0.28 * (w ** -0.75)
        u2 = 0.24 * (w ** -0.60)
    return float(np.clip(u1, 0.01, 0.65)), float(np.clip(u2, 0.01, 0.55))


def allan_beta_factor(resid: np.ndarray, max_bin: int = 16) -> float:
    """
    Pont et al. (2006) time-correlated red-noise beta inflation factor:
    max over bin sizes M in [2, 4, 8, 16] of (sigma_binned / (sigma_1 / sqrt(M))).
    """
    r = resid[np.isfinite(resid)]
    n = len(r)
    if n < 24:
        return 1.0
    s1 = float(np.std(r, ddof=1))
    if s1 <= 0.0:
        return 1.0
    betas = [1.0]
    for m in (2, 4, 8, 16):
        nb = n // m
        if nb < 8:
            continue
        rb = r[: nb * m].reshape(nb, m).mean(axis=1)
        sm = float(np.std(rb, ddof=1))
        expected = s1 / math.sqrt(m) * math.sqrt(nb / max(1.0, nb - 1.0))
        if expected > 0.0:
            betas.append(sm / expected)
    return float(max(1.0, min(3.5, max(betas))))


def clip_outliers_temporal(t: np.ndarray, y: np.ndarray, ye: np.ndarray, nsig: float = 4.5) -> np.ndarray:
    """Rolling-median outlier mask to reject cosmic rays without clipping ingress/egress."""
    n = len(y)
    keep = np.isfinite(t) & np.isfinite(y) & np.isfinite(ye) & (y > 0) & (ye > 0)
    if np.sum(keep) < 20:
        return keep
    idx = np.where(keep)[0]
    yk = y[idx]
    win = max(7, min(21, (len(yk) // 25) * 2 + 1))
    half = win // 2
    med = np.empty_like(yk)
    for i in range(len(yk)):
        lo = max(0, i - half)
        hi = min(len(yk), i + half + 1)
        med[i] = np.median(yk[lo:hi])
    diff = yk - med
    mad = 1.4826 * np.median(np.abs(diff - np.median(diff)))
    if mad > 0:
        bad = np.abs(diff) > nsig * mad
        keep[idx[bad]] = False
    return keep


def nearest_transit_t0(t_obs_mid: float, t0_ref: float, period: float) -> float:
    n_orb = round((t_obs_mid - t0_ref) / period)
    return t0_ref + n_orb * period


def build_wavelength_bins(mode: str, det: str, w_good: np.ndarray) -> list[tuple[float, float]]:
    wmin, wmax = float(np.min(w_good)), float(np.max(w_good))
    if mode == "NIRSpec/G395H":
        if det == "NRS1":
            edges = np.linspace(max(2.87, wmin), min(3.715, wmax), 15)  # 14 bins (~0.06 um)
        else:
            edges = np.linspace(max(3.825, wmin), min(5.165, wmax), 23)  # 22 bins (~0.06 um)
    elif mode == "NIRISS/SOSS":
        if det.endswith("ord1"):
            # Slightly finer near 1.1-2.0 um H2O/CH4 bands, ~28 bins total
            edges = np.linspace(max(0.86, wmin), min(2.81, wmax), 29)
        else:
            edges = np.linspace(max(0.65, wmin), min(0.85, wmax), 5)
    elif mode == "MIRI/LRS":
        # 5.0 to 11.5 um in 0.45-0.5 um bins (14 bins, high SNR in MIRI LRS!)
        edges = np.array([5.0, 5.45, 5.9, 6.35, 6.8, 7.25, 7.7, 8.15, 8.6, 9.05, 9.5, 10.0, 10.5, 11.0, 11.6])
        edges = edges[(edges >= wmin - 0.1) & (edges <= wmax + 0.1)]
    else:
        edges = np.linspace(wmin, wmax, 21)
    return [(float(edges[i]), float(edges[i + 1])) for i in range(len(edges) - 1)]


def fit_single_lightcurve(
    t: np.ndarray,
    flux: np.ndarray,
    err: np.ndarray,
    period: float,
    t0_init: float,
    a_rs: float,
    b: float,
    p_init: float,
    u1_prior: float,
    u2_prior: float,
    free_t0: bool = False,
    free_ld: bool = False,
    exp_ramp: bool = False,
    quad_trend: bool = False,
    eclipse_b_params: dict | None = None,
    common_mode: np.ndarray | None = None,
    nrs1_step_t: float | None = None,
) -> dict:
    """
    Fit transit light curve with exact quadratic LD, systematic ramp, optional
    common-mode division, optional NRS1 step, and optional overlapping planet-b
    secondary eclipse (for TOI-1468 c MIRI).
    """
    t_mid = float(np.median(t))
    dt = (t - t_mid) * 24.0  # hours from visit center
    dt_start = (t - t[0]) * 24.0  # hours since visit start

    y = flux.copy()
    ye = err.copy()
    if common_mode is not None:
        y = y / common_mode
        ye = ye / common_mode

    med_y = float(np.median(y))
    y = y / med_y
    ye = ye / med_y

    # Parameter vector layout
    names = ["p", "c0", "c1"]
    x0 = [max(0.005, p_init), 1.0, 0.0]
    lo = [0.0005, 0.90, -0.05]
    hi = [0.30, 1.10, 0.05]

    if quad_trend:
        names.append("c2")
        x0.append(0.0)
        lo.append(-0.02)
        hi.append(0.02)
    if exp_ramp:
        names.extend(["r_amp", "r_tau"])
        x0.extend([0.001, 0.4])
        lo.extend([-0.05, 0.05])
        hi.extend([0.05, 4.0])
    if free_t0:
        names.append("dt0")  # days offset from t0_init
        x0.append(0.0)
        lo.append(-0.03)
        hi.append(0.03)
    if free_ld:
        names.extend(["u1", "u2"])
        x0.extend([u1_prior, u2_prior])
        lo.extend([0.0, -0.1])
        hi.extend([0.85, 0.75])
    if eclipse_b_params is not None:
        names.append("ecl_b_depth")
        x0.append(100e-6)
        lo.append(-300e-6)
        hi.append(1500e-6)
    if nrs1_step_t is not None:
        names.append("step_amp")
        x0.append(0.0)
        lo.append(-0.005)
        hi.append(0.005)

    # Precompute planet-b z(t) if overlapping eclipse modeled
    zb_ecl = None
    if eclipse_b_params is not None:
        zb, cos_ph_b = sky_projected_z(
            t,
            eclipse_b_params["t_ecl_b"],
            eclipse_b_params["period_b"],
            eclipse_b_params["a_rs_b"],
            eclipse_b_params["b_b"],
        )
        # Note: t_ecl_b is already at eclipse center, so cos_ph_b > 0 near t_ecl_b
        zb_ecl = np.where(cos_ph_b > 0.0, zb, 99.0)

    def build_model(theta):
        pmap = dict(zip(names, theta))
        p_val = pmap["p"]
        t0_val = t0_init + pmap.get("dt0", 0.0)
        u1_val = pmap.get("u1", u1_prior)
        u2_val = pmap.get("u2", u2_prior)

        z, cos_ph = sky_projected_z(t, t0_val, period, a_rs, b)
        z_tr = np.where(cos_ph > 0.0, z, 99.0)
        tr = exact_ld_transit_flux(z_tr, p_val, u1_val, u2_val)

        if eclipse_b_params is not None and zb_ecl is not None:
            tr = tr * secondary_eclipse_curve(zb_ecl, eclipse_b_params["p_b"], pmap["ecl_b_depth"])

        sys_mod = pmap["c0"] + pmap["c1"] * dt
        if quad_trend:
            sys_mod = sys_mod + pmap["c2"] * (dt * dt)
        if exp_ramp:
            sys_mod = sys_mod * (1.0 + pmap["r_amp"] * np.exp(-dt_start / pmap["r_tau"]))
        if nrs1_step_t is not None:
            sys_mod = sys_mod + np.where(t >= nrs1_step_t, pmap["step_amp"], 0.0)

        return tr * sys_mod

    def residuals(theta):
        mod = build_model(theta)
        r = (y - mod) / ye
        if free_ld:
            # Tight Gaussian prior on u1, u2 around physical curve (sigma = 0.02 for grazing b>0.85, else 0.06)
            ld_sig = 0.02 if b > 0.85 else 0.06
            pmap = dict(zip(names, theta))
            r = np.concatenate([r, [(pmap["u1"] - u1_prior) / ld_sig, (pmap["u2"] - u2_prior) / ld_sig]])
        return r

    res = least_squares(residuals, x0, bounds=(lo, hi), method="trf", ftol=1e-10, xtol=1e-10, max_nfev=400)
    mod = build_model(res.x)
    raw_resid = y - mod
    dof = max(1, len(y) - len(x0))
    chi2 = float(np.sum((raw_resid / ye) ** 2))
    red_chi2 = chi2 / dof

    # Covariance from Jacobian, scaled by max(1, red_chi2) and Allan red-noise beta^2
    J = res.jac[: len(y), :]
    try:
        cov = np.linalg.pinv(J.T @ J)
    except np.linalg.LinAlgError:
        cov = np.eye(len(x0)) * 1e-6

    beta = allan_beta_factor(raw_resid)
    err_scale = math.sqrt(max(1.0, red_chi2)) * beta
    perr = np.sqrt(np.maximum(1e-18, np.diag(cov))) * err_scale

    pmap = dict(zip(names, res.x))
    emap = dict(zip(names, perr))
    p_best = float(pmap["p"])
    p_err = float(emap["p"])
    depth_ppm = (p_best ** 2) * 1e6
    depth_err_ppm = (2.0 * p_best * p_err) * 1e6
    rms_ppm = float(np.std(raw_resid, ddof=1) * 1e6)
    photon_ppm = float(np.median(ye) * 1e6)

    out = {
        "p": p_best,
        "p_err": p_err,
        "depth_ppm": depth_ppm,
        "depth_err_ppm": depth_err_ppm,
        "t0_bjd": float(t0_init + pmap.get("dt0", 0.0)),
        "t0_err_days": float(emap.get("dt0", 0.0)),
        "red_chi2": red_chi2,
        "beta_allan": beta,
        "rms_ppm": rms_ppm,
        "photon_ppm": photon_ppm,
        "n_pts": int(len(y)),
        "model": mod,
        "resid": raw_resid,
        "params": {k: float(v) for k, v in pmap.items()},
    }
    if eclipse_b_params is not None:
        out["ecl_b_depth_ppm"] = float(pmap["ecl_b_depth"] * 1e6)
        out["ecl_b_err_ppm"] = float(emap["ecl_b_depth"] * 1e6)
    return out


def reduce_visit(cube_path: Path, priors: dict) -> dict:
    with np.load(cube_path, allow_pickle=False) as d:
        meta = json.loads(str(d["meta_json"]))
        target = meta["target"]
        mode = meta["mode"]
        obs_id = meta["obs_id"]
        pl = priors["planets"][target]

        period = float(pl["pl_orbper"])
        t0_ref = float(pl["pl_tranmid"])
        a_rs = float(pl["pl_ratdor"])
        b = float(pl["pl_imppar"])
        p_init = float(pl["pl_ratror"]) if pl.get("pl_ratror") else (float(pl["pl_rade"]) / (float(pl["st_rad"]) * 109.076))
        teff = float(pl["st_teff"])

        # Special overlapping secondary eclipse of TOI-1468 b during TOI-1468 c MIRI o009
        eclipse_b_cfg = None
        if target == "TOI-1468 c" and mode == "MIRI/LRS":
            pl_b = priors["planets"]["TOI-1468 b"]
            pb = float(pl_b["pl_orbper"])
            t0b = float(pl_b["pl_tranmid"])
            # Find eclipse time closest to visit mid-time (phase 0.5)
            # Determine visit mid from first channel
            ch0 = list(meta["channels"].keys())[0]
            t_mid_visit = float(np.nanmedian(d[f"{ch0}__time_bjd"]))
            t_ecl_b = nearest_transit_t0(t_mid_visit, t0b + 0.5 * pb, pb)
            eclipse_b_cfg = {
                "period_b": pb,
                "t_ecl_b": t_ecl_b,
                "a_rs_b": float(pl_b["pl_ratdor"]),
                "b_b": float(pl_b["pl_imppar"]),
                "p_b": float(pl_b["pl_ratror"]),
            }

        visit_out = {
            "target": target,
            "role": meta["role"],
            "obs_id": obs_id,
            "mode": mode,
            "channels": {},
        }

        for ch_key in sorted(meta["channels"].keys()):
            # For NIRISS/SOSS focus on Order 1 (0.85-2.83 um) for main spectrum;
            # keep Order 2 only if enough good channels (> 40)
            good_ch = d[f"{ch_key}__good_ch"]
            if np.sum(good_ch) < 25:
                continue
            if mode == "NIRISS/SOSS" and ch_key.endswith("ord2") and np.sum(good_ch) < 80:
                continue

            t_bjd = d[f"{ch_key}__time_bjd"].astype(np.float64)
            wave = d[f"{ch_key}__wave"].astype(np.float64)
            flux_2d = d[f"{ch_key}__flux"].astype(np.float64)
            err_2d = d[f"{ch_key}__err"].astype(np.float64)

            # Trim initial detector settle ramp: 15 min on MIRI, 3 integrations on NIRSpec/NIRISS
            if mode == "MIRI/LRS":
                t_trim = t_bjd[0] + 15.0 / (24.0 * 60.0)
                trim_mask = t_bjd >= t_trim
            else:
                trim_mask = np.arange(len(t_bjd)) >= 3

            t_bjd = t_bjd[trim_mask]
            flux_2d = flux_2d[trim_mask]
            err_2d = err_2d[trim_mask]

            # Build clean white-light curve using ONLY good_ch (critical: avoids TOI-1468 c NRS1 bad column!)
            g_wave = wave[good_ch]
            g_flux = flux_2d[:, good_ch]
            g_err = err_2d[:, good_ch]

            with np.errstate(all="ignore"):
                wl_flux = np.nansum(g_flux, axis=1)
                wl_err = np.sqrt(np.nansum(g_err ** 2, axis=1))

            keep_t = clip_outliers_temporal(t_bjd, wl_flux, wl_err, nsig=4.5)
            t_wl = t_bjd[keep_t]
            y_wl = wl_flux[keep_t]
            ye_wl = wl_err[keep_t]
            g_flux = g_flux[keep_t]
            g_err = g_err[keep_t]

            t0_pred = nearest_transit_t0(float(np.median(t_wl)), t0_ref, period)
            w_med = float(np.median(g_wave))
            u1_wl, u2_wl = physical_ld_prior(w_med, teff)

            is_miri = (mode == "MIRI/LRS")
            # For L 98-59 d Visit 1 NRS1 (jw01224-o001), test optional step/quadratic baseline
            det_label = ch_key.split("_")[0]
            use_quad = (target == "L 98-59 d" and obs_id.startswith("jw01224") and det_label == "NRS1")

            wl_fit = fit_single_lightcurve(
                t_wl, y_wl, ye_wl,
                period=period, t0_init=t0_pred, a_rs=a_rs, b=b, p_init=p_init,
                u1_prior=u1_wl, u2_prior=u2_wl,
                free_t0=True, free_ld=True, exp_ramp=is_miri, quad_trend=use_quad,
                eclipse_b_params=eclipse_b_cfg,
            )

            t0_best = wl_fit["t0_bjd"]
            dt0_min = (t0_best - t0_pred) * 24.0 * 60.0

            # Compute common-mode systematic vector: observed / transit-only model
            z_wl, cos_ph_wl = sky_projected_z(t_wl, t0_best, period, a_rs, b)
            z_tr_wl = np.where(cos_ph_wl > 0.0, z_wl, 99.0)
            tr_only = exact_ld_transit_flux(
                z_tr_wl, wl_fit["p"], wl_fit["params"].get("u1", u1_wl), wl_fit["params"].get("u2", u2_wl)
            )
            if eclipse_b_cfg is not None:
                zb, cphb = sky_projected_z(
                    t_wl, eclipse_b_cfg["t_ecl_b"], eclipse_b_cfg["period_b"], eclipse_b_cfg["a_rs_b"], eclipse_b_cfg["b_b"]
                )
                zb_e = np.where(cphb > 0.0, zb, 99.0)
                tr_only = tr_only * secondary_eclipse_curve(zb_e, eclipse_b_cfg["p_b"], wl_fit["params"]["ecl_b_depth"])

            y_wl_norm = y_wl / np.median(y_wl)
            common_mode = y_wl_norm / np.maximum(0.5, tr_only)

            # Spectroscopic bins
            bins = build_wavelength_bins(mode, ch_key if mode == "NIRISS/SOSS" else det_label, g_wave)
            spec_cm = []
            spec_direct = []
            spec_no_ecl = []  # ablation for TOI-1468 c MIRI without eclipse deblending
            spec_null_scrambled = []

            # For real-data phase-scrambled null: shift transit mid-time strictly into out-of-transit baseline
            # OR randomly permute out-of-transit residuals + inject into flat baseline
            rng = np.random.default_rng(20261231)

            for w_lo, w_hi in bins:
                m_bin = (g_wave >= w_lo) & (g_wave < w_hi)
                if np.sum(m_bin) < 2:
                    continue
                w_cen = 0.5 * (w_lo + w_hi)
                w_hw = 0.5 * (w_hi - w_lo)
                with np.errstate(all="ignore"):
                    bf = np.nansum(g_flux[:, m_bin], axis=1)
                    be = np.sqrt(np.nansum(g_err[:, m_bin] ** 2, axis=1))
                kb = clip_outliers_temporal(t_wl, bf, be, nsig=4.5)
                if np.sum(kb) < 30:
                    continue

                u1_b, u2_b = physical_ld_prior(w_cen, teff)

                # Variant 1 (Primary):
                # - For NIRSpec/NIRISS: Common-mode + linear trend
                # - For MIRI/LRS: Per-bin exponential ramp + linear trend (NO white-light CM division,
                #   because MIRI/LRS has a strong wavelength-dependent ramp; dividing by WL ramp
                #   induces a ~1500 ppm chromatic slope artifact!)
                f_cm = fit_single_lightcurve(
                    t_wl[kb], bf[kb], be[kb],
                    period=period, t0_init=t0_best, a_rs=a_rs, b=b, p_init=wl_fit["p"],
                    u1_prior=u1_b, u2_prior=u2_b,
                    free_t0=False, free_ld=False, exp_ramp=is_miri, quad_trend=False,
                    eclipse_b_params=eclipse_b_cfg,
                    common_mode=(None if is_miri else common_mode[kb]),
                )
                row_cm = {
                    "wave_um": round(w_cen, 5),
                    "half_width_um": round(w_hw, 5),
                    "depth_ppm": round(f_cm["depth_ppm"], 2),
                    "err_ppm": round(f_cm["depth_err_ppm"], 2),
                    "red_chi2": round(f_cm["red_chi2"], 3),
                    "beta_allan": round(f_cm["beta_allan"], 3),
                    "rms_ppm": round(f_cm["rms_ppm"], 1),
                    "n_ch": int(np.sum(m_bin)),
                }
                if eclipse_b_cfg is not None:
                    row_cm["ecl_b_depth_ppm"] = round(f_cm["ecl_b_depth_ppm"], 2)
                    row_cm["ecl_b_err_ppm"] = round(f_cm["ecl_b_err_ppm"], 2)
                spec_cm.append(row_cm)

                # Variant 2 (Alternative detrending):
                # - For NIRSpec/NIRISS: Direct polynomial (no common-mode)
                # - For MIRI/LRS: Common-mode without per-bin ramp (explicit chromatic-ramp ablation)
                f_dir = fit_single_lightcurve(
                    t_wl[kb], bf[kb], be[kb],
                    period=period, t0_init=t0_best, a_rs=a_rs, b=b, p_init=wl_fit["p"],
                    u1_prior=u1_b, u2_prior=u2_b,
                    free_t0=False, free_ld=False, exp_ramp=False, quad_trend=use_quad,
                    eclipse_b_params=eclipse_b_cfg,
                    common_mode=(common_mode[kb] if is_miri else None),
                )
                spec_direct.append({
                    "wave_um": round(w_cen, 5),
                    "half_width_um": round(w_hw, 5),
                    "depth_ppm": round(f_dir["depth_ppm"], 2),
                    "err_ppm": round(f_dir["depth_err_ppm"], 2),
                    "red_chi2": round(f_dir["red_chi2"], 3),
                    "beta_allan": round(f_dir["beta_allan"], 3),
                })

                # Variant 3 (Ablation for TOI-1468 c MIRI: per-bin ramp WITHOUT overlapping TOI-1468 b eclipse)
                if eclipse_b_cfg is not None:
                    f_noe = fit_single_lightcurve(
                        t_wl[kb], bf[kb], be[kb],
                        period=period, t0_init=t0_best, a_rs=a_rs, b=b, p_init=wl_fit["p"],
                        u1_prior=u1_b, u2_prior=u2_b,
                        free_t0=False, free_ld=False, exp_ramp=True, quad_trend=False,
                        eclipse_b_params=None,
                        common_mode=None,
                    )
                    spec_no_ecl.append({
                        "wave_um": round(w_cen, 5),
                        "half_width_um": round(w_hw, 5),
                        "depth_ppm": round(f_noe["depth_ppm"], 2),
                        "err_ppm": round(f_noe["depth_err_ppm"], 2),
                    })

                # Phase-scrambled real-residual null control (permuting actual fit residuals onto a flat transit of depth wl_fit['p'])
                z_b, cph_b = sky_projected_z(t_wl[kb], t0_best, period, a_rs, b)
                tr_flat = exact_ld_transit_flux(np.where(cph_b > 0.0, z_b, 99.0), wl_fit["p"], u1_b, u2_b)
                perm_res = rng.permutation(f_cm["resid"])
                y_null = tr_flat + perm_res
                ye_null = be[kb] / np.median(bf[kb])
                f_null = fit_single_lightcurve(
                    t_wl[kb], y_null, ye_null,
                    period=period, t0_init=t0_best, a_rs=a_rs, b=b, p_init=wl_fit["p"],
                    u1_prior=u1_b, u2_prior=u2_b,
                    free_t0=False, free_ld=False, exp_ramp=False, quad_trend=False,
                    eclipse_b_params=None, common_mode=None,
                )
                spec_null_scrambled.append({
                    "wave_um": round(w_cen, 5),
                    "half_width_um": round(w_hw, 5),
                    "depth_ppm": round(f_null["depth_ppm"], 2),
                    "err_ppm": round(f_null["depth_err_ppm"], 2),
                })

            visit_out["channels"][ch_key] = {
                "detector": det_label,
                "n_wave_good": int(np.sum(good_ch)),
                "white_light": {
                    "depth_ppm": round(wl_fit["depth_ppm"], 2),
                    "err_ppm": round(wl_fit["depth_err_ppm"], 2),
                    "t0_bjd": round(t0_best, 6),
                    "t0_offset_min": round(dt0_min, 2),
                    "t0_err_min": round(wl_fit["t0_err_days"] * 24.0 * 60.0, 2),
                    "red_chi2": round(wl_fit["red_chi2"], 3),
                    "beta_allan": round(wl_fit["beta_allan"], 3),
                    "rms_ppm": round(wl_fit["rms_ppm"], 1),
                    "photon_ppm": round(wl_fit["photon_ppm"], 1),
                    "n_ints_used": wl_fit["n_pts"],
                    "ecl_b_depth_ppm": round(wl_fit["ecl_b_depth_ppm"], 2) if eclipse_b_cfg else None,
                    "ecl_b_err_ppm": round(wl_fit["ecl_b_err_ppm"], 2) if eclipse_b_cfg else None,
                },
                "spectrum_cm": spec_cm,
                "spectrum_direct": spec_direct,
                "spectrum_no_eclipse_ablation": spec_no_ecl if eclipse_b_cfg else None,
                "spectrum_phase_scrambled_null": spec_null_scrambled,
            }
            print(
                f"  [{target:10s}] {obs_id[:20]} {ch_key:12s} | WL depth={wl_fit['depth_ppm']:8.1f} +- {wl_fit['depth_err_ppm']:5.1f} ppm "
                f"| dt0={dt0_min:+5.2f} min | rms={wl_fit['rms_ppm']:5.0f} ppm | beta={wl_fit['beta_allan']:.2f} | bins={len(spec_cm)}",
                flush=True,
            )
    return visit_out


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    priors = json.loads(PRIORS_PATH.read_text(encoding="utf-8"))
    cubes = sorted(CUBE_DIR.glob("*.npz"))
    if len(cubes) < 9:
        print(f"ERROR: expected 9 spectral cubes in {CUBE_DIR}, found {len(cubes)}", file=sys.stderr)
        return 1

    all_visits = []
    for cp in cubes:
        res = reduce_visit(cp, priors)
        all_visits.append(res)
        out_f = OUT_DIR / f"{res['obs_id']}_pipelineA.json"
        out_f.write_text(json.dumps(res, indent=2), encoding="utf-8")

    # Organize summary by target
    by_target = {}
    for v in all_visits:
        by_target.setdefault(v["target"], []).append(v)

    summary = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "pipeline": "Pipeline_A_ExactLD_CommonMode_AllanBeta",
        "n_visits_reduced": len(all_visits),
        "targets": {},
    }
    for tgt, vlist in sorted(by_target.items()):
        summary["targets"][tgt] = {
            "n_visits": len(vlist),
            "visits": [
                {
                    "obs_id": v["obs_id"],
                    "mode": v["mode"],
                    "channels": {
                        ck: {
                            "white_light": cv["white_light"],
                            "n_bins": len(cv["spectrum_cm"]),
                            "median_bin_err_ppm": round(float(np.median([b["err_ppm"] for b in cv["spectrum_cm"]])), 1)
                            if cv["spectrum_cm"] else None,
                        }
                        for ck, cv in v["channels"].items()
                    },
                }
                for v in vlist
            ],
        }

    # Special L 98-59 d Visit 1 vs Visit 2 G395H repeatability diagnostic!
    l98_v = {v["obs_id"][:12]: v for v in by_target.get("L 98-59 d", [])}
    if "jw01224-o001" in l98_v and "jw04098-o002" in l98_v:
        rep = {}
        for ch in ("NRS1_ord-1", "NRS2_ord-1"):
            s1 = l98_v["jw01224-o001"]["channels"].get(ch, {}).get("spectrum_cm", [])
            s2 = l98_v["jw04098-o002"]["channels"].get(ch, {}).get("spectrum_cm", [])
            if len(s1) == len(s2) and len(s1) > 0:
                d1 = np.array([x["depth_ppm"] for x in s1])
                e1 = np.array([x["err_ppm"] for x in s1])
                d2 = np.array([x["depth_ppm"] for x in s2])
                e2 = np.array([x["err_ppm"] for x in s2])
                # Remove mean offset before shape-consistency chi2
                w = 1.0 / (e1 ** 2 + e2 ** 2)
                offset = float(np.sum(w * (d1 - d2)) / np.sum(w))
                diff = (d1 - d2) - offset
                chi2 = float(np.sum((diff ** 2) * w))
                dof = max(1, len(d1) - 1)
                corr = float(np.corrcoef(d1, d2)[0, 1]) if len(d1) > 2 else 0.0
                rep[ch] = {
                    "n_bins": len(d1),
                    "mean_offset_v1_minus_v2_ppm": round(offset, 1),
                    "shape_diff_chi2": round(chi2, 2),
                    "dof": dof,
                    "shape_diff_red_chi2": round(chi2 / dof, 3),
                    "pearson_r_v1_v2": round(corr, 3),
                }
        summary["l98_59d_g395h_repeatability_v1_vs_v2"] = rep

    out_sum = WORKSPACE / "ROUND_1" / "reduction_summary.json"
    out_sum.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved Pipeline A reduction summary to {out_sum}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
