#!/usr/bin/env python3
"""
Pipeline B independent Bayesian retrieval (Round 2).

Independence: this file does not read or import any Pipeline A script or product. Inputs are the Pipeline B spectra, the Round 0 priors, and the
HITRAN-verified opacities and stellar templates. Collision-induced absorption (CIA), which that
set lacks, is taken from the Exo_Transmit release (ROUND_2/pipelineB_aux/cia_exotransmit.npz).

Forward model
  1D isothermal, hydrostatic (altitude-dependent gravity), 10 bar to 1e-8 bar, constant
  mixing ratios, grey opaque cloud deck, Rayleigh, CIA, molecular opacity sampled at
  R=1000 and averaged over each bin with BT-Settl photon weights.
  Abundances are sampled as log10(n_X / n_H2He), so the sum is always one and the mean
  molecular weight is self consistent. N2 is the featureless heavy filler.
Stellar contamination (TLSE)
  Unocculted spots and faculae mixed from BT-Settl templates.
Noise
  Reported errors plus a Matern-3/2 GP in ln(wavelength), independent between detectors
  and visits. The GP amplitude is a multiple of each block's median error.
Analytic marginalisation (Gaussian priors, folded into the covariance)
  Common depth level, one offset per detector and visit, coherent limb-darkening error.
Evidence
  Flat models: Sobol integration on a GP quadrature grid. Atmosphere models: dynesty.
  Every leave-one-out Bayes factor is cross-checked with the Savage-Dickey density ratio.

Pass 2 changes (all fixed before any Pass-2 evidence or CLs value was seen)
  1. Opacities come from data/opacities/opacities_hitran_verified_v3_ch4fixed.npz (primary) and
     opacities_hitran_verified_v2.npz (CH4-gap sensitivity). v2 equals the corrected set of Pass 1.
  2. G395H limb-darkening depth derivatives are replaced by their detector mean, the fix that the
     Pass-1 injection audit recommended (DEAD_ENDS item 17). SOSS and MIRI keep per-bin values.
     The Pass-1 choice is kept as a sensitivity case.
  3. WASP-39 b uses SOSS (jw01366-o001) plus G395H. G395H alone is kept as a separate case.
  4. 500 live points. The lead joint cases run every model with three seeds. Secondary cases run
     the full model with three seeds and each leave-one-out model once. WASP-39 b uses two seeds
     (SOSS+G395H) or two for the full model only (G395H). Run time set this plan, not results.
  5. Formal CLs rows use a fixed 20000 simulations per hypothesis, with no sequential stopping.
     Seeds are the SHA-256 of the case name, so they cannot be tuned.
Prior history inherited from Pass 1 (disclosed): the depth-level prior, the GP amplitude prior,
the opacity sampling variance and the CO2 and O3 corrections were all changed after partial
WASP-39 b or TOI-700 d results had been seen in Pass 1. They are unchanged here.
No bare assert statements are used (safe under python -O).
"""
import datetime
import hashlib
import json
import math
import os
import re
import sys
import time

if __name__ == "__main__":
    # One BLAS thread per worker process.
    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[_v] = "1"

import numpy as np
from scipy.linalg import cho_solve, solve_triangular
from scipy.optimize import brentq
from scipy.special import logsumexp
from scipy.stats import norm, qmc

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AUX = os.path.join(ROOT, "ROUND_2", "pipelineB_aux")
OUT = os.path.join(ROOT, "ROUND_2", "pipelineB_retrieval.json")
PARTIAL = {k: os.path.join(AUX, "runs_%s.jsonl" % k) for k in ("evidence", "cls")}
OPACITY = {"v3_ch4fixed": "data/opacities/opacities_hitran_verified_v3_ch4fixed.npz", "v2": "data/opacities/opacities_hitran_verified_v2.npz"}

KB, GN, AMU = 1.380649e-23, 6.67430e-11, 1.66053907e-27
MEARTH, REARTH, RSUN = 5.9722e24, 6.3710e6, 6.957e8
MOLS = ["H2O", "CO2", "CH4", "CO", "NH3", "O3", "H2S", "SO2", "DMS", "DMDS"]
MASS = dict(H2O=18.015, CO2=44.01, CH4=16.04, CO=28.01, NH3=17.03, O3=48.0, H2S=34.08,
            SO2=64.07, DMS=62.13, DMDS=94.2, N2=28.014)
MU_H2HE = 0.85 * 2.016 + 0.15 * 4.0026   # number fractions 0.85 and 0.15
NLAY = 46
PLEV = np.logspace(6, -3, NLAY)          # Pa, 10 bar to 1e-8 bar
PMID = np.sqrt(PLEV[1:] * PLEV[:-1])
P0 = 1.0e3                               # Pa, reference pressure (10 mbar)
LR_LO, LR_HI = -12.0, 1.0                # log10 ratio to H2+He
S28 = 1.0e28                             # scaling that keeps float32 in range


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


# ----------------------------------------------------------------------------- targets
TARGETS = {
    "WASP-39 b": dict(
        sets=[("jw01366-o001", "NIS_ord1", "SOSS"), ("jw01366-o003", "NRS1_ord-1", "G395H"), ("jw01366-o003", "NRS2_ord-1", "G395H")],
        species=["H2O", "CO2", "CH4", "CO", "H2S", "SO2"], T=(600., 1400.), sig_level=1e5, sig_off=100.,
        spot=(4000., 5300.), fac=None),
    "L 98-59 d": dict(
        sets=[("jw01201-o311", "NIS_ord1", "SOSS"), ("jw01224-o001", "NRS1_ord-1", "G395H"),
              ("jw01224-o001", "NRS2_ord-1", "G395H"), ("jw04098-o002", "NRS1_ord-1", "G395H"),
              ("jw04098-o002", "NRS2_ord-1", "G395H")],
        species=["H2O", "CO2", "CH4", "H2S", "SO2"], T=(250., 600.), sig_level=1e4, sig_off=200.,
        spot=(2600., 3300.), fac=(3450., 3900.)),
    "TOI-1468 c": dict(
        sets=[("jw03557-o007", "NIS_ord1", "SOSS"), ("jw03557-o008", "NRS1_ord-1", "G395H"),
              ("jw03557-o008", "NRS2_ord-1", "G395H"), ("jw03557-o009", "MIRIMAGE_ord1", "MIRI")],
        species=["H2O", "CO2", "CH4", "NH3", "O3", "H2S", "SO2", "DMS", "DMDS"], T=(200., 450.),
        sig_level=1e4, sig_off=100., spot=(2600., 3300.), fac=(3400., 3900.)),
    "TOI-700 d": dict(
        sets=[("jw06193-o001", "NIS_ord1", "SOSS")],
        species=["H2O", "CO2", "CH4", "NH3"], T=(175., 350.), sig_level=1e4, sig_off=0.,
        spot=(2600., 3350.), fac=(3500., 3900.)),
}
SOSS_MAX, MIRI_MAX = 2.451, 11.01        # red cut from Round 1 dead ends 11; MIRI to 11 um
# GP amplitude = s times a per-block scale, s log-uniform.
#  empirical (primary): scale = largest rms change of the spectral shape between the four
#    detrending variants of Round 1. A real atmospheric signal cancels in that difference.
#  wide (sensitivity): scale = block median error.
GP_S = {"empirical": (0.1, 2.0), "wide": (0.05, 3.0)}
GP_L = (0.01, 0.5)                       # GP length in ln(wavelength)
F_SPOT, F_FAC = (0., 0.5), (0., 0.5)
LOGPC = (-7., 1.)                        # log10 cloud-top pressure in bar


# ------------------------------------------------------------------------- opacity data
_CACHE = {}


def raw_tables(opacity="v3_ch4fixed"):
    """v3_ch4fixed (primary): CH4 gap 1.592 to 2.072 um filled from HITRAN lines. v2: gap left at zero.
    v3_gap_x1p94: v3 with the filled gap scaled up so that its band area equals the HITRAN line sum."""
    if opacity in _CACHE:
        return _CACHE[opacity]
    base = "v3_ch4fixed" if opacity.startswith("v3") else opacity
    require(base in OPACITY and opacity in ("v2", "v3_ch4fixed", "v3_gap_x1p94"), "unknown opacity set")
    d = np.load(os.path.join(ROOT, OPACITY[base]))
    n = np.load(os.path.join(ROOT, "data/opacities/opacities_dms_dmds_nist.npz"))
    s = np.load(os.path.join(ROOT, "data/opacities/stellar_btsettl_templates.npz"))
    c = np.load(os.path.join(AUX, "cia_exotransmit.npz"))
    w = d["wave_um"]
    require(np.allclose(w, n["wave_um"]) and np.allclose(w, s["wave_um"]), "wavelength grids differ")
    sig = {m: d["sigma_%s_m2" % m].astype(float) for m in MOLS[:8]}
    if opacity == "v3_gap_x1p94":
        gap = np.all(np.load(os.path.join(ROOT, OPACITY["v2"]))["sigma_CH4_m2"] == 0, axis=(1, 2))
        sig["CH4"][gap] /= 0.5166
    for m in ("DMS", "DMDS"):
        a = n["sigma_%s_m2" % m].astype(float)
        ok = w > 2.55
        # NIST digitised spectra carry a non-zero baseline that would act as a false
        # grey absorber, so the 5th percentile floor is removed.
        a = np.where(ok, np.clip(a - np.percentile(a[ok], 5), 0, None), 0.0)
        sig[m] = a
    _CACHE[opacity] = dict(w=w, sig=sig, Tg=d["T_grid_K"], Pg=d["P_grid_Pa"],
                         st={int(t): s["T%d" % t].astype(float) for t in s["teff_grid"]}, cia={k: c[k] for k in c.files})
    return _CACHE[opacity]


# ------------------------------------------------------------------------- forward model
class Forward:
    """Binned transmission depth for one target, given wavelength bins (lo, hi)."""

    def __init__(self, target, lo, hi, mass_me, white_depth, opacity="v3_ch4fixed"):
        raw, cfg = raw_tables(opacity), TARGETS[target]
        pr = json.load(open(os.path.join(ROOT, "ROUND_0/target_ephemerides_and_priors.json")))["planets"][target]
        self.species, self.mass_me = cfg["species"], mass_me
        self.Rs = pr["st_rad"] * RSUN
        self.r0 = math.sqrt(white_depth) * self.Rs
        self.GM = GN * mass_me * MEARTH
        self.Tphot = pr["st_teff"]
        w = raw["w"]
        use = np.zeros(w.size, bool)
        for a, b in zip(lo, hi):
            use |= (w >= a) & (w < b)
        self.w = w[use]
        lam = self.w
        self.nw = lam.size
        # stellar spectra on a 25 K grid
        ts = np.array(sorted(raw["st"]))
        self.Tst = np.arange(2600., 5501., 25.)
        lnf = np.log(np.array([raw["st"][int(t)][use] for t in ts]))
        self.star = np.array([np.exp([np.interp(t, ts, lnf[:, j]) for j in range(self.nw)])
                              for t in self.Tst])
        self.Fp = self.star_at(self.Tphot)
        self.W = np.zeros((len(lo), self.nw))
        for i, (a, b) in enumerate(zip(lo, hi)):
            m = (lam >= a) & (lam < b)
            require(m.sum() >= 5, "bin has too few opacity samples")
            self.W[i, m] = (self.Fp * lam)[m] / (self.Fp * lam)[m].sum()
        self.W2 = self.W ** 2
        # opacity rows on a 25 K grid: species, then CIA pairs, then Rayleigh
        self.Tg = np.arange(cfg["T"][0], cfg["T"][1] + 26, 25.)
        lp, rows = np.log10(raw["Pg"]), []
        x = np.clip(np.log10(PMID), lp[0], lp[-1])
        ip = np.clip(np.searchsorted(lp, x) - 1, 0, lp.size - 2)
        fp = (x - lp[ip]) / (lp[ip + 1] - lp[ip])
        ray = lam ** -4.0
        for T in self.Tg:
            it = int(np.clip(np.searchsorted(raw["Tg"], T) - 1, 0, raw["Tg"].size - 2))
            ft = (1 / T - 1 / raw["Tg"][it]) / (1 / raw["Tg"][it + 1] - 1 / raw["Tg"][it])
            r = []
            for m in self.species:
                a = raw["sig"][m]
                if a.ndim == 1:
                    r.append(np.repeat(a[use][:, None], NLAY - 1, 1))
                    continue
                la = np.log10(np.clip(a[use][:, :, it:it + 2], 1e-40, None))
                la = la[:, :, 0] * (1 - ft) + la[:, :, 1] * ft
                r.append(10 ** (la[:, ip] * (1 - fp) + la[:, ip + 1] * fp))
            ndens = PMID / (KB * T)
            for pair in ("H2H2", "H2He", "N2H2", "N2N2", "CO2CO2"):
                c = raw["cia"][pair][:, use]
                Tc = raw["cia"]["T"]
                j = int(np.clip(np.searchsorted(Tc, T) - 1, 0, Tc.size - 2))
                fc = (T - Tc[j]) / (Tc[j + 1] - Tc[j])
                s = c[j] * (1 - fc) + c[j + 1] * fc
                r.append(s[:, None] * ndens[None, :])
            r.append(np.repeat(8.14e-33 * ray[:, None], NLAY - 1, 1))   # H2, m^2
            r.append(np.repeat(4.1e-32 * ray[:, None], NLAY - 1, 1))    # heavier gases, N2-like
            rows.append(np.array([q.ravel() for q in r]))
        self.S = (np.array(rows) * S28).astype(np.float32)

    def star_at(self, T):
        x = (np.clip(T, 2600, 5500) - 2600.) / 25.
        i = min(int(x), self.Tst.size - 2)
        return self.star[i] * (1 - (x - i)) + self.star[i + 1] * (x - i)

    def eps(self, fs, Ts, ff, Tf):
        """Transit light source factor for unocculted spots and faculae."""
        d = 1.0 - fs * (1 - self.star_at(Ts) / self.Fp)
        if Tf is not None:
            d = d - ff * (1 - self.star_at(Tf) / self.Fp)
        return 1.0 / d

    def mixing(self, logr):
        """logr: dict species -> log10(n/n_H2He). Returns mixing ratios, x_H2He and mu."""
        r = {k: 10.0 ** v for k, v in logr.items()}
        tot = 1.0 + sum(r.values())
        X = {k: v / tot for k, v in r.items()}
        xh = 1.0 / tot
        return X, xh, xh * MU_H2HE + sum(X[k] * MASS[k] for k in X)

    def depth(self, T, logpc, logr):
        """Monochromatic transit depth on self.w."""
        X, xh, mu = self.mixing(logr)
        inv = 1.0 / self.r0 + KB * T / (self.GM * mu * AMU) * np.log(PLEV / P0)
        rlev = 1.0 / np.clip(inv, 0.2 / self.r0, None)
        rlev = np.maximum.accumulate(rlev)
        xh2, xhe, xn2 = 0.85 * xh, 0.15 * xh, X.get("N2", 0.0)
        coef = [X.get(m, 0.0) for m in self.species]
        coef += [xh2 * xh2, xh2 * xhe, xn2 * xh2, xn2 * xn2, X.get("CO2", 0.0) ** 2, xh2, 1 - xh2 - xhe]
        x = (T - self.Tg[0]) / 25.0
        i = int(np.clip(int(x), 0, self.Tg.size - 2))
        coef = np.array(coef, np.float32)
        f = np.float32(x - i)
        kap = ((coef * (1 - f)) @ self.S[i] + (coef * f) @ self.S[i + 1]).reshape(self.nw, NLAY - 1)
        r2 = rlev * rlev
        ch = np.sqrt(np.clip(r2[None, :] - r2[:, None], 0, None))      # [tangent, level]
        path = 2.0 * np.diff(ch, axis=1)                               # [tangent, layer]
        geo = (path * (PMID / (KB * T))[None, :] / S28).astype(np.float32)
        A = -np.expm1(-(kap @ geo.T))                                  # [wave, tangent]
        lc = min(logpc + 5.0, 6.0)                                     # log10 Pa
        rc = np.interp(-lc, -np.log10(PLEV), rlev)
        # exact trapezoid of A(r) 2 r dr from the cloud top upward
        k = int(np.clip(np.searchsorted(rlev, rc, side="right") - 1, 0, NLAY - 2))
        g = 2.0 * rlev
        wt = np.zeros(NLAY)
        dr = np.diff(rlev)
        wt[k + 1:-1] += 0.5 * dr[k + 1:]
        wt[k + 2:] += 0.5 * dr[k + 1:]
        h = rlev[k + 1] - rc
        t = (rc - rlev[k]) / max(rlev[k + 1] - rlev[k], 1e-9)
        wt[k + 1] += 0.5 * h
        w2 = wt * g
        w2[k] += 0.5 * h * 2 * rc * (1 - t)
        w2[k + 1] += 0.5 * h * 2 * rc * t
        return (rc * rc + A @ w2.astype(np.float32)) / self.Rs ** 2

    def sampling_sd(self, D):
        """1-sigma numerical error (ppm) of each binned depth from sampling a line forest at
        R=1000 instead of integrating it. Variance per sample from successive differences."""
        d2 = 0.5e12 * np.diff(D, append=D[-1]) ** 2
        return np.sqrt(self.W2 @ d2)


# --------------------------------------------------------------------------------- data
def load_data(target, opts):
    d = json.load(open(os.path.join(ROOT, "ROUND_1/pipelineB_spectra.json")))
    cfg = TARGETS[target]
    cols = {k: [] for k in ("lo", "hi", "wl", "y", "e", "blk", "inst", "u1", "u2", "dy", "var")}
    blk = -1
    for v, det, inst in cfg["sets"]:
        if opts.get("visits") and v not in opts["visits"]:
            continue
        if inst in opts.get("drop_inst", []):
            continue
        blk += 1
        for r in d["spectra"][v][det]:
            if inst == "SOSS" and r["wl_hi_um"] > SOSS_MAX:
                continue
            if inst == "MIRI" and r["wl_hi_um"] > MIRI_MAX:
                continue
            y, e, dy = r["depth_ppm"], r["err_ppm"], 0.0
            if inst == "MIRI":
                mode = opts.get("miri", "bounded")
                a, b = r["depth_blackbody_full_ppm"], r["depth_blackbody_max_ppm"]
                ea, eb = r["err_blackbody_full_ppm"], r["err_blackbody_max_ppm"]
                if mode == "bounded":      # eclipse of b uniform between the two bounds
                    y, dy, e = a, b - a, 0.5 * (ea + eb)
                elif mode == "full":
                    y, e = a, ea
                elif mode == "max":
                    y, e = b, eb
                elif mode == "transit_only":
                    y, e = r["depth_transit_only_ppm"], r["err_transit_only_ppm"]
                elif mode != "free":
                    raise RuntimeError("unknown MIRI mode")
            if opts.get("err") == "white_only":
                e = e * r["err_white_only_ppm"] / r["err_ppm"]
            for k, val in dict(lo=r["wl_lo_um"], hi=r["wl_hi_um"], wl=r["wl_eff_um"], y=y, e=e, blk=blk,
                               inst=inst, u1=r.get("ddepth_u1_plus0p1_ppm") or 0.0,
                               u2=r.get("ddepth_u2_plus0p1_ppm") or 0.0, dy=dy,
                               var=[r.get("depth_%s_ppm" % k, np.nan) - r["depth_ppm"]
                                    for k in ("p1", "p2", "p1_xy", "p2_xy")]).items():
                cols[k].append(val)
    out = {k: np.array(v) for k, v in cols.items()}
    mode = opts.get("ld", "g395h_mean")        # noisy per-bin derivatives hide real structure
    require(mode in ("g395h_mean", "per_bin", "all_mean"), "unknown limb-darkening mode")
    for b in sorted(set(out["blk"])):
        m = out["blk"] == b
        if mode == "all_mean" or (mode == "g395h_mean" and out["inst"][m][0] == "G395H"):
            out["u1"][m], out["u2"][m] = out["u1"][m].mean(), out["u2"][m].mean()
    return out


class Problem:
    """Data, covariance and likelihood for one target and option set."""

    def __init__(self, target, opts):
        self.target, self.opts, cfg = target, opts, TARGETS[target]
        self.cfg = cfg
        self.d = load_data(target, opts)
        d = self.d
        self.n = d["y"].size
        self.white = float(np.average(d["y"], weights=d["e"] ** -2.0)) * 1e-6
        so = opts.get("sig_off", cfg["sig_off"])
        K = np.diag(d["e"] ** 2) + cfg["sig_level"] ** 2
        same = d["blk"][:, None] == d["blk"][None, :]
        if len(set(d["blk"])) > 1:
            K = K + so ** 2 * same
        si = d["inst"][:, None] == d["inst"][None, :]
        self.Kld = (np.outer(d["u1"], d["u1"]) + np.outer(d["u2"], d["u2"])) * si
        self.K0 = K + self.Kld
        self.dl = np.abs(np.log(d["wl"])[:, None] - np.log(d["wl"])[None, :])
        self.gp_s = GP_S[opts.get("gp_prior", "empirical")]
        scale, self.gp_scales = np.zeros(self.n), []
        for b in sorted(set(d["blk"])):
            m = d["blk"] == b
            a = med = float(np.median(d["e"][m]))
            if opts.get("gp_prior", "empirical") == "empirical":
                v, w = d["var"][m], d["e"][m] ** -2.0
                v = v[:, np.isfinite(v).all(0)]
                v = v - (w @ v) / w.sum()
                a = max(0.25 * med, float(np.sqrt((w @ v ** 2) / w.sum()).max()))
            scale[m] = a
            self.gp_scales.append(a)
        self.gpamp = np.outer(scale, scale) * same
        self.samebin = si & (d["lo"][:, None] == d["lo"][None, :])
        self.fm = None

    def forward(self, mass):
        self.fm = Forward(self.target, self.d["lo"], self.d["hi"], mass, self.white, self.opts.get("opacity", "v3_ch4fixed"))
        return self.fm

    def cov(self, s, ell):
        if s is None:
            return self.K0
        x = math.sqrt(3.0) * self.dl / ell
        return self.K0 + s * s * self.gpamp * (1 + x) * np.exp(-x)

    def lnl(self, resid, s, ell, samp=None):
        K = self.cov(s, ell)
        if samp is not None:                    # identical bins in two visits share the error
            K = K + samp[:, None] * samp[None, :] * self.samebin
        L = np.linalg.cholesky(K)
        z = solve_triangular(L, resid, lower=True, check_finite=False)
        return -0.5 * z @ z - np.log(np.diag(L)).sum() - 0.5 * self.n * math.log(2 * math.pi)

    # flat families -------------------------------------------------------------------
    def tlse_set(self, m, seed=7):
        """Binned eps for Sobol draws of the TLSE prior, shape [bins, 2**m]."""
        cfg, fm = self.cfg, self.fm
        u = qmc.Sobol(4, seed=seed).random_base2(m)
        pars = np.empty_like(u)
        pars[:, 0] = F_SPOT[0] + u[:, 0] * (F_SPOT[1] - F_SPOT[0])
        pars[:, 1] = cfg["spot"][0] + u[:, 1] * (cfg["spot"][1] - cfg["spot"][0])
        fac = cfg["fac"]
        pars[:, 2] = F_FAC[0] + u[:, 2] * (F_FAC[1] - F_FAC[0]) if fac else 0.0
        pars[:, 3] = fac[0] + u[:, 3] * (fac[1] - fac[0]) if fac else 0.0
        E = np.array([fm.eps(p[0], p[1], p[2], p[3] if fac else None) for p in pars]).T
        return E, pars

    def gp_grid(self, ns=28, nl=18):
        """Gauss-Legendre nodes in log s and log ell; returns (s, ell, ln weight)."""
        xs, ws = np.polynomial.legendre.leggauss(ns)
        xl, wl = np.polynomial.legendre.leggauss(nl)
        s = np.exp(np.log(self.gp_s[0]) + 0.5 * (xs + 1) * np.log(self.gp_s[1] / self.gp_s[0]))
        l = np.exp(np.log(GP_L[0]) + 0.5 * (xl + 1) * np.log(GP_L[1] / GP_L[0]))
        return [(a, b, math.log(0.25 * u * v)) for a, u in zip(s, ws) for b, v in zip(l, wl)]

    def marginal(self, models, gp=True, grid=None):
        """ln evidence for equally weighted model columns (ppm), GP by quadrature,
        MIRI eclipse fraction by 5-point midpoint rule."""
        phis = (np.arange(5) + 0.5) / 5 if np.any(self.d["dy"] != 0) else [0.0]
        grid = (grid or self.gp_grid()) if gp else [(None, None, 0.0)]
        out = []
        for s, l, lw in grid:
            L = np.linalg.cholesky(self.cov(s, l))
            ld = lw - np.log(np.diag(L)).sum() - 0.5 * self.n * math.log(2 * math.pi)
            for ph in phis:
                R = (self.d["y"] + ph * self.d["dy"])[:, None] - models
                Z = solve_triangular(L, R, lower=True, check_finite=False)
                out.append(ld - 0.5 * (Z * Z).sum(0))
        out = np.array(out)
        p = np.exp(out - logsumexp(out))
        return float(logsumexp(out) - math.log(len(phis) * out.shape[1])), float(1.0 / (p.sum(0) ** 2).sum())


def flat_evidences(target, opts, mass):
    p = Problem(target, opts)
    p.forward(mass)
    gp = opts.get("gp", True)
    base = p.white * 1e6
    one = np.full((p.n, 1), base)
    res = {"flat_offsets": p.marginal(one, gp=False)[0]}
    E, _ = p.tlse_set(12)
    if gp:
        res["flat_offsets_gp"] = p.marginal(one)[0]
        res["tlse_offsets_gp"], res["tlse_offsets_gp_ess"] = p.marginal(base * p.fm.W @ E)
    res["tlse_offsets_nogp"], res["tlse_nogp_ess"] = p.marginal(base * p.fm.W @ E, gp=False)
    L = np.linalg.cholesky(p.K0)
    z = solve_triangular(L, p.d["y"] + 0.5 * p.d["dy"] - base, lower=True)
    res["gp_scale_ppm_per_block"] = p.gp_scales
    res["flat_chi2"], res["n_data"] = float(z @ z), int(p.n)
    return res


# ----------------------------------------------------------------------- nested sampling
def nested_run(job):
    """One dynesty run. job: target, opts, mass, drop (species removed), tlse, clear."""
    import dynesty
    t0 = time.time()
    target, opts, mass = job["target"], job["opts"], job["mass"]
    cfg = TARGETS[target]
    p = Problem(target, opts)
    fm = p.forward(mass)
    atm, clear = job.get("atm", True), job.get("clear", False)
    species = [s for s in cfg["species"] if s not in job.get("drop", [])]
    names, lo, hi = [], [], []

    def add(n, a, b):
        names.append(n)
        lo.append(a)
        hi.append(b)

    if atm:
        add("T", *cfg["T"])
        if not clear:
            add("logPc", *LOGPC)
            add("lr_N2", LR_LO, LR_HI)
        for s in species:
            add("lr_" + s, opts.get("lr_floor", {}).get(s, LR_LO), LR_HI)
    tlse, gp = job.get("tlse", opts.get("tlse", True)), opts.get("gp", True)
    if tlse:
        add("fspot", *F_SPOT)
        add("Tspot", *cfg["spot"])
        if cfg["fac"]:
            add("ffac", *F_FAC)
            add("Tfac", *cfg["fac"])
    if gp:
        add("ln_s", math.log(p.gp_s[0]), math.log(p.gp_s[1]))
        add("ln_l", math.log(GP_L[0]), math.log(GP_L[1]))
    if np.any(p.d["dy"] != 0):
        add("phi", 0.0, 1.0)
    lo, hi = np.array(lo), np.array(hi)
    ix = {n: i for i, n in enumerate(names)}
    y, dy = p.d["y"], p.d["dy"]
    lrn = [n for n in names if n.startswith("lr_")]
    flat = np.full(fm.nw, p.white)

    def model(th):
        D, samp = flat, None
        if atm:
            D = fm.depth(th[ix["T"]], 1.0 if clear else th[ix["logPc"]], {n[3:]: th[ix[n]] for n in lrn})
            samp = fm.sampling_sd(D)
        if tlse:
            tf = th[ix["Tfac"]] if "Tfac" in ix else None
            e = fm.eps(th[ix["fspot"]], th[ix["Tspot"]], th[ix["ffac"]] if "ffac" in ix else 0.0, tf)
            D = D * e
        return 1e6 * (fm.W @ D), samp

    def lnlike(th):
        m, samp = model(th)
        r = y - m
        if "phi" in ix:
            r = r + th[ix["phi"]] * dy
        s, l = (math.exp(th[ix["ln_s"]]), math.exp(th[ix["ln_l"]])) if gp else (None, None)
        v = p.lnl(r, s, l, samp)
        return v if np.isfinite(v) else -1e300

    nd = len(names)
    rng = np.random.default_rng(job.get("seed", 1))
    ns = dynesty.NestedSampler(lnlike, lambda u: lo + u * (hi - lo), nd, nlive=job.get("nlive", 500),
                               bound="multi", sample="rwalk", walks=20 + nd, rstate=rng)
    ns.run_nested(dlogz=0.05, print_progress=False)
    r = ns.results
    lw = np.asarray(r["logwt"]) - r["logz"][-1]
    wts = np.exp(lw - logsumexp(lw))
    S = np.asarray(r["samples"])

    def q(x, qs):
        o = np.argsort(x)
        c = np.cumsum(wts[o])
        return [float(np.interp(a, c / c[-1], x[o])) for a in qs]

    out = {k: v for k, v in job.items()}
    out.update(lnZ=float(r["logz"][-1]), lnZ_err=float(r["logzerr"][-1]), ncall=int(np.sum(r["ncall"])),
               ndim=nd, lnL_max=float(np.max(r["logl"])), seconds=None,
               posterior={n: q(S[:, i], [0.16, 0.5, 0.84]) for n, i in ix.items()})
    if atm:
        R = 10 ** S[:, [ix[n] for n in lrn]]
        tot = 1 + R.sum(1)
        mu = (MU_H2HE + (R * np.array([MASS[n[3:]] for n in lrn])).sum(1)) / tot
        out["mu_quantiles_05_16_50_84_95"] = q(mu, [0.05, 0.16, 0.5, 0.84, 0.95])
        out["mu_2p5"] = q(mu, [0.025])[0]
        if not clear:
            out["logPc_quantiles_05_50_95"] = q(S[:, ix["logPc"]], [0.05, 0.5, 0.95])
            clr = (S[:, ix["logPc"]] > -1) & (mu < 4)
            out["posterior_fraction_mu_lt4_and_cloud_below_0p1bar"] = float(wts[clr].sum())
        sd, vmr = {}, {}
        ess = 1.0 / np.sum(wts ** 2)
        for j, n in enumerate(lrn):
            x = S[:, ix[n]]
            edges = np.linspace(LR_LO, LR_HI, 27)
            h = np.histogram(x, edges, weights=wts)[0] * 26.0          # posterior / prior density
            low = h[:4].mean()                                         # plateau: ratio below 1e-10
            sd[n[3:]] = float(-math.log(low)) if low * ess * 4 / 26.0 > 5 else None
            lx = np.log10(R[:, j] / tot)
            rat = np.convolve(h, [0.25, 0.5, 0.25], "same") / max(low, 1e-300)
            above = np.flatnonzero(rat > math.exp(-1.92))
            lim = edges[above[-1] + 1] if above.size else LR_LO
            vmr[n[3:]] = dict(log10_vmr_16_50_84=q(lx, [0.16, 0.5, 0.84]), log10_vmr_ul95_posterior=q(lx, [0.95])[0],
                              log10_ratio_limit_dlnB_1p92=float(lim) if lim < LR_HI and low > 0.02 else None)
        out["savage_dickey_lnB"], out["vmr"], out["ess"] = sd, vmr, float(ess)
    b = S[np.argmax(r["logl"])]
    out["best_params"] = {n: float(b[i]) for n, i in ix.items()}
    mb, sb = model(b)
    rb = y - mb + (b[ix["phi"]] * dy if "phi" in ix else 0.0)
    Kb = p.K0 if sb is None else p.K0 + sb[:, None] * sb[None, :] * p.samebin
    out["best_sampling_sd_median_ppm"] = None if sb is None else float(np.median(sb))
    out["best_chi2_with_sampling_error"] = float(np.sum(solve_triangular(np.linalg.cholesky(Kb), rb, lower=True) ** 2))
    out["best_model_ppm"], out["best_residual_ppm"] = mb.tolist(), rb.tolist()
    z = solve_triangular(np.linalg.cholesky(p.K0), rb, lower=True)
    out["best_chi2_reported_errors"] = float(z @ z)
    out["n_data"] = p.n
    out["seconds"] = time.time() - t0
    return out


def sigma_lab(lnb):
    """Lab convention of the frozen verifier: sqrt(2 lnB), zero when lnB <= 0."""
    return float(math.sqrt(2 * lnb)) if lnb > 0 else 0.0


def lnb_to_sigma(lnb):
    """Sellke et al. 2001 bound, B = -1/(e p ln p). Zero when lnB <= 0."""
    if lnb is None or lnb <= 0:
        return 0.0
    u = brentq(lambda v: v - math.log(v) - 1 - lnb, 1.0, 50.0 + 2 * lnb)
    if u < 700:
        return float(norm.isf(0.5 * math.exp(-u)))
    return float(math.sqrt(2 * u))


# ------------------------------------------------------- simulation-calibrated CLs exclusions
def cls_run(spec):
    """CLs of fixed atmospheres, marginal over TLSE, GP, depth level, offsets and limb darkening.
    q = lnZ(atmosphere+TLSE+GP) - lnZ(TLSE+GP). p_sb = P(q_sim <= q_obs | atmosphere) and
    p_b = P(q_sim <= q_obs | TLSE+GP null), each from nsim parametric simulations whose nuisance
    parameters are drawn from their posterior under that hypothesis. CLs = p_sb / p_b.
    The +1 correction makes both estimates non-zero, so CLs cannot fall below about 1/nsim."""
    t0 = time.time()
    p = Problem(spec["target"], spec["opts"])
    fm = p.forward(spec["mass"])
    E, _ = p.tlse_set(spec.get("tlse_m", 8))
    grid = p.gp_grid(*spec.get("grid", (8, 6)))
    n, lev = spec["nsim"], p.cfg["sig_level"] ** 2
    rng = np.random.default_rng(int(hashlib.sha256((spec["name"] + spec.get("salt", "")).encode()).hexdigest()[:12], 16))
    y = p.d["y"] + 0.5 * p.d["dy"]
    covs = [p.cov(s, l) for s, l, _ in grid]

    def prepare(M, extra):
        ch = [np.linalg.cholesky(c + extra) for c in covs]
        zm = [solve_triangular(L, M, lower=True) for L in ch]
        return dict(M=M, ch=ch, noise=[np.linalg.cholesky(c + extra - lev) for c in covs],
                    inv=[solve_triangular(L, np.eye(y.size), lower=True) for L in ch],
                    ld=[g[2] - np.log(np.diag(L)).sum() for g, L in zip(grid, ch)],
                    zm=zm, zm2=[0.5 * (z ** 2).sum(0)[:, None] for z in zm])

    def lnz(Y, m, table=False):
        out = np.empty(Y.shape[1])
        for a in range(0, Y.shape[1], 1000):
            B = Y[:, a:a + 1000]
            tab = np.empty((len(grid), m["M"].shape[1], B.shape[1]))
            for g in range(len(grid)):
                zy = m["inv"][g] @ B
                tab[g] = m["zm"][g].T @ zy
                tab[g] += m["ld"][g] - m["zm2"][g] - 0.5 * (zy ** 2).sum(0)[None, :]
            top = tab.max(axis=(0, 1))
            out[a:a + 1000] = top + np.log(np.exp(tab - top).sum(axis=(0, 1)))
        return (out, tab) if table else out

    def simulate(m, tab):
        w = np.exp(tab[:, :, 0] - tab[:, :, 0].max()).ravel()
        pick = rng.choice(w.size, n, p=w / w.sum())
        g, c = np.divmod(pick, m["M"].shape[1])
        Y = m["M"][:, c].copy()
        z = rng.standard_normal((y.size, n))
        for k in np.unique(g):
            Y[:, g == k] += m["noise"][k] @ z[:, g == k]
        return Y

    null = prepare(1e6 * p.white * (fm.W @ E), 0.0)
    z0, tab0 = lnz(y[:, None], null, True)
    Y0 = simulate(null, tab0)
    z00 = lnz(Y0, null)
    out = []
    for pt in spec["points"]:
        D = fm.depth(pt["T"], pt["logpc"], pt["lr"])
        sd = fm.sampling_sd(D)
        m = prepare(1e6 * (fm.W @ (D[:, None] * E)), sd[:, None] * sd[None, :] * p.samebin)
        z1, tab1 = lnz(y[:, None], m, True)
        qobs = float(z1[0] - z0[0])
        Y1 = simulate(m, tab1)
        q1, q0 = lnz(Y1, m) - lnz(Y1, null), lnz(Y0, m) - z00
        c1, c0 = int(np.sum(q1 <= qobs)), int(np.sum(q0 <= qobs))
        psb, pb = (1 + c1) / (n + 1.0), (1 + c0) / (n + 1.0)
        cls = min(1.0, psb / pb)
        qs, q0s = np.sort(q1), np.sort(q0)                 # power: how often the null would give CLs < 0.05
        cl0 = ((1 + np.searchsorted(qs, q0s, side="right")) / (n + 1.0)) / ((1 + np.arange(1, n + 1)) / (n + 1.0))
        X, _, mu = fm.mixing(pt["lr"])
        out.append(dict(pt, mu=float(mu), lnB_obs=qobs, n_sims=n, p_sb=psb, p_b=pb, CLs=cls,
                        CLs_mc_err=cls * math.sqrt((1 - psb) / (1 + c1) + (1 - pb) / (1 + c0)),
                        power_CLs_below_0p05_if_null=float(np.mean(cl0 < 0.05)),
                        expected_CLs_median_if_null=float(min(1.0, np.median(cl0))),
                        mixing_ratios={k: float(v) for k, v in X.items() if v > 1e-11},
                        amplitude_ppm=float(np.ptp(fm.W @ D) * 1e6), sampling_sd_median_ppm=float(np.median(sd))))
    return dict(kind="cls", name=spec["name"], group=spec["group"], target=spec["target"], mass=spec["mass"],
                opts=spec["opts"], n_data=int(p.n), points=out, seconds=time.time() - t0)


LG = math.log10
TEQ = {"L 98-59 d": 416.0, "TOI-1468 c": 338.1, "TOI-700 d": 268.8}
GV = ["jw01224-o001", "jw04098-o002"]
SOLAR = dict(H2O=LG(1e-3), CH4=LG(5e-4), NH3=LG(1.3e-4))        # log10 ratio to H2+He
METAL = dict(H2O=LG(0.10), CH4=LG(0.05), NH3=LG(0.013))
N2_GRID = [-12, -2, -1.5, -1.25, -1.1, -1, -0.85, -0.75, -0.5, -0.25, 0, 0.5, 1.0]
PC_GRID = [-6, -5, -4, -3, -2.5, -2, -1.75, -1.5, -1.25, -1, -0.75, -0.5, 0, 1]
NSIM_CASE, NSIM_SCAN = 20000, 4000


def diluted(r, x=None):
    """1 percent CH4 + 0.1 percent H2O (default), N2 at 10**r times H2+He, trace mixing ratios held fixed."""
    t = LG(1 + 10.0 ** r)
    return dict({k: v + t for k, v in (x or dict(CH4=-2.0, H2O=-3.0)).items()}, N2=r)


def at_mu(vmr, mu):
    """log10 ratios for given mole fractions with an H2+He and N2 background tuned to the wanted mu."""
    rest = 1.0 - sum(vmr.values())
    m = sum(v * MASS[k] for k, v in vmr.items())
    h = (m + rest * MASS["N2"] - mu) / (MASS["N2"] - MU_H2HE)
    require(0 < h < rest, "mean molecular weight out of reach")
    return dict({k: LG(v / h) for k, v in vmr.items()}, N2=LG((rest - h) / h))


def trace(gas, v):
    return {gas: LG(v / (1 - v))}


def keep(comp, target):
    return {k: v for k, v in comp.items() if k in TARGETS[target]["species"]}


def build_cases():
    """Formal CLs rows. The list was fixed before any of them was run, except the rows marked post=True,
    which locate the v3 boundary and were added after the first v3 results were seen."""
    c = []

    def add(cid, target, mass, text, logpc, lr, opacity="v3_ch4fixed", data="all", opts=None, role="formal"):
        o = dict(opts or {})
        if opacity != "v3_ch4fixed":
            o["opacity"] = opacity
        if data == "G395H V1+V2":
            o["visits"] = GV
        c.append(dict(name=cid, group=role, target=target, mass=mass, opts=o, nsim=NSIM_CASE, data=data,
                      points=[dict(label=text, T=TEQ[target], logpc=float(logpc), lr=lr)]))

    D, C, L = "TOI-700 d", "TOI-1468 c", "L 98-59 d"
    ch4 = "1% CH4 + 0.1% H2O, H2/He diluted by N2"
    sol, met = "solar H2O+CH4+NH3 in H2/He", "100x solar H2O+CH4+NH3 in H2/He"
    dry = "CH4-only solar (CH4/H2He = 5e-4)"
    for op in ("v2", "v3_ch4fixed"):
        add("toi700d_clear_1pct_ch4_mu4p34_" + op, D, 1.58, ch4, 1, diluted(-1.1), op)
        add("toi700d_clear_1pct_ch4_mu4p78_" + op, D, 1.58, ch4, 1, diluted(-1), op)
        add("toi700d_m2p4_clear_1pct_ch4_mu2p72_" + op, D, 2.4, ch4, 1, diluted(-2), op)
        add("toi700d_m2p4_clear_1pct_ch4_mu3p24_" + op, D, 2.4, ch4, 1, diluted(-1.5), op)
        add("toi700d_ch4only_solar_pc0p1bar_" + op, D, 1.58, dry, -1, keep(dict(CH4=SOLAR["CH4"]), D), op)
        add("toi700d_ch4only_solar_pc0p06bar_" + op, D, 1.58, dry, -1.25, keep(dict(CH4=SOLAR["CH4"]), D), op)
    add("toi700d_clear_solar_v3_ch4fixed", D, 1.58, sol, 1, SOLAR)
    add("toi700d_clear_100xsolar_v3_ch4fixed", D, 1.58, met, 1, METAL)
    for m, tag, s_ex, s_ok, h_ex, h_ok, r_ex, r_ok in ((4.1, "m4p1", (-3, "1mbar"), (-4, "0p1mbar"), (-4, "0p1mbar"), (-5, "0p01mbar"), (0, "15p2"), (0.5, "21p8")),
                                                     (6.64, "m6p64", (-2.5, "3mbar"), (-3, "1mbar"), (-3, "1mbar"), (-4, "0p1mbar"), (-0.25, "11p6"), (0, "15p2"))):
        for nm, comp, text, pcs in (("solar", SOLAR, sol, (s_ex, s_ok)), ("100xsolar", METAL, met, (h_ex, h_ok))):
            for pc, lab in pcs:
                add("toi1468c_%s_%s_pc%s_v3_ch4fixed" % (tag, nm, lab), C, m, text, pc, comp)
        for r, lab in (r_ex, r_ok):
            for op in ("v2", "v3_ch4fixed"):
                add("toi1468c_%s_clear_1pct_ch4_mu%s_%s" % (tag, lab, op), C, m, ch4, 1, diluted(r), op)
        add("toi1468c_%s_cloud1mbar_dms1em4_v3_ch4fixed" % tag, C, m, "DMS 1e-4 in H2/He", -3, trace("DMS", 1e-4))
    V = "G395H V1+V2"
    lsol = "solar H2O+CH4 in H2/He"
    add("l9859d_g395h_v1v2_solar_pc1em5bar", L, 1.64, lsol, -5, keep(SOLAR, L), data=V)
    add("l9859d_g395h_v1v2_solar_pc1em6bar", L, 1.64, lsol, -6, keep(SOLAR, L), data=V)
    for g in TARGETS[L]["species"]:
        for v, lab in ((1e-7, "1em7"), (1e-3, "1em3")):
            add("l9859d_g395h_v1v2_clear_h2he_%s_%s" % (g.lower(), lab), L, 1.64, "%s %.0e in H2/He" % (g, v), 1, trace(g, v), data=V)
    for mu, lab in ((12.0, "12"), (18.0, "18"), (28.0, "28")):
        add("l9859d_g395h_v1v2_clear_h2s_so2_1pct_mu" + lab, L, 1.64, "1% H2S + 1% SO2, H2/He diluted by N2", 1, at_mu(dict(H2S=1e-2, SO2=1e-2), mu), data=V)
    for cid, t, m, r in (("toi700d_clear_1pct_ch4_mu3p24_v3_ch4fixed", D, 1.58, -1.5), ("toi700d_clear_1pct_ch4_mu3p82_v3_ch4fixed", D, 1.58, -1.25),
                         ("toi700d_m2p4_clear_1pct_ch4_mu2p47_v3_ch4fixed", D, 2.4, -12), ("toi1468c_m6p64_clear_1pct_ch4_mu8p6_v3_ch4fixed", C, 6.64, -0.5)):
        add(cid, t, m, ch4, 1, diluted(r))
        c[-1]["post"] = True
    # Robustness of the headline rows. Not formal exclusions.
    rob = [("ld_all_mean", dict(ld="all_mean")), ("gp_wide", dict(gp_prior="wide"))]
    for op in ("v2", "v3_ch4fixed"):
        base = [q for q in c if q["name"] == "toi700d_clear_1pct_ch4_mu4p34_" + op][0]
        for nm, o in rob:
            c.append(dict(base, name=base["name"] + "|" + nm, group="robustness", opts=dict(base["opts"], **o)))
        c.append(dict(base, name=base["name"] + "|second_seed", group="robustness"))
        c.append(dict(base, name=base["name"] + "|finer_quadrature", group="robustness", tlse_m=9, grid=(12, 9), nsim=10000))
    base = [q for q in c if q["name"] == "toi700d_clear_1pct_ch4_mu4p34_v3_ch4fixed"][0]
    c.append(dict(base, name=base["name"] + "|gap_opacity_x1p94", group="robustness", opts=dict(opacity="v3_gap_x1p94")))
    for cid in ("l9859d_g395h_v1v2_clear_h2s_so2_1pct_mu12", "l9859d_g395h_v1v2_solar_pc1em5bar"):
        base = [q for q in c if q["name"] == cid][0]
        c.append(dict(base, name=cid + "|ld_per_bin_pass1", group="robustness", opts=dict(base["opts"], ld="per_bin")))
        c.append(dict(base, name=cid + "|gp_wide", group="robustness", opts=dict(base["opts"], gp_prior="wide")))
    base = [q for q in c if q["name"] == "toi1468c_m4p1_cloud1mbar_dms1em4_v3_ch4fixed"][0]
    c.append(dict(base, name=base["name"] + "|gp_wide", group="robustness", opts=dict(gp_prior="wide")))
    c.append(dict(base, name=base["name"] + "|no_soss_as_in_injection_audit", group="robustness", opts=dict(drop_inst=["SOSS"])))
    return c


def build_scans():
    s = []

    def add(name, target, mass, pts, opacity="v3_ch4fixed", visits=None):
        o = {} if opacity == "v3_ch4fixed" else dict(opacity=opacity)
        if visits:
            o["visits"] = visits
        s.append(dict(name=name, group="scan", target=target, mass=mass, opts=o, nsim=NSIM_SCAN,
                      points=[dict(label=a, T=TEQ[target], logpc=float(b), lr=x) for a, b, x in pts]))

    D, C, L = "TOI-700 d", "TOI-1468 c", "L 98-59 d"
    for op in ("v2", "v3_ch4fixed"):
        for t, m in ((D, 1.58), (D, 2.4), (C, 4.1), (C, 6.64)):
            add("mu_1pct_ch4|%s|%s|%s" % (t, m, op), t, m, [("1% CH4 + 0.1% H2O", 1, diluted(r)) for r in N2_GRID], op)
        add("cloud_ch4only_solar|%s|1.58|%s" % (D, op), D, 1.58, [("CH4-only solar", pc, dict(CH4=SOLAR["CH4"])) for pc in PC_GRID], op)
    for t, m, vis in ((D, 1.58, None), (C, 4.1, None), (C, 6.64, None), (L, 1.64, GV)):
        for nm, comp in (("solar", SOLAR), ("100xsolar", METAL)):
            add("cloud_%s|%s|%s" % (nm, t, m), t, m, [(nm, pc, keep(comp, t)) for pc in PC_GRID], visits=vis)
        for g in TARGETS[t]["species"]:
            add("clear_h2he_vmr_%s|%s|%s" % (g, t, m), t, m, [(g, 1, trace(g, 10.0 ** v)) for v in np.arange(-7.0, -0.4, 1.0)], visits=vis)
    for m in (4.1, 6.64):
        add("cloud1mbar_vmr_DMS|%s|%s" % (C, m), C, m, [("DMS", -3, trace("DMS", 10.0 ** v)) for v in np.arange(-7.0, -0.9, 1.0)])
    add("mu_1pct_h2s_1pct_so2|%s|1.64" % L, L, 1.64, [("1% H2S + 1% SO2", 1, at_mu(dict(H2S=1e-2, SO2=1e-2), mu)) for mu in (3.5, 5, 8, 12, 15, 18, 21, 24, 28)], visits=GV)
    return s


# ------------------------------------------------------------------------------ job list
PRIMARY = {"wasp39b": "WASP-39 b", "wasp39b_g395h_only": "WASP-39 b (G395H only)", "l9859d_joint": "L 98-59 d", "l9859d_v1": "L 98-59 d (Visit 1)",
           "l9859d_v2": "L 98-59 d (Visit 2)", "l9859d_v1v2": "L 98-59 d (V1+V2)", "toi1468c_m4p1": "TOI-1468 c",
           "toi1468c_m6p64": "TOI-1468 c (6.64 M_E)", "toi1468c_m4p1_v2": "TOI-1468 c (v2 CH4-gap sensitivity)",
           "toi700d": "TOI-700 d", "toi700d_v2": "TOI-700 d (v2 CH4-gap sensitivity)"}


def build_jobs():
    jobs = []

    def fam(tag, target, opts, mass, drops, seeds=(1, 2, 3), extra=(), loo_seeds=None):
        for sd in seeds:
            jobs.append(dict(tag=tag, model="full", target=target, opts=opts, mass=mass, seed=sd))
            for d in drops if sd in (loo_seeds or seeds) else []:
                dd = d if isinstance(d, list) else [d]
                jobs.append(dict(tag=tag, model="no_" + "+".join(dd), target=target, opts=opts, mass=mass, drop=dd, seed=sd))
        for m, kw in (("atm_without_tlse", dict(tlse=False)), ("clear_H2", dict(clear=True)), ("tlse_only_dynesty_check", dict(atm=False))):
            if m in extra:
                jobs.append(dict(tag=tag, model=m, target=target, opts=opts, mass=mass, seed=1, **kw))

    sp = {t: TARGETS[t]["species"] for t in TARGETS}
    W, L, C, D = "WASP-39 b", "L 98-59 d", "TOI-1468 c", "TOI-700 d"
    every = ("atm_without_tlse", "clear_H2", "tlse_only_dynesty_check")
    G = dict(visits=["jw01366-o003"])
    fam("wasp39b", W, {}, 89.31023, sp[W], (1, 2), every)
    fam("wasp39b_g395h_only", W, G, 89.31023, sp[W], (1, 2), loo_seeds=(1,))
    fam("wasp39b_widegp", W, dict(gp_prior="wide"), 89.31023, ["H2O", "CO2"], (1,))
    fam("wasp39b_v2", W, dict(opacity="v2"), 89.31023, ["H2O", "CO2"], (1,))
    sulf = sp[L] + [["H2S", "SO2"]]
    fam("l9859d_joint", L, {}, 1.64, sulf, extra=every)
    fam("l9859d_v1", L, dict(visits=GV[:1]), 1.64, sulf, loo_seeds=(1,))
    fam("l9859d_v2", L, dict(visits=GV[1:]), 1.64, sulf, loo_seeds=(1,))
    fam("l9859d_v1v2", L, dict(visits=GV), 1.64, sulf, loo_seeds=(1,))
    fam("l9859d_joint_ld_per_bin", L, dict(ld="per_bin"), 1.64, [["H2S", "SO2"]], (1,))
    fam("l9859d_v1v2_ld_per_bin", L, dict(visits=GV, ld="per_bin"), 1.64, [["H2S", "SO2"]], (1,))
    fam("l9859d_joint_widegp", L, dict(gp_prior="wide"), 1.64, [["H2S", "SO2"]], (1,))
    fam("toi1468c_m4p1", C, {}, 4.1, sp[C], extra=every)
    fam("toi1468c_m6p64", C, {}, 6.64, sp[C], loo_seeds=(1,))
    fam("toi1468c_m4p1_v2", C, dict(opacity="v2"), 4.1, ["H2O", "CH4", "NH3", "DMS"], loo_seeds=(1,))
    fam("toi1468c_widegp", C, dict(gp_prior="wide"), 4.1, ["CH4", "DMS"], (1,))
    fam("toi700d", D, {}, 1.58, sp[D], extra=every)
    fam("toi700d_v2", D, dict(opacity="v2"), 1.58, sp[D], loo_seeds=(1,))
    fam("toi700d_widegp", D, dict(gp_prior="wide"), 1.58, ["CH4"], (1,))
    fam("toi700d_ld_all_mean", D, dict(ld="all_mean"), 1.58, ["CH4"], (1,))
    return jobs


# --------------------------------------------------------------------------- validation
def self_test():
    """Numerical checks of the forward model, bins, noise model and evidence tools."""
    res = {}
    for target, mass in (("WASP-39 b", 89.31), ("TOI-1468 c", 4.1), ("TOI-700 d", 1.58)):
        p = Problem(target, {})
        fm = p.forward(mass)
        T = 0.5 * sum(TARGETS[target]["T"])
        lr = {s: -3.0 for s in fm.species}
        D = fm.depth(T, 1.0, lr)
        H = KB * T * fm.r0 ** 2 / (fm.GM * fm.mixing(lr)[2] * AMU)
        n = 200
        t0 = time.time()
        for _ in range(n):
            fm.depth(T, -2.0, lr)
        ms = 1e3 * (time.time() - t0) / n
        # cloud continuity: a tiny change in Pc must give a tiny change in depth
        grid = np.linspace(-6, 0.9, 400)
        lev = np.array([(fm.W @ fm.depth(T, x, lr)).mean() for x in grid])
        res[target] = dict(ppm_per_scale_height=2 * fm.r0 * H / fm.Rs ** 2 * 1e6, scale_height_km=H / 1e3,
                           clear_range_ppm=float(np.ptp(fm.W @ D) * 1e6), ms_per_model=ms,
                           max_cloud_step_ppm=float(np.abs(np.diff(lev)).max() * 1e6), nw=fm.nw, nbins=p.n)
    # analytic check: grey absorber gives r(tau=0.56) (Lecavelier des Etangs et al. 2008)
    p = Problem("TOI-1468 c", {})
    fm = p.forward(4.1)
    T, sig = 325.0, 1e-27
    save = fm.S.copy()
    fm.S[:] = 0
    fm.S[:, 0, :] = sig * S28
    d = float(np.mean(fm.depth(T, 1.0, {"H2O": 0.0})))
    X, xh, mu = fm.mixing({"H2O": 0.0})
    r = math.sqrt(d) * fm.Rs
    g = fm.GM / r ** 2
    H = KB * T / (mu * AMU * g)
    P = P0 * math.exp(-(1 / fm.r0 - 1 / r) * fm.GM * mu * AMU / (KB * T))
    tau = sig * X["H2O"] * P / (KB * T) * math.sqrt(2 * math.pi * r * H)
    fm.S = save
    res["grey_slant_tau_at_effective_radius"] = dict(value=tau, expected=0.561)
    # radiative transfer convergence against a direct fine integration (300 levels)
    lev = np.logspace(6, -3, 1200)
    mid = np.sqrt(lev[1:] * lev[:-1])
    rl = 1 / (1 / fm.r0 + KB * T / (fm.GM * mu * AMU) * np.log(lev / P0))
    ch = np.sqrt(np.clip(rl[None, :] ** 2 - rl[:, None] ** 2, 0, None))
    A = 1 - np.exp(-(2 * np.diff(ch, axis=1) * (sig * X["H2O"] * mid / (KB * T))[None, :]).sum(1))
    f = A * 2 * rl
    fine = (rl[0] ** 2 + np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(rl))) / fm.Rs ** 2
    res["layer_convergence_error_ppm"] = (d - fine) * 1e6
    res["tlse_zero_spot_max_dev"] = float(np.abs(fm.eps(0.0, 3000., 0.0, 3600.) - 1).max())
    res["lnb_to_sigma_5"] = lnb_to_sigma(5.0)
    return res


# ---------------------------------------------------------------------------- assembler
def read_runs(which):
    """Stored runs, one per key. Runs are deterministic, so a duplicate key is only a repeat."""
    out = {}
    with open(PARTIAL[which]) as fh:
        for x in fh:
            r = json.loads(x)
            out.setdefault(run_key(r), r)
    return list(out.values())


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (float, np.floating)):
        return float("%.6g" % o) if np.isfinite(o) else None
    return int(o) if isinstance(o, np.integer) else o


def mean_lnz(rows):
    """Mean ln Z over seeds, its error (larger of the reported and the seed-to-seed estimate), and the range."""
    z = np.array([r["lnZ"] for r in rows])
    rep_err = float(np.sqrt(np.mean([r["lnZ_err"] ** 2 for r in rows]) / z.size))
    sd = float(z.std(ddof=1) / math.sqrt(z.size)) if z.size > 1 else 0.0
    return float(z.mean()), max(rep_err, sd), float(np.ptp(z))


def cls_table(rows, group):
    order = {q["name"]: q for q in build_cases()}
    cov = {"v2": "HITRAN-verified v2; CH4 has zero opacity from 1.59 to 2.07 um", "v3_ch4fixed": "HITRAN-verified v3_ch4fixed; CH4 gap from 1.59 to 2.07 um repaired",
           "v3_gap_x1p94": "v3_ch4fixed with the repaired CH4 gap scaled by 1.94 to match the HITRAN line sum"}
    out = []
    done = {r["name"]: r for r in rows if r["group"] == group}
    for cid, q in order.items():
        if q["group"] != group:
            continue
        require(cid in done, "missing CLs run " + cid)
        r, a = done[cid], done[cid]["points"][0]
        named = re.search(r"_mu(\d+)(?:p(\d+))?", cid)
        if named:                                 # the name, the current definition and the stored run must agree
            want = float(named.group(1) + "." + (named.group(2) or "0"))
            require(abs(a["mu"] - want) < 0.06, "case name and mean molecular weight disagree: " + cid)
        require(all(abs(a["lr"][k] - v) < 1e-9 for k, v in q["points"][0]["lr"].items()) and r["mass"] == q["mass"], "stale CLs run " + cid)
        x = clean(dict(case_id=cid, target=r["target"], composition=a["label"], mass_earth=r["mass"], p_cloud_bar=10.0 ** a["logpc"], mu=a["mu"],
                       opacity_coverage=cov[r["opts"].get("opacity", "v3_ch4fixed")], n_sims=a["n_sims"], CLs=a["CLs"], p_sb=a["p_sb"], p_b=a["p_b"],
                       excluded_95=False, method="CLs_simulation", CLs_mc_err=a["CLs_mc_err"], added_after_first_results=bool(q.get("post")), lnB_obs_vs_tlse_gp=a["lnB_obs"],
                       power_CLs_below_0p05_if_null=a["power_CLs_below_0p05_if_null"], expected_CLs_median_if_null=a["expected_CLs_median_if_null"],
                       temperature_K=a["T"], clear=a["logpc"] >= 1.0, data=q["data"], mixing_ratios=a["mixing_ratios"], amplitude_ppm=a["amplitude_ppm"],
                       options=r["opts"]))
        x["excluded_95"] = bool(x["CLs"] < 0.05)
        x["status"] = ("excluded" if x["CLs"] + 2 * x["CLs_mc_err"] < 0.05 else "excluded_but_within_2_mc_errors_of_threshold") if x["excluded_95"] else "not_excluded_sensitivity_only"
        out.append(x)
    return out


def assemble():
    ev, cl = read_runs("evidence"), read_runs("cls")
    plan = {run_key(dict(j, kind="nested")) for j in build_jobs()}
    ev = [r for r in ev if r["kind"] == "flat" or run_key(r) in plan]
    lost = plan - {run_key(r) for r in ev}
    require(not lost, "missing evidence runs: %s" % sorted(map(str, lost))[:5])
    flat = {r["tag"]: r for r in ev if r["kind"] == "flat"}
    nest = {}
    for r in ev:
        if r["kind"] == "nested":
            nest.setdefault(r["tag"], {}).setdefault(r["model"], []).append(r)
    out = dict(pipeline="B (independent retrieval)", project="jwst-transmission-l98-59d-toi1468c-toi700d", script="ROUND_2/pipelineB_retrieval.py",
               implementation="independent_pipeline_B", created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
               independence="No Pipeline A script or product was opened by this pipeline.",
               sign_convention="lnB_X = lnZ(full) - lnZ(full without X). Positive favours the species.",
               sigma_convention="sigma_sqrt2lnB = sqrt(2 lnB), as in the frozen verifier. sigma_sellke uses the Sellke et al. (2001) bound. Both are 0 for lnB <= 0.")
    inputs = ["ROUND_1/pipelineB_spectra.json", "ROUND_0/target_ephemerides_and_priors.json", OPACITY["v2"], OPACITY["v3_ch4fixed"],
              "data/opacities/opacities_dms_dmds_nist.npz", "data/opacities/stellar_btsettl_templates.npz",
              "ROUND_2/pipelineB_aux/cia_exotransmit.npz", "ROUND_2/pipelineB_retrieval.py"]
    out["sha256"] = {p: hashlib.sha256(open(os.path.join(ROOT, p), "rb").read()).hexdigest() for p in inputs}
    out["cia_provenance"] = dict(source="Exo_Transmit Opac/opacCIA.dat interpolated to the opacity grid (copied from the Pass-1 Pipeline B auxiliary data)",
                                 source_sha256="eb55c4d2853983f7b424d9bfa31cb8dcac0383e0bc77e7d79920d996e4442ef6")
    out["priors"] = dict(log10_ratio_to_H2He=[LR_LO, LR_HI], log10_Pcloud_bar=LOGPC, f_spot=F_SPOT, f_facula=F_FAC, gp_amplitude_factor=GP_S,
                         gp_length_ln_wavelength=GP_L, soss_max_um=SOSS_MAX, miri_max_um=MIRI_MAX, targets=TARGETS)
    out["sampler"] = dict(code="dynesty static, multi-ellipsoid bounds, random walk", nlive=500, dlogz=0.05, maxcall=None)
    targets, cases, sd_dif = {}, {}, []
    for tag, m in nest.items():
        fl, full = flat[tag], m["full"]
        z, ez, span = mean_lnz(full)
        zt = fl["tlse_offsets_gp"]
        loo, detail = {}, {}
        for k, rows in m.items():
            if not k.startswith("no_"):
                continue
            s, (a, ea, sp) = k[3:], mean_lnz(rows)
            loo[s] = z - a
            sd = [r["savage_dickey_lnB"].get(s) for r in full]
            sd = float(np.mean(sd)) if None not in sd else None
            detail[s] = dict(lnB=z - a, lnB_err=math.hypot(ez, ea), sigma_sqrt2lnB=sigma_lab(z - a), sigma_sellke=lnb_to_sigma(z - a), lnZ_without=a, seed_range=sp,
                             savage_dickey_lnB=sd, **{q: full[0]["vmr"].get(s, {}).get(q) for q in ("log10_vmr_16_50_84", "log10_vmr_ul95_posterior")})
            if sd is not None and abs(z - a) < 3:
                sd_dif.append(abs(z - a - sd))
        e = dict(target=full[0]["target"], mass_earth=full[0]["mass"], options=full[0]["opts"], opacity=full[0]["opts"].get("opacity", "v3_ch4fixed"),
                 n_data=full[0]["n_data"], n_seeds=len(full), lnZ_flat_tlse_gp=zt, lnZ_full_atmo_tlse_gp=z, lnZ_full_err=ez, lnZ_full_seed_range=span,
                 lnZ_full_by_seed={str(r["seed"]): r["lnZ"] for r in full}, lnB_full_vs_tlse_gp=z - zt, sigma_sqrt2lnB_full_vs_tlse_gp=sigma_lab(z - zt),
                 species_loo=loo, species_loo_detail=detail, lnZ_flat_gp=fl["flat_offsets_gp"], lnZ_flat=fl["flat_offsets"], lnB_tlse_gp_vs_flat_gp=zt - fl["flat_offsets_gp"],
                 flat_chi2=fl["flat_chi2"], converged=bool(span < 1.0 and all(r["ess"] > 500 for r in full)), min_posterior_ess=min(r["ess"] for r in full),
                 best_chi2_with_sampling_error=full[0]["best_chi2_with_sampling_error"], posterior=full[0]["posterior"],
                 mu_quantiles_05_16_50_84_95=full[0]["mu_quantiles_05_16_50_84_95"], logPc_quantiles_05_50_95=full[0]["logPc_quantiles_05_50_95"])
        for a, b in (("atm_without_tlse", "lnZ_atm_without_tlse"), ("clear_H2", "lnZ_clear_H2_no_N2_no_cloud"), ("tlse_only_dynesty_check", "lnZ_flat_tlse_gp_dynesty_check")):
            if a in m:
                e[b] = m[a][0]["lnZ"]
        if tag in PRIMARY:
            p = Problem(full[0]["target"], full[0]["opts"])
            e["best_fit_spectrum"] = dict(wl_um=p.d["wl"].tolist(), depth_ppm=p.d["y"].tolist(), err_ppm=p.d["e"].tolist(), block=p.d["blk"].tolist(),
                                          model_ppm=full[0]["best_model_ppm"], residual_ppm=full[0]["best_residual_ppm"])
            targets[PRIMARY[tag]] = clean(e)
        else:
            cases[tag] = clean(e)
    for e in list(targets.values()) + list(cases.values()):        # differences of the stored (rounded) numbers
        e["lnB_full_vs_tlse_gp"] = round(e["lnZ_full_atmo_tlse_gp"] - e["lnZ_flat_tlse_gp"], 6)
    out["targets"] = {v: targets[v] for v in PRIMARY.values()}
    out["sensitivity_cases"] = cases
    out["calibrated_cls_exclusions"] = cls_table(cl, "formal")
    out["cls_robustness_not_formal_exclusions"] = cls_table(cl, "robustness")
    byid = {x["case_id"]: x for x in out["calibrated_cls_exclusions"]}
    pick = ("CLs", "CLs_mc_err", "p_sb", "p_b", "excluded_95", "lnB_obs_vs_tlse_gp", "amplitude_ppm", "power_CLs_below_0p05_if_null")
    out["ch4_gap_v2_vs_v3"] = {k[:-3]: dict(v2={a: byid[k][a] for a in pick}, v3_ch4fixed={a: byid[k[:-2] + "v3_ch4fixed"][a] for a in pick})
                               for k in byid if k.endswith("_v2")}
    out["cls_scans"] = {}
    for r in cl:
        if r["group"] == "scan":
            out["cls_scans"][r["name"]] = dict(target=r["target"], mass_earth=r["mass"], options=r["opts"], n_sims=r["points"][0]["n_sims"], points=[
                dict(composition=a["label"], p_cloud_bar=10.0 ** a["logpc"], mu=a["mu"], mixing_ratios=a["mixing_ratios"], lnB_obs=a["lnB_obs"], p_sb=a["p_sb"], p_b=a["p_b"],
                     CLs=a["CLs"], CLs_mc_err=a["CLs_mc_err"], excluded_95=bool(a["CLs"] < 0.05),
                     uninformative_null_simulations_do_not_reach_data=bool(a["p_b"] < 20.0 / a["n_sims"]), amplitude_ppm=a["amplitude_ppm"]) for a in r["points"]])
    out["validation"] = self_test()
    out["validation"]["lnB_nested_minus_savage_dickey"] = dict(n=len(sd_dif), median_abs=float(np.median(sd_dif)), max_abs=float(np.max(sd_dif)))
    with open(OUT, "w") as fh:
        json.dump(clean(out), fh, indent=1)
    print("wrote", os.path.basename(OUT), "targets", len(out["targets"]), "formal CLs rows", len(out["calibrated_cls_exclusions"]))
    return 0


# ------------------------------------------------------------------------------- driver
def _dispatch(item):
    kind, payload = item
    if kind == "nested":
        return dict(kind=kind, **nested_run(payload))
    if kind == "flat":
        return dict(kind=kind, tag=payload["tag"], **flat_evidences(payload["target"], payload["opts"], payload["mass"]))
    return cls_run(payload)


def run_key(r):
    return (r["kind"], r.get("tag") or r.get("name"), r.get("model"), r.get("seed"))


def main():
    if "--self-test" in sys.argv:
        print(json.dumps(self_test(), indent=1))
        return 0
    if "--assemble" in sys.argv:
        return assemble()
    which = "cls" if "--cls" in sys.argv else "evidence" if "--evidence" in sys.argv else None
    require(which is not None, "use --evidence, --cls, --assemble or --self-test")
    nproc = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4
    if which == "cls":
        items = [("cls", c) for c in build_cases() + build_scans()]
        cost = {"TOI-1468 c": 0, "L 98-59 d": 1, "TOI-700 d": 2}
        items.sort(key=lambda i: (i[1]["group"] == "scan", cost[i[1]["target"]]))
    else:
        jobs, flats = build_jobs(), {}
        for j in jobs:
            flats.setdefault(j["tag"], dict(tag=j["tag"], target=j["target"], opts=j["opts"], mass=j["mass"]))
        cost = {"WASP-39 b": 0, "TOI-1468 c": 1, "L 98-59 d": 2, "TOI-700 d": 3}
        items = [("flat", f) for f in flats.values()] + [("nested", j) for j in sorted(jobs, key=lambda j: cost[j["target"]])]
    done = set()
    if os.path.exists(PARTIAL[which]) and "--fresh" not in sys.argv:
        done = {run_key(r) for r in read_runs(which)}
    else:
        open(PARTIAL[which], "w").close()
    if "--only" in sys.argv:                   # comma-separated targets, to split the work over processes
        want = sys.argv[sys.argv.index("--only") + 1].split(",")
        items = [i for i in items if i[1]["target"] in want]
    todo = [i for i in items if run_key(dict(i[1], kind=i[0])) not in done]
    print("jobs", len(items), "to do", len(todo), flush=True)
    import multiprocessing as mp
    t0 = time.time()
    with mp.get_context("spawn").Pool(nproc, maxtasksperchild=6) as pool:
        for k, r in enumerate(pool.imap_unordered(_dispatch, todo)):
            with open(PARTIAL[which], "a") as fh:
                fh.write(json.dumps(r) + "\n")
            val = r["lnZ"] if "lnZ" in r else r["points"][0]["CLs"] if r["kind"] == "cls" else r["tlse_offsets_gp"]
            print(k + 1, round(time.time() - t0), r["kind"], r.get("tag") or r.get("name"), r.get("model"), round(val, 4), round(r.get("seconds") or 0), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
