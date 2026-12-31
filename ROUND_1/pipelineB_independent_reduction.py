#!/usr/bin/env python3
"""
Round 1, Pipeline B: independent light-curve reduction.

Inputs : data/cubes/*.npz and ROUND_0/target_ephemerides_and_priors.json. The sulfur template
         test alone also reads data/opacities/opacities_hitran_verified_v3_ch4fixed.npz.
Outputs: ROUND_1/pipelineB_spectra.json
No code, number, or intermediate product from Pipeline A is read or imported.

Changes from the Pass-1 Pipeline B script (same author model, same numerical core):
  a. jw01366-o001 (WASP-39 b SOSS) is reduced here for the first time in Pipeline B, jointly
     with jw01366-o003 (shared a/Rs and b), so all nine usable visits are covered.
  b. The G-star limb-darkening prior centres are extended below 2.9 um for that visit.
  c. depth_summary labels every quoted depth by its estimator (white-light or spectral median,
     geometry free or fixed, transit time free or fixed). Pass 1 mixed these labels.

Method summary
  1. Transit: quadratic limb darkening, circular orbit. The occulted flux is the
     1-D radial integral of I(r) * 2 r * phi(r), with phi the half angle of the
     annulus covered by the planet, using Gauss-Legendre nodes after a cosine
     map that removes the square-root end-point singularities.
  2. Channels: cube good_ch flags plus an independent step / telegraph-noise test.
     Per-channel temporal outliers are replaced, channels are combined with
     inverse-variance weights.
  3. Each light curve is fitted SIMULTANEOUSLY for transit and systematics:
     polynomial, trace shift / width regressors, tilt step (WASP-39 b), and
     exponential ramp (MIRI). No common-mode division is used anywhere.
  4. Errors: per-bin residual scatter times the Pont et al. (2006) time-averaging
     beta factor. A Matern-3/2 Gaussian-process fit is run as a second estimate.
"""
import os
import multiprocessing as mp

_NT = "4" if mp.current_process().name == "MainProcess" else "1"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = _NT

import datetime
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist

ROOT = Path(__file__).resolve().parent.parent
CUBES = ROOT / "data" / "cubes"
PRIORS = json.loads((ROOT / "ROUND_0" / "target_ephemerides_and_priors.json").read_text())["planets"]
OUT_JSON = ROOT / "ROUND_1" / "pipelineB_spectra.json"
PPM = 1e6


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


# ----------------------------------------------------------------------------
# 1. Transit model
# ----------------------------------------------------------------------------
_X, _W = np.polynomial.legendre.leggauss(48)
_TH = 0.5 * np.pi * (_X + 1.0)
_MAP = 0.5 * (1.0 - np.cos(_TH))
_MW = 0.5 * np.sin(_TH) * 0.5 * np.pi * _W


def occulted(z, k):
    """Return (A0, A1, A2): disc-normalised occulted integrals of 1, (1-mu), (1-mu)^2."""
    z = np.abs(np.asarray(z, float))
    k = abs(float(k))
    out = np.zeros((3, z.size))
    idx = np.where(z < 1.0 + k)[0]
    if idx.size == 0:
        return out
    zz = np.maximum(z[idx], 1e-9)[:, None]

    def add(lo, hi, full):
        d = hi - lo
        r = lo + d * _MAP
        w = d * _MW
        if full:
            phi = np.pi
        else:
            c = (r * r + zz * zz - k * k) / (2.0 * np.maximum(r, 1e-15) * zz)
            phi = np.arccos(np.clip(c, -1.0, 1.0))
        g = 1.0 - np.sqrt(np.clip(1.0 - r * r, 0.0, None))
        base = 2.0 * r * phi * w / np.pi
        out[0, idx] += base.sum(1)
        out[1, idx] += (base * g).sum(1)
        out[2, idx] += (base * g * g).sum(1)

    add(np.abs(zz - k), np.minimum(1.0, zz + k), False)
    inner = np.clip(k - zz, 0.0, None)
    if np.any(inner > 0):
        add(np.zeros_like(zz), inner, True)
    return out


def transit_from_occ(o, u1, u2):
    return 1.0 - (o[0] - u1 * o[1] - u2 * o[2]) / (1.0 - u1 / 3.0 - u2 / 6.0)


def proj_sep(t, t0, per, a, b):
    ph = 2.0 * np.pi * (t - t0) / per
    z = np.sqrt((a * np.sin(ph)) ** 2 + (b * np.cos(ph)) ** 2)
    return np.where(np.cos(ph) > 0, z, 99.0)


def transit(t, t0, per, a, b, k, u1, u2):
    return transit_from_occ(occulted(proj_sep(t, t0, per, a, b), k), u1, u2)


def eclipse_visibility(t, tc, per, a, b, k):
    """Visible fraction of a uniform planet disc passing behind the star (1 out of eclipse)."""
    return 1.0 - occulted(proj_sep(t, tc, per, a, b), k)[0] / k**2


# Approximate quadratic limb-darkening prior centres. NOT a table look-up: the CDS
# tables were unreachable, so these are round-number values for M3-M4 V and G8 V
# photospheres, always used with a Gaussian width of LD_SIG in white-light fits.
LD_SIG = 0.10
LD_NODES = {
    "M": ([0.65, 0.90, 1.25, 1.65, 2.2, 3.6, 4.5, 8.0, 12.0],
          [0.35, 0.22, 0.14, 0.12, 0.10, 0.07, 0.06, 0.04, 0.03],
          [0.30, 0.30, 0.27, 0.27, 0.24, 0.18, 0.15, 0.10, 0.07]),
    "G": ([0.65, 0.85, 1.0, 1.25, 1.65, 2.2, 2.9, 3.6, 4.5, 5.2],
          [0.42, 0.30, 0.25, 0.20, 0.12, 0.10, 0.10, 0.08, 0.07, 0.06],
          [0.25, 0.26, 0.27, 0.28, 0.29, 0.24, 0.18, 0.16, 0.13, 0.12]),
}


def ld_centre(kind, wl):
    x, u1, u2 = LD_NODES[kind]
    lw = np.log(wl)
    return float(np.interp(lw, np.log(x), u1)), float(np.interp(lw, np.log(x), u2))


# ----------------------------------------------------------------------------
# 2. Visit definitions and cube handling
# ----------------------------------------------------------------------------
G395 = {"NRS1_ord-1": np.linspace(2.88, 3.72, 11), "NRS2_ord-1": np.linspace(3.82, 5.18, 18)}
G395F = {"NRS1_ord-1": np.linspace(2.88, 3.72, 22), "NRS2_ord-1": np.linspace(3.82, 5.18, 35)}
SOSS = {"NIS_ord1": np.concatenate([np.arange(0.85, 2.751, 0.1), [2.83]]), "NIS_ord2": np.array([0.65, 0.75, 0.85])}
SOSSF = {"NIS_ord1": np.concatenate([np.arange(0.85, 2.451, 0.05), [2.55, 2.65, 2.75]]), "NIS_ord2": np.array([0.65, 0.75, 0.85])}
VISITS = {
    "jw01366-o001": dict(planet="WASP-39 b", star="G", bins=SOSSF),
    "jw01366-o003": dict(planet="WASP-39 b", star="G", bins=G395F, tilt=(4.6, 5.0)),
    "jw01224-o001": dict(planet="L 98-59 d", star="M", bins=G395),
    "jw04098-o002": dict(planet="L 98-59 d", star="M", bins=G395),
    "jw01201-o311": dict(planet="L 98-59 d", star="M", bins=SOSS),
    "jw03557-o007": dict(planet="TOI-1468 c", star="M", bins=SOSS),
    "jw03557-o008": dict(planet="TOI-1468 c", star="M", bins=G395),
    "jw03557-o009": dict(planet="TOI-1468 c", star="M", bins={"MIRIMAGE_ord1": np.arange(5.0, 12.01, 0.5)},
                         ramp=True, trim_h=0.25, eclipse="TOI-1468 b"),
    "jw06193-o001": dict(planet="TOI-700 d", star="M", bins=SOSS, rts=True),
}
# White-light geometry groups. SOSS order 2 is never used to set geometry.
GROUPS = {
    "WASP-39 b": ["jw01366-o001", "jw01366-o003"],
    "L 98-59 d": ["jw01224-o001", "jw04098-o002", "jw01201-o311"],
    "TOI-1468 c": ["jw03557-o007", "jw03557-o008", "jw03557-o009"],
    "TOI-700 d": ["jw06193-o001"],
}
A_PRIOR_FRAC = {"WASP-39 b": 0.10, "L 98-59 d": 0.05, "TOI-1468 c": 0.10, "TOI-700 d": 0.05}


def load_cube(obs):
    fs = sorted(CUBES.glob(obs + "*.npz"))
    require(len(fs) == 1, "expected exactly one cube for " + obs)
    d = np.load(fs[0], allow_pickle=False)
    dets = sorted({k.split("__")[0] for k in d.files if "__" in k})
    cube = {}
    for q in dets:
        cube[q] = dict(t=d[q + "__time_bjd"].astype(float), w=d[q + "__wave"], F=d[q + "__flux"].astype(float),
                       g=d[q + "__good_ch"].copy())
    return cube


def step_statistic(D, s, n):
    """Largest significance of a mean change between adjacent n-integration windows."""
    c = np.vstack([np.zeros(D.shape[1]), np.cumsum(np.clip(D, -8 * s, 8 * s), 0)])
    i = np.arange(n, len(D) - n + 1)
    return (np.abs((c[i + n] - c[i]) - (c[i] - c[i - n])) / n / (s * np.sqrt(2.0 / n))).max(0)


def prepare(q, cfg):
    """Clean one detector/order. Returns normalised channel light curves, weights, trace regressors."""
    t, w, F, g = q["t"], q["w"], q["F"], q["g"]
    frac = np.isfinite(F).mean(0)
    g = g & (frac > 0.9)
    F, w = F[:, g], w[g]
    med = np.nanmedian(F, 0)
    N = F / med
    W = np.nanmedian(N, 1)
    D = N / W[:, None] - 1.0
    s = 1.4826 * np.nanmedian(np.abs(np.diff(D, axis=0)), 0) / np.sqrt(2)
    loc = median_filter(np.nan_to_num(D), size=(15, 1), mode="nearest")
    bad = ~np.isfinite(D) | (np.abs(D - loc) > 5 * s)
    n_rep = int(bad.sum())
    D = np.where(bad, loc, D)
    keep = np.ones(w.size, bool)
    if not cfg.get("ramp") and not cfg.get("tilt"):
        z = np.maximum(step_statistic(D, s, len(t) // 12), step_statistic(D, s, len(t) // 24))
        hit = z > 6.0
        if cfg.get("rts"):
            hit = np.convolve(hit, np.ones(3), "same") > 0
        keep = ~hit
    info = dict(n_channels_cube_good=int(g.sum()), n_channels_masked_step_or_rts=int((~keep).sum()),
                masked_wavelength_um=[round(float(x), 4) for x in w[~keep]], n_pixel_outliers_replaced=n_rep)
    D, w, s, W0, med = D[:, keep], w[keep], s[keep], W, med[keep]
    N = (1.0 + D) * W0[:, None]
    # Trace shift and width proxies: project the high-pass filtered, white-normalised spectra
    # on the first and second derivatives of the template (blind to an achromatic depth).
    hp = lambda x, ax=-1: x - uniform_filter1d(x, 41, axis=ax)
    d1 = np.gradient(med)
    M = np.vstack([hp(med), hp(d1), hp(np.gradient(d1))]).T
    R = hp((1.0 + D) * med, 1)
    c = np.linalg.lstsq(M, R.T, rcond=None)[0]
    nsm = max(3, int(round(8.0 / (np.median(np.diff(t)) * 1440))))
    reg = []
    for row in (c[1], c[2]):
        x = uniform_filter1d(median_filter(row, 5, mode="nearest"), nsm, mode="nearest")
        reg.append((x - x.mean()) / max(x.std(), 1e-30))
    return dict(t=t, w=w, N=N, wt=1.0 / s**2, reg=reg, info=info)


def bin_lc(p, lo, hi):
    m = (p["w"] >= lo) & (p["w"] < hi)
    if m.sum() < 5:
        return None, None, int(m.sum())
    wt = p["wt"][m]
    f = (p["N"][:, m] * wt).sum(1) / wt.sum()
    return f / np.median(f), float((p["w"][m] * wt).sum() / wt.sum()), int(m.sum())


# ----------------------------------------------------------------------------
# 3. Light-curve fitting (Levenberg-Marquardt, linear systematics solved jointly)
# ----------------------------------------------------------------------------
class LC:
    """One light curve with its systematics basis X (multiplies the astrophysical signal)."""

    def __init__(self, name, visit, t, f, X, planet, u0, ramp=False, ecl=None):
        self.name, self.visit, self.t, self.f, self.X = name, visit, t, f, X
        self.per = PRIORS[planet]["pl_orbper"]
        self.u0, self.ramp, self.ecl = u0, ramp, ecl
        self.ukey = name  # limb-darkening key: shared by repeat visits in the same detector
        self.hard = np.ones(t.size, bool)  # permanent mask for baseline-truncation tests
        self.ok = self.hard.copy()
        self.sig = 1.4826 * np.median(np.abs(np.diff(f))) / np.sqrt(2) / 0.954
        self.chol = None
        self.beta = 1.0

    def signal(self, p):
        s = transit(self.t, p["t0:" + self.visit], self.per, p["a"], p["b"], p["k:" + self.name],
                    p["u1:" + self.ukey], p["u2:" + self.ukey])
        if self.ecl is not None:
            s = s + p["fp:" + self.name] * self.ecl
        return s

    def basis(self, p):
        if not self.ramp:
            return self.X
        h = (self.t - self.t[0]) * 24.0
        return np.column_stack([self.X, np.exp(-h / np.exp(p["lt:" + self.name]))])

    def whiten(self, y):
        if self.chol is not None:
            return solve_triangular(self.chol, y[self.ok], lower=True, check_finite=False)
        return y[self.ok] / self.sig


def make_basis(t, order, regs=(), extra=()):
    x = (t - t.mean()) / (t[-1] - t[0]) * 2
    return np.column_stack([x**i for i in range(order + 1)] + list(regs) + list(extra))


def fit(lcs, p, free, priors, niter=40):
    """Joint LM fit. p: dict of start values, free: names to fit, priors: name -> (mu, sig)."""
    p = dict(p)
    steps = {"t0": 2e-5, "a": 2e-3, "b": 1e-4, "k": 1e-5, "u1": 1e-3, "u2": 1e-3, "fp": 1e-6, "lt": 1e-3}
    ncs = [lc.basis(p).shape[1] for lc in lcs]
    off = np.concatenate([[0], np.cumsum(ncs)]) + len(free)

    def solve_c(pp):
        """Conditional linear coefficients and residual chi2 (incl. priors)."""
        cs, c2 = [], 0.0
        for lc in lcs:
            A = lc.whiten(lc.basis(pp) * lc.signal(pp)[:, None])
            y = lc.whiten(lc.f)
            c = np.linalg.lstsq(A, y, rcond=None)[0]
            cs.append(c)
            c2 += float(((y - A @ c) ** 2).sum())
        for n, (mu, sg) in priors.items():
            if n in free:
                c2 += ((pp[n] - mu) / sg) ** 2
        return cs, c2

    cs, c2 = solve_c(p)
    lam, H = 1e-3, None
    for _ in range(niter):
        npar = off[-1]
        H, G = np.zeros((npar, npar)), np.zeros(npar)
        for i, lc in enumerate(lcs):
            S, B = lc.signal(p), lc.basis(p)
            base = B @ cs[i]
            names = [n for n in free if (":" not in n) or n.split(":", 1)[1] in (lc.name, lc.visit, lc.ukey)]
            cols = []
            for n in names:
                h = steps[n.split(":")[0]]
                q1, q2 = dict(p), dict(p)
                q1[n] += h
                q2[n] -= h
                if n.startswith("lt"):
                    cols.append(((lc.basis(q1) - lc.basis(q2)) @ cs[i]) / (2 * h) * S)
                else:
                    cols.append((lc.signal(q1) - lc.signal(q2)) / (2 * h) * base)
            J = lc.whiten(np.column_stack(cols + [B * S[:, None]]))
            r = lc.whiten(lc.f - base * S)
            ix = np.array([free.index(n) for n in names] + list(range(off[i], off[i + 1])), int)
            H[np.ix_(ix, ix)] += J.T @ J
            G[ix] += J.T @ r
        for n, (mu, sg) in priors.items():
            if n in free:
                j = free.index(n)
                H[j, j] += 1.0 / sg**2
                G[j] += (mu - p[n]) / sg**2
        dg = np.sqrt(np.diag(H))
        done = False
        for _try in range(12):
            dx = np.linalg.solve(H / np.outer(dg, dg) + lam * np.eye(npar), G / dg) / dg
            q = dict(p)
            for j, n in enumerate(free):
                q[n] = p[n] + dx[j]
            sane = all(q[n] > 0 for n in free if n[0] in "ak") and (("b" not in free) or 0 <= q["b"] < 1.05)
            if sane:
                csn, c2n = solve_c(q)
                if c2n <= c2 + 1e-9:
                    done = c2 - c2n < 1e-4
                    p, cs, c2, lam = q, csn, c2n, lam / 10
                    break
            lam *= 10
        else:
            break
        if done:
            break
    dg = np.sqrt(np.diag(H))
    cov = np.linalg.inv(H / np.outer(dg, dg)) / np.outer(dg, dg)
    err = {n: float(np.sqrt(cov[j, j])) for j, n in enumerate(free)}
    res = [lc.f - (lc.basis(p) @ c) * lc.signal(p) for lc, c in zip(lcs, cs)]
    return dict(p=p, err=err, cov=cov, free=free, res=res, chi2=c2, cs=cs, npar=off[-1])


def pont_beta(res, t, ok):
    """Time-averaging red-noise factor: mean over 5 to 30 min bins of rms_N / white expectation."""
    r = res[ok]
    dt = np.median(np.diff(t)) * 1440
    s1 = r.std()
    vals, curve = [], {}
    for m in (5, 8, 12, 16, 20, 25, 30):
        n = max(1, int(round(m / dt)))
        M = r.size // n
        if M < 5:
            continue
        b = r[: M * n].reshape(M, n).mean(1)
        rat = b.std(ddof=1) / (s1 / np.sqrt(n) * np.sqrt(M / (M - 1.0)))
        vals.append(rat)
        curve[str(m)] = round(float(rat), 3)
    return max(1.0, float(np.mean(vals))), curve


def red_amplitude(res, t, ok, minutes):
    """Correlated rms left after subtracting the white expectation at one bin size (ppm),
    then the measured binned rms and the white expectation."""
    r = res[ok]
    n = max(1, int(round(minutes / (np.median(np.diff(t)) * 1440))))
    M = r.size // n
    m, w = r[: M * n].reshape(M, n).mean(1).std(ddof=1), r.std() / np.sqrt(n)
    return PPM * float(np.sqrt(max(0.0, m**2 - w**2))), PPM * float(m), PPM * float(w)


def refine(lcs, p, free, priors, rounds=3):
    """Fit, 4-sigma clip on residuals, rescale to the residual rms, inflate by beta, refit."""
    r = fit(lcs, p, free, priors)
    for _ in range(rounds):
        for lc, e in zip(lcs, r["res"]):
            loc = e - median_filter(e, 31, mode="nearest")
            s = 1.4826 * np.median(np.abs(loc[lc.ok]))
            lc.ok = lc.hard & (np.abs(loc) < 4 * s)
            lc.sig = e[lc.ok].std(ddof=lc.X.shape[1] + 1)
        r = fit(lcs, r["p"], free, priors)
    r["white_err"] = dict(r["err"])
    r["bic"] = r["chi2"] + r["npar"] * np.log(sum(lc.ok.sum() for lc in lcs))
    for lc, e in zip(lcs, r["res"]):
        lc.rms = float(e[lc.ok].std())
        lc.beta, lc.beta_curve = pont_beta(e, lc.t, lc.ok)
        lc.sig = lc.rms * lc.beta
    r2 = fit(lcs, r["p"], free, priors)
    r2["white_err"], r2["bic"] = r["white_err"], r["bic"]
    return r2


# Matern-3/2 GP ---------------------------------------------------------------
def matern(dt, amp, tau):
    x = np.sqrt(3.0) * dt / tau
    return amp**2 * (1 + x) * np.exp(-x)


def rebin_lc(lc, n):
    """Average a clipped light curve in groups of n integrations for dense GP algebra."""
    ok, m = lc.ok, lc.t.size // n
    rs = lambda y: np.where(ok, y, np.nan)[: m * n].reshape(m, n)
    good = np.isfinite(rs(lc.f)).sum(1) >= max(1, n // 2)
    av = lambda y: np.nanmean(rs(y)[good], 1)
    X = np.column_stack([av(lc.X[:, j]) for j in range(lc.X.shape[1])])
    e = None if lc.ecl is None else av(lc.ecl)
    q = LC(lc.name, lc.visit, av(lc.t), av(lc.f), X, "WASP-39 b", lc.u0, lc.ramp, e)
    q.per, q.ukey = lc.per, lc.ukey
    return q


def gp_fit(lc, p, free, priors, tau_min=None, nmax=420):
    """GP-marginalised fit. Hyper-parameters by maximum marginal likelihood on the
    linearised model (all model columns projected with wide priors), then GLS refit."""
    n = max(1, int(np.ceil(lc.t.size / nmax)))
    q = rebin_lc(lc, n)
    r = fit([q], p, free, priors)
    S, B = q.signal(r["p"]), q.basis(r["p"])
    pk = dict(r["p"])
    pk["k:" + q.name] *= 1.01
    A = np.column_stack([B * S[:, None], q.signal(pk) - S])
    A = A / np.linalg.norm(A, axis=0)
    dt = np.abs(q.t[:, None] - q.t[None, :]) * 1440.0
    s0 = np.std(np.diff(q.f)) / np.sqrt(2)
    e = r["res"][0]

    def nll(x, tau_fix=None):
        ls, la = x[0], x[1]
        tau = tau_fix if tau_fix else np.exp(x[2])
        if not (-3 < ls < 3 and -7 < la < 2.5 and 0.7 < tau < 90.0):
            return 1e12
        C = matern(dt, s0 * np.exp(la), tau) + np.eye(q.t.size) * (s0 * np.exp(ls)) ** 2
        try:
            L = cholesky(C, lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return 1e12
        y = solve_triangular(L, e, lower=True, check_finite=False)
        Z = solve_triangular(L, A, lower=True, check_finite=False)
        M = Z.T @ Z
        v = Z.T @ y
        return 0.5 * (y @ y - v @ np.linalg.solve(M, v)) + np.log(np.diag(L)).sum() + 0.5 * np.linalg.slogdet(M)[1]

    if tau_min is None:
        best = min((minimize(nll, [0.0, -1.0, np.log(t0)], method="Nelder-Mead",
                             options=dict(xatol=0.02, fatol=0.02, maxiter=150)) for t0 in (1.5, 6.0, 25.0)), key=lambda o: o.fun)
        tau = float(np.exp(best.x[2]))
    else:
        tau = tau_min
        best = min((minimize(lambda x: nll(x, tau), [0.0, a0], method="Nelder-Mead",
                             options=dict(xatol=0.03, fatol=0.03, maxiter=80)) for a0 in (-1.0, -4.0)), key=lambda o: o.fun)
    null = minimize(lambda x: nll([x[0], -6.9], 10.0), [0.0], method="Nelder-Mead", options=dict(xatol=0.02, fatol=0.02))
    amp, sw = s0 * np.exp(best.x[1]), s0 * np.exp(best.x[0])
    if null.fun <= best.fun:  # a white model is at least as likely: use it
        best, amp, sw = null, s0 * np.exp(-6.9), s0 * np.exp(null.x[0])
    q.chol = cholesky(matern(dt, amp, tau) + np.eye(q.t.size) * sw**2, lower=True)
    g = fit([q], r["p"], free, priors)
    kn = "k:" + q.name
    return dict(depth_ppm=PPM * g["p"][kn] ** 2, err_ppm=PPM * 2 * g["p"][kn] * g["err"][kn], amp_ppm=PPM * amp,
                tau_min=tau, dlnL_vs_white=float(null.fun - best.fun))


# ----------------------------------------------------------------------------
# 4. Visit-level drivers
# ----------------------------------------------------------------------------
REG_SETS = {"p1": (1, ()), "p2": (2, ()), "p1_xy": (1, (0, 1)), "p2_xy": (2, (0, 1))}
_PREP = {}


def get_prep(obs):
    if obs not in _PREP:
        cfg = VISITS[obs]
        out = {}
        for q, cube in load_cube(obs).items():
            if q in cfg["bins"]:
                d = prepare(cube, cfg)
                if cfg.get("trim_h"):
                    m = (d["t"] - d["t"][0]) * 24 >= cfg["trim_h"]
                    d["t"], d["N"], d["reg"] = d["t"][m], d["N"][m], [x[m] for x in d["reg"]]
                out[q] = d
        _PREP[obs] = out
    return _PREP[obs]


def tilt_index(d, cfg):
    h = (d["t"] - d["t"][0]) * 24
    f = np.median(d["N"], 1)
    i = np.where((h > cfg["tilt"][0]) & (h < cfg["tilt"][1]))[0]
    j = max(i, key=lambda x: abs(np.median(f[x:x + 6]) - np.median(f[x - 6:x])))
    return int(j)


def eclipse_curve(t, planet, shift_min=0.0):
    e = PRIORS[planet]
    n = np.round((t.mean() - e["pl_tranmid"]) / e["pl_orbper"] - 0.5)
    ltt = 2 * e["pl_ratdor"] * e["st_rad"] * 695700.0 / 299792.458 / 86400.0
    tc = e["pl_tranmid"] + (n + 0.5) * e["pl_orbper"] + ltt + shift_min / 1440.0
    return eclipse_visibility(t, tc, e["pl_orbper"], e["pl_ratdor"], e["pl_imppar"], e["pl_ratror"]), tc


def blackbody_eclipse(planet, wl_um, redistribution):
    """Blackbody planet/star flux ratio. redistribution: 'max' = zero-albedo, no heat transport
    (T = Teq (8/3)^0.25); 'full' = uniform Teq."""
    e = PRIORS[planet]
    tp = e["pl_eqt"] * ((8.0 / 3.0) ** 0.25 if redistribution == "max" else 1.0)
    return e["pl_ratror"] ** 2 * np.expm1(14387.77 / (wl_um * e["st_teff"])) / np.expm1(14387.77 / (wl_um * tp))


def build_lc(obs, det, lo, hi, regset, eclipse=True, ecl_shift=0.0, order=None):
    cfg = VISITS[obs]
    d = get_prep(obs)[det]
    f, wl, nch = bin_lc(d, lo, hi)
    if f is None:
        return None, None, nch
    o, rg = REG_SETS[regset]
    extra = []
    if cfg.get("tilt"):
        j = tilt_index(d, cfg)
        extra = [(np.arange(d["t"].size) >= j).astype(float)]
    X = make_basis(d["t"], o if order is None else order, [d["reg"][i] for i in rg], extra)
    ecl = eclipse_curve(d["t"], cfg["eclipse"], ecl_shift)[0] if (cfg.get("eclipse") and eclipse) else None
    name = "%s|%s|%.4f" % (obs, det, lo)
    lc = LC(name, obs, d["t"], f, X, cfg["planet"], ld_centre(cfg["star"], wl), cfg.get("ramp", False), ecl)
    return lc, wl, nch


def t0_guess(obs, t):
    e = PRIORS[VISITS[obs]["planet"]]
    n = np.round((t.mean() - e["pl_tranmid"]) / e["pl_orbper"])
    return e["pl_tranmid"] + n * e["pl_orbper"], int(n), float(np.hypot(n * e["pl_orbpererr1"], e["pl_tranmiderr1"]))


def lc_params(lc, e, free_ld=True):
    n, un = lc.name, lc.ukey
    p = {"k:" + n: e["pl_ratror"], "u1:" + un: lc.u0[0], "u2:" + un: lc.u0[1]}
    free = ["k:" + n]
    pri = {}
    if free_ld:
        free += ["u1:" + un, "u2:" + un]
        pri = {"u1:" + un: (lc.u0[0], LD_SIG), "u2:" + un: (lc.u0[1], LD_SIG)}
    if lc.ecl is not None:
        p["fp:" + n] = 1e-4
        free.append("fp:" + n)
    if lc.ramp:
        p["lt:" + n] = np.log(0.5)
        free.append("lt:" + n)
        pri["lt:" + n] = (np.log(0.5), 1.0)
    return p, free, pri


def white_group(planet, regsets, eclipse=True, ecl_shift=0.0, visits=None):
    """Joint white-light fit of all visits of a planet: shared a/Rs and b, one t0 per visit."""
    e = PRIORS[planet]
    lcs = []
    p = {"a": e["pl_ratdor"], "b": e["pl_imppar"]}
    free, pri = ["a", "b"], {"a": (e["pl_ratdor"], A_PRIOR_FRAC[planet] * e["pl_ratdor"])}
    for obs in visits or GROUPS[planet]:
        dets = [q for q in get_prep(obs) if q != "NIS_ord2"]
        for q in dets:
            edges = VISITS[obs]["bins"][q]
            lc, wl, _ = build_lc(obs, q, edges[0], edges[-1], regsets[(obs, q)], eclipse, ecl_shift)
            lc.det = q
            if planet == "L 98-59 d" and q.startswith("NRS"):
                lc.ukey = "L98-G395H-" + q
            a1, a2, a3 = lc_params(lc, e)
            p.update(a1)
            free += [n for n in a2 if n not in free]
            pri.update(a3)
            lcs.append(lc)
        t = get_prep(obs)[dets[0]]["t"]
        tn = "t0:" + obs
        g0 = t0_guess(obs, t)[0]
        # Coarse start: scan the mid-time on the most precise light curve of the visit.
        lc = min((x for x in lcs if x.visit == obs), key=lambda x: x.sig)
        best = None
        for sh in np.arange(-28, 29, 2.0) / 1440:
            q1 = dict(p)
            q1[tn] = g0 + sh
            A = lc.basis(q1) * lc.signal(q1)[:, None]
            rr = lc.f - A @ np.linalg.lstsq(A, lc.f, rcond=None)[0]
            v = np.median(np.abs(rr))
            if best is None or v < best[0]:
                best = (v, q1[tn])
        p[tn] = best[1]
        free.append(tn)
    return refine(lcs, p, free, pri), lcs


def choose_regsets(planet):
    """BIC choice of systematics basis per detector, sharing one basis for repeat G395H visits."""
    out, table = {}, {}
    for obs in GROUPS[planet]:
        for q in get_prep(obs):
            if q == "NIS_ord2":
                continue
            b = {}
            for rs in REG_SETS:
                if VISITS[obs].get("ramp") and rs.startswith("p2"):
                    continue
                r, _ = _single_white(planet, obs, q, rs)
                b[rs] = r["bic"]
            table[obs + "|" + q] = {k: round(v - min(b.values()), 1) for k, v in b.items()}
            out[(obs, q)] = min(b, key=b.get)
        if "NIS_ord2" in get_prep(obs):
            out[(obs, "NIS_ord2")] = out[(obs, "NIS_ord1")]
    if planet == "L 98-59 d":
        for q in ("NRS1_ord-1", "NRS2_ord-1"):
            tot = {rs: sum(table[o + "|" + q][rs] for o in ("jw01224-o001", "jw04098-o002")) for rs in REG_SETS}
            for o in ("jw01224-o001", "jw04098-o002"):
                out[(o, q)] = min(tot, key=tot.get)
    return out, table


def _single_white(planet, obs, det, rs):
    e = PRIORS[planet]
    edges = VISITS[obs]["bins"][det]
    lc, _, _ = build_lc(obs, det, edges[0], edges[-1], rs)
    p, free, pri = lc_params(lc, e)
    p.update(a=e["pl_ratdor"], b=e["pl_imppar"])
    g0 = t0_guess(obs, lc.t)[0]
    best = None
    for sh in np.arange(-28, 29, 2.0) / 1440:
        p["t0:" + obs] = g0 + sh
        A = lc.basis(p) * lc.signal(p)[:, None]
        v = np.median(np.abs(lc.f - A @ np.linalg.lstsq(A, lc.f, rcond=None)[0]))
        if best is None or v < best[0]:
            best = (v, g0 + sh)
    p["t0:" + obs] = best[1]
    free += ["a", "b", "t0:" + obs]
    # Fixed clipping scale for a fair BIC: sigma from point-to-point scatter.
    pri["a"] = (e["pl_ratdor"], A_PRIOR_FRAC[planet] * e["pl_ratdor"])
    r = fit([lc], p, free, pri)
    for _ in range(2):
        x = r["res"][0]
        loc = x - median_filter(x, 31, mode="nearest")
        lc.ok = np.abs(loc) < 4 * 1.4826 * np.median(np.abs(loc))
        g = lc.f[lc.ok]
        lc.sig = np.std(np.diff(g)) / np.sqrt(2)
        r = fit([lc], r["p"], free, pri)
    r["bic"] = r["chi2"] + r["npar"] * np.log(lc.ok.sum())
    return r, lc


def spectrum(obs, regsets, geom, det, free_ld=False, eclipse=True, ecl_shift=0.0, gp_tau=None, edges=None, order=None,
             ld_shift=(0.0, 0.0), hard=None, fp_model=None):
    """Fit every wavelength bin independently with white-light geometry fixed."""
    cfg = VISITS[obs]
    e = PRIORS[cfg["planet"]]
    rows = []
    edges = cfg["bins"][det] if edges is None else edges
    for lo, hi in zip(edges[:-1], edges[1:]):
        lc, wl, nch = build_lc(obs, det, lo, hi, regsets[(obs, det)], eclipse, ecl_shift, order)
        if lc is None:
            continue
        lc.u0 = (lc.u0[0] + ld_shift[0], lc.u0[1] + ld_shift[1])
        if hard is not None:
            lc.hard, lc.ok = hard.copy(), hard.copy()
        p, free, pri = lc_params(lc, e, free_ld)
        p.update(a=geom["a"], b=geom["b"])
        p["t0:" + obs] = geom["t0:" + obs]
        if fp_model is not None:
            p["fp:" + lc.name] = blackbody_eclipse(cfg["eclipse"], wl, fp_model)
            free.remove("fp:" + lc.name)
        r = refine([lc], p, free, pri, rounds=2)
        kn = "k:" + lc.name
        k, ek = r["p"][kn], r["err"][kn]
        row = dict(wl_lo_um=round(float(lo), 4), wl_hi_um=round(float(hi), 4), wl_eff_um=round(wl, 4), n_channels=nch,
                   depth_ppm=PPM * k * k, err_ppm=PPM * 2 * k * ek, err_white_only_ppm=PPM * 2 * k * r["white_err"][kn],
                   beta=lc.beta, rms_ppm=PPM * lc.rms, u1=r["p"]["u1:" + lc.name], u2=r["p"]["u2:" + lc.name],
                   n_clipped=int((~lc.ok).sum()),
                   red16_ppm=red_amplitude(r["res"][0], lc.t, lc.ok, 16.0)[0])
        if lc.ecl is not None:
            row["eclipse_b_ppm"] = PPM * r["p"]["fp:" + lc.name]
            row["eclipse_b_err_ppm"] = PPM * r["err"].get("fp:" + lc.name, 0.0)
            row["chi2_whitened"] = r["chi2"]
        if gp_tau is not None:
            g = gp_fit(lc, r["p"], free, pri, tau_min=gp_tau)
            row.update(gp_depth_ppm=g["depth_ppm"], gp_err_ppm=g["err_ppm"], gp_amp_ppm=g["amp_ppm"])
        rows.append(row)
    return rows


def rnd(o):
    """Round floats for JSON and convert numpy types."""
    if isinstance(o, dict):
        return {str(k): rnd(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, np.ndarray)):
        return [rnd(v) for v in o]
    if isinstance(o, T0):
        return round(float(o), 7)
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (float, np.floating)):
        return float("%.8g" % o) if np.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    return o


def task_white(planet):
    """Joint white-light solution of one planet, with ablations."""
    rs, table = choose_regsets(planet)
    r, lcs = white_group(planet, rs)
    p, err = r["p"], r["err"]
    out = dict(planet=planet, bic_table=table, regset={o + "|" + q: v for (o, q), v in rs.items()},
               a_over_rs=[p["a"], err["a"]], b=[p["b"], err["b"]], visits={})
    for obs in GROUPS[planet]:
        g, n, sg = t0_guess(obs, next(x for x in lcs if x.visit == obs).t)
        tn = "t0:" + obs
        v = dict(t0_bjd_tdb=T0(p[tn]), t0_err_min=1440 * err[tn], o_minus_c_min=1440 * (p[tn] - g),
                 ephemeris_sigma_min=1440 * sg, epoch=n, detectors={}, forensics={})
        for q, d in get_prep(obs).items():
            v["forensics"][q] = d["info"]
        for lc, res in zip(lcs, r["res"]):
            if lc.visit != obs:
                continue
            kn = "k:" + lc.name
            gfree, gpri = [kn], {}
            if lc.ecl is not None:
                gfree += ["fp:" + lc.name, "lt:" + lc.name]
                gpri = {"lt:" + lc.name: (np.log(0.5), 1.0)}
            fx = dict(p)
            if planet != "WASP-39 b":  # there the data measure limb darkening, so keep the fitted values
                fx["u1:" + lc.ukey], fx["u2:" + lc.ukey] = lc.u0
            f1 = fit([lc], fx, gfree, gpri)
            gp = gp_fit(lc, fx, gfree, gpri)
            v["detectors"][lc.det] = dict(
                depth_ppm=PPM * p[kn] ** 2, err_ppm=2 * PPM * p[kn] * err[kn], rp_over_rs=[p[kn], err[kn]],
                depth_fixed_geometry_ld_ppm=PPM * f1["p"][kn] ** 2,
                err_fixed_geometry_ld_ppm=2 * PPM * f1["p"][kn] * f1["err"][kn],
                u1=[p["u1:" + lc.ukey], err["u1:" + lc.ukey]], u2=[p["u2:" + lc.ukey], err["u2:" + lc.ukey]],
                rms_ppm=PPM * lc.rms, beta=lc.beta, beta_curve=lc.beta_curve,
                red16_ppm=red_amplitude(res, lc.t, lc.ok, 16.0), gp_white=gp, n_int=int(lc.t.size),
                cadence_s=86400 * float(np.median(np.diff(lc.t))), n_clipped=int((~lc.ok).sum()))
            if lc.ecl is not None:
                v["detectors"][lc.det].update(eclipse_b_ppm=[PPM * p["fp:" + lc.name], PPM * err["fp:" + lc.name]],
                                              ramp_tau_h=float(np.exp(p["lt:" + lc.name])))
        out["visits"][obs] = v
    # Systematics-basis ablation of the white depths (whole joint fit repeated).
    out["white_ablation_ppm"] = {}
    for q in REG_SETS:
        alt = {k: (q.replace("p2", "p1") if VISITS[k[0]].get("ramp") else q) for k in rs}
        ra, la = white_group(planet, alt)
        out["white_ablation_ppm"][q] = {
            x.visit + "|" + x.det: [PPM * ra["p"]["k:" + x.name] ** 2,
                                    2 * PPM * ra["p"]["k:" + x.name] * ra["err"]["k:" + x.name]] for x in la}
    if planet == "TOI-1468 c":
        out["eclipse_deblending"] = white_eclipse_test(rs, r, lcs)
    if planet == "L 98-59 d":
        out["step_scan"] = {o: step_scan(next(x for x in lcs if x.visit == o and x.det == "NRS1_ord-1"), p)
                            for o in ("jw01224-o001", "jw04098-o002")}
    if planet == "TOI-700 d":
        # Same noise statistics without the trace-shift and width regressors.
        r1, l1 = white_group(planet, {k: "p1" for k in rs})
        lc = l1[0]
        fx = dict(r1["p"])
        fx["u1:" + lc.ukey], fx["u2:" + lc.ukey] = lc.u0
        out["noise_p1"] = dict(red16_ppm=red_amplitude(r1["res"][0], lc.t, lc.ok, 16.0), beta=lc.beta, rms_ppm=PPM * lc.rms,
                               gp=gp_fit(lc, fx, ["k:" + lc.name], {}))
    geom = {k: v for k, v in p.items() if k in ("a", "b") or k.startswith("t0")}
    return out, rs, geom


class T0(float):
    """BJD kept at full precision in the JSON (rnd would cut it to 8 digits)."""


def step_scan(lc, p):
    """Add one free step to the NRS1 baseline at every trial time and report the best one."""
    S = lc.signal(p)
    pk = dict(p)
    kn = "k:" + lc.name
    pk[kn] *= 1.005
    dk = (lc.signal(pk) - S) / (PPM * (pk[kn] ** 2 - p[kn] ** 2))
    h = (lc.t - lc.t[0]) * 24
    base = np.column_stack([lc.X * S[:, None], dk])[lc.ok] / lc.sig
    y = lc.f[lc.ok] / lc.sig

    def go(A):
        nrm = np.linalg.norm(A, axis=0)
        c = np.linalg.lstsq(A / nrm, y, rcond=None)[0] / nrm
        return float(((y - A @ c) ** 2).sum()), c

    c0, k0 = go(base)
    best = (0.0, 0.0, 0.0, 0.0)
    for x in np.arange(0.1, h[-1] - 0.1, 0.05):
        c1, k1 = go(np.column_stack([base, ((h > x) * S)[lc.ok] / lc.sig]))
        if c0 - c1 > best[0]:
            best = (c0 - c1, float(x), float(PPM * k1[-1]), float(k1[-2] - k0[-1]))
    return dict(best_delta_chi2_red_noise_scaled=best[0], step_time_h=best[1], step_ppm=best[2], depth_change_ppm=best[3])


def white_eclipse_test(rs, r0, l0):
    """Transit_c + eclipse_b against transit_c only, in MIRI white light."""
    lc = next(x for x in l0 if x.ecl is not None)
    n = lc.name
    pr = {"lt:" + n: (np.log(0.5), 1.0)}
    fx = dict(r0["p"])
    fx["u1:" + n], fx["u2:" + n] = lc.u0
    tn = "t0:" + lc.visit
    e, tc = lc.ecl, eclipse_curve(lc.t, "TOI-1468 b")[1]
    eb = PRIORS["TOI-1468 b"]
    sg = float(np.hypot((tc - eb["pl_tranmid"]) / eb["pl_orbper"] * eb["pl_orbpererr1"], eb["pl_tranmiderr1"]))
    cv = transit(lc.t, fx[tn], lc.per, fx["a"], fx["b"], fx["k:" + n], 0.0, 0.0) < 1 - 1e-9
    ev = e < 1 - 1e-9
    start = load_cube(lc.visit)["MIRIMAGE_ord1"]["t"][0]
    hr = lambda x: float(24 * (x - start))
    out = dict(eclipse_mid_bjd_tdb=T0(tc), eclipse_time_sigma_min=1440 * sg, eclipse_mid_h_after_start=hr(tc),
               eclipse_window_h_after_start=[hr(lc.t[ev][0]), hr(lc.t[ev][-1])],
               transit_c_window_h_after_start=[hr(lc.t[cv][0]), hr(lc.t[cv][-1])],
               fraction_of_eclipse_inside_c_transit=float((ev & cv).sum() / ev.sum()))

    def go(ecl, free_t0=True, trim=0.0, quad=False):
        lc.ecl = ecl
        ok, X0 = lc.ok.copy(), lc.X
        if trim:
            lc.ok = ok & ((lc.t - lc.t[0]) * 24 > trim)
        if quad:
            x = (lc.t - lc.t.mean()) / (lc.t[-1] - lc.t[0]) * 2
            lc.X = np.column_stack([X0, x**2])
        fr = ["k:" + n, "lt:" + n] + ([tn] if free_t0 else []) + (["fp:" + n] if ecl is not None else [])
        f = fit([lc], fx, fr, pr)
        k = f["p"]["k:" + n]
        d = dict(depth_c_ppm=PPM * k * k, err_ppm=2 * PPM * k * f["err"]["k:" + n], chi2=f["chi2"],
                 t0_shift_min=1440 * (f["p"][tn] - r0["p"][tn]))
        if ecl is not None:
            d["eclipse_b_ppm"], d["eclipse_b_err_ppm"] = PPM * f["p"]["fp:" + n], PPM * f["err"]["fp:" + n]
        lc.X, lc.ok = X0, ok
        return d

    out["joint"], out["transit_only"] = go(e), go(None)
    j, t = out["joint"], out["transit_only"]
    out["depth_shift_joint_minus_transit_only_ppm"] = j["depth_c_ppm"] - t["depth_c_ppm"]
    out["delta_chi2_red_noise_scaled"] = t["chi2"] - j["chi2"]
    out["delta_bic_red_noise_scaled"] = out["delta_chi2_red_noise_scaled"] - np.log(lc.ok.sum())
    out["fixed_t0"] = dict(joint=go(e, False), transit_only=go(None, False))
    wl = float(np.average(get_prep(lc.visit)["MIRIMAGE_ord1"]["w"], weights=get_prep(lc.visit)["MIRIMAGE_ord1"]["wt"]))
    out["white_effective_wavelength_um"], out["blackbody"] = wl, {}
    lc.ecl = e
    for nm in ("max", "full"):
        q = dict(fx)
        q["fp:" + n] = blackbody_eclipse("TOI-1468 b", wl, nm)
        f = fit([lc], q, ["k:" + n, "lt:" + n, tn], pr)
        dep = PPM * f["p"]["k:" + n] ** 2
        out["blackbody"][nm] = dict(eclipse_b_ppm=PPM * q["fp:" + n], depth_c_ppm=dep, chi2=f["chi2"],
                                    err_ppm=2 * PPM * f["p"]["k:" + n] * f["err"]["k:" + n],
                                    shift_vs_transit_only_ppm=dep - t["depth_c_ppm"])
        g = fit([lc], q, ["k:" + n, "lt:" + n], pr)
        dep = PPM * g["p"]["k:" + n] ** 2
        out["blackbody"][nm]["fixed_t0"] = dict(depth_c_ppm=dep, err_ppm=2 * PPM * g["p"]["k:" + n] * g["err"]["k:" + n], chi2=g["chi2"],
                                                shift_vs_transit_only_ppm=dep - out["fixed_t0"]["transit_only"]["depth_c_ppm"])
    out["ramp_variants"] = {}
    for nm, kw in (("trim_extra_0.25h", dict(trim=0.25)), ("trim_extra_0.5h", dict(trim=0.5)),
                   ("ramp_plus_quadratic", dict(quad=True))):
        a, b = go(e, **kw), go(None, **kw)
        out["ramp_variants"][nm] = dict(joint=a, transit_only=b, shift_ppm=a["depth_c_ppm"] - b["depth_c_ppm"])
    out["eclipse_time_scan"] = []
    for sh in (-15, -10, -5, 0, 5, 10, 15):
        a = go(eclipse_curve(lc.t, "TOI-1468 b", sh)[0])
        out["eclipse_time_scan"].append(dict(shift_min=sh, eclipse_b_ppm=a["eclipse_b_ppm"], err=a["eclipse_b_err_ppm"],
                                             depth_c_ppm=a["depth_c_ppm"], chi2_minus_transit_only=a["chi2"] - t["chi2"]))
    lc.ecl = e
    r1, _ = white_group("TOI-1468 c", rs, eclipse=False)
    out["full_joint_fit_shift_ppm"] = PPM * (r0["p"]["k:" + n] ** 2 - r1["p"]["k:" + n] ** 2)
    return out


def task_spec(a):
    """Spectrum of one detector: primary, GP, basis ablations, limb-darkening sensitivity."""
    obs, det, rs, geom, tau, tbase = a
    fl = VISITS[obs]["planet"] == "WASP-39 b"
    kw = dict(regsets=rs, geom=geom, det=det, free_ld=fl)
    rows = spectrum(obs, gp_tau=tau, **kw)
    for q in REG_SETS:
        if VISITS[obs].get("ramp") and q.startswith("p2"):
            continue
        alt = spectrum(obs, **{**kw, "regsets": {(obs, det): q}})
        for x, y in zip(rows, alt):
            x["depth_" + q + "_ppm"], x["err_" + q + "_ppm"] = y["depth_ppm"], y["err_ppm"]
    if not fl:
        for sh, nm in (((0.1, 0.0), "u1"), ((0.0, 0.1), "u2")):
            alt = spectrum(obs, ld_shift=sh, **kw)
            for x, y in zip(rows, alt):
                x["ddepth_%s_plus0p1_ppm" % nm] = y["depth_ppm"] - x["depth_ppm"]
    if VISITS[obs].get("eclipse"):
        alt = spectrum(obs, eclipse=False, **kw)
        for x, y in zip(rows, alt):
            x["depth_transit_only_ppm"], x["err_transit_only_ppm"] = y["depth_ppm"], y["err_ppm"]
            x["deblend_shift_ppm"] = x["depth_ppm"] - y["depth_ppm"]
        for nm in ("max", "full"):
            alt2 = spectrum(obs, fp_model=nm, **kw)
            for x, y, z in zip(rows, alt, alt2):
                x["eclipse_b_blackbody_%s_ppm" % nm] = z["eclipse_b_ppm"]
                x["depth_blackbody_%s_ppm" % nm], x["err_blackbody_%s_ppm" % nm] = z["depth_ppm"], z["err_ppm"]
                x["deblend_shift_blackbody_%s_ppm" % nm] = z["depth_ppm"] - y["depth_ppm"]
    if VISITS[obs]["planet"] == "L 98-59 d" and det.startswith("NRS"):
        e = PRIORS["L 98-59 d"]
        alt = spectrum(obs, **{**kw, "geom": {**geom, "a": e["pl_ratdor"], "b": e["pl_imppar"]}})
        for x, y in zip(rows, alt):
            x["depth_archive_geometry_ppm"], x["err_archive_geometry_ppm"] = y["depth_ppm"], y["err_ppm"]
    if tbase is not None:
        t = get_prep(obs)[det]["t"]
        alt = spectrum(obs, hard=(t - geom["t0:" + obs]) > tbase, **kw)
        for x, y in zip(rows, alt):
            x["depth_truncated_baseline_ppm"], x["err_truncated_baseline_ppm"] = y["depth_ppm"], y["err_ppm"]
    return obs, det, rows


def bad_soss_forensics(geom):
    """jw04098-o001: how much stellar flux and transit signal is left in this cube? dip > 0 is a transit."""
    a, b = load_cube("jw01201-o311")["NIS_ord1"], load_cube("jw04098-o001")["NIS_ord1"]
    out = dict(flux_ratio_to_jw01201_o311={}, transit_test={})
    for lo, hi in ((0.85, 1.25), (1.25, 1.65), (1.65, 2.05), (2.05, 2.45), (2.45, 2.65)):
        ma, mb = (x["g"] & (x["w"] >= lo) & (x["w"] < hi) for x in (a, b))
        out["flux_ratio_to_jw01201_o311"]["%.2f-%.2f" % (lo, hi)] = float(
            np.nanmedian(b["F"][:, mb]) / np.nanmedian(a["F"][:, ma]))
    t = b["t"]
    g = t0_guess("jw01201-o311", t)[0]
    per = PRIORS["L 98-59 d"]["pl_orbper"]
    for lo, hi in ((1.25, 1.65), (2.05, 2.45), (0.85, 2.65)):
        m = b["g"] & (b["w"] >= lo) & (b["w"] < hi)
        f = np.nansum(b["F"][:, m], 1)
        f = f / np.median(f)
        S = transit(t, g, per, geom["a"], geom["b"], 0.045, 0.12, 0.27) - 1.0
        X = np.column_stack([make_basis(t, 1), S / -S.min()])
        r = f - X @ np.linalg.lstsq(X, f, rcond=None)[0]
        c = np.linalg.lstsq(X, f, rcond=None)[0]
        be = pont_beta(r, t, np.ones(t.size, bool))[0]
        er = r.std() * be * np.sqrt(np.linalg.inv(X.T @ X)[-1, -1])
        out["transit_test"]["%.2f-%.2f" % (lo, hi)] = dict(
            dip_ppm=PPM * c[-1], err_ppm=PPM * er, rms_ppm=PPM * r.std(), beta=be, expected_dip_ppm=PPM * float(-S.min()))
    return out


def bad_channel_test():
    """Channels rejected inside the NRS1 band, and their leverage on a plain-sum white light curve."""
    out = {}
    sc = lambda y: PPM * float(1.4826 * np.median(np.abs(np.diff(y / np.median(y)))) / np.sqrt(2))
    for obs in ("jw03557-o008", "jw01224-o001", "jw04098-o002", "jw01366-o003"):
        c = load_cube(obs)["NRS1_ord-1"]
        F, w, g = c["F"], c["w"], c["g"]
        band = (w >= 2.86) & (w <= 3.72)
        good = np.where(band & g)[0]
        rows = []
        for i in np.where(band & ~g)[0]:
            near = good[np.argsort(np.abs(good - i))[:16]]
            x = F[:, i]
            if not np.isfinite(x).any():
                rows.append(dict(wl_um=round(float(w[i]), 5), finite_fraction=0.0))
                continue
            rows.append(dict(wl_um=round(float(w[i]), 5), finite_fraction=float(np.isfinite(x).mean()),
                             flux_over_neighbours=float(np.nanmedian(x) / np.nanmedian(F[:, near])),
                             scatter_over_neighbours=float(np.nanstd(np.diff(x)) / np.nanmedian(
                                 np.nanstd(np.diff(F[:, near], axis=0), axis=0)))))
        out[obs] = dict(n_rejected=len(rows), rejected=rows, white_p2p_masked_ppm=sc(np.nansum(F[:, band & g], 1)),
                        white_p2p_unmasked_ppm=sc(np.nansum(F[:, band], 1)))
    return out


# ----------------------------------------------------------------------------
# 5. Statistics
# ----------------------------------------------------------------------------
def wmean(x, s):
    w = 1 / np.asarray(s) ** 2
    return float((np.asarray(x) * w).sum() / w.sum()), float(1 / np.sqrt(w.sum()))


def col(rows, k):
    return np.array([r[k] for r in rows], float)


def band_mean(rows, lo, hi, dk="depth_ppm", ek="err_ppm"):
    m = [r for r in rows if r["wl_lo_um"] >= lo - 0.005 and r["wl_hi_um"] <= hi + 0.005]
    require(len(m) > 0, "empty band")
    return wmean(col(m, dk), col(m, ek))


DEPTH_LABELS = {
    "white_light_free_geometry_free_ld_free_time": "White-light fit with a/Rs, b, limb darkening and t0 free, joint over the visits of the planet.",
    "white_light_fixed_geometry_fixed_ld_fixed_time": "White-light fit of the depth with a/Rs, b, limb darkening and t0 held at the joint solution "
        "(limb darkening at the prior centres, except WASP-39 b at its fitted values).",
    "spectral_median": "Unweighted median of the per-bin depths (geometry and t0 fixed). NOT a white-light depth. err is 1.2533 times the "
        "error of the weighted mean and treats bins as independent.",
    "spectral_weighted_mean": "Inverse-variance mean of the same per-bin depths, bins treated as independent.",
    "miri": "MIRI white light with a/Rs, b and limb darkening fixed. fixed_time holds t0 of planet c at the joint TOI-1468 c solution; "
        "free_time refits t0. The planet b eclipse is absent (transit_only), a fixed blackbody (full or max redistribution bound), "
        "or free (free_eclipse). The default MIRI per-bin depth_ppm column is fixed_time with a free eclipse."}


def depth_summary(whites, spec):
    """Every quoted broadband depth, labelled by estimator. Values in ppm as [depth, error]."""
    out = {}
    for w in whites.values():
        for obs, v in w["visits"].items():
            out[obs] = {}
            for q, rows in spec[obs].items():
                ok = [r for r in rows if not (q == "NIS_ord1" and r["wl_hi_um"] > 2.451)]
                mean = wmean(col(ok, "depth_ppm"), col(ok, "err_ppm"))
                e = dict(planet=w["planet"], n_bins=len(ok), range_um=[ok[0]["wl_lo_um"], ok[-1]["wl_hi_um"]],
                         spectral_median=[float(np.median(col(ok, "depth_ppm"))), 1.2533 * mean[1]], spectral_weighted_mean=list(mean))
                d = v["detectors"].get(q)
                if d is not None:
                    e["white_light_free_geometry_free_ld_free_time"] = [d["depth_ppm"], d["err_ppm"]]
                    e["white_light_fixed_geometry_fixed_ld_fixed_time"] = [d["depth_fixed_geometry_ld_ppm"], d["err_fixed_geometry_ld_ppm"]]
                if VISITS[obs].get("eclipse"):
                    for nm in ("transit_only", "blackbody_full", "blackbody_max"):
                        x, s = col(rows, "depth_" + nm + "_ppm"), col(rows, "err_" + nm + "_ppm")
                        e["spectral_median_fixed_time_" + nm] = [float(np.median(x)), 1.2533 * wmean(x, s)[1]]
                    z = w["eclipse_deblending"]
                    e["miri_white_light"] = dict(
                        free_time=dict(transit_only=z["transit_only"], free_eclipse=z["joint"],
                                       **{"blackbody_" + k: {a: b for a, b in y.items() if a != "fixed_t0"} for k, y in z["blackbody"].items()}),
                        fixed_time=dict(transit_only=z["fixed_t0"]["transit_only"], free_eclipse=z["fixed_t0"]["joint"],
                                        **{"blackbody_" + k: y["fixed_t0"] for k, y in z["blackbody"].items()}))
                out[obs][q] = e
    return dict(labels=DEPTH_LABELS, visits=out)


def flat_test(rows, dk="depth_ppm", ek="err_ppm"):
    d, s = col(rows, dk), col(rows, ek)
    c = float((((d - wmean(d, s)[0]) / s) ** 2).sum())
    return [c, len(d) - 1, float(chi2_dist.sf(c, len(d) - 1))]


def sulfur_templates(rows):
    """Isothermal-annulus shapes in scale heights at 400 K and 10 mbar, grey floor at 0.1 bar."""
    z = np.load(ROOT / "data" / "opacities" / "opacities_hitran_verified_v3_ch4fixed.npz")
    it, ip = int(np.argmin(abs(z["T_grid_K"] - 400))), int(np.argmin(abs(z["P_grid_Pa"] - 1e3)))
    w = z["wave_um"]
    out = {}
    for nm, mix in (("H2S", {"H2S": 0.1}), ("SO2", {"SO2": 0.1}), ("H2S+SO2", {"H2S": 0.1, "SO2": 0.1})):
        s = 1.2e-31 + sum(x * z["sigma_%s_m2" % m][:, ip, it].astype(float) for m, x in mix.items())
        out[nm] = np.array([np.log(s[(w >= r["wl_lo_um"]) & (w < r["wl_hi_um"])]).mean() for r in rows])
    return out


def compare_l98(spec, dk1="depth_ppm", ek1="err_ppm", dk2=None, ek2=None):
    """All Visit 1 against Visit 2 statistics for one choice of depth columns."""
    dk2, ek2 = dk2 or dk1, ek2 or ek1
    dets = ("NRS1_ord-1", "NRS2_ord-1")
    A, B = [sum((spec[o][q] for q in dets), []) for o in ("jw01224-o001", "jw04098-o002")]
    d1, s1, d2, s2 = col(A, dk1), col(A, ek1), col(B, dk2), col(B, ek2)
    det = np.concatenate([np.full(len(spec["jw01224-o001"][q]), i) for i, q in enumerate(dets)])
    D, S = d2 - d1, np.hypot(s1, s2)
    v = dict(n_bins=len(D), mean_difference_v2_minus_v1_ppm=wmean(D, S))
    c = float(((D / S) ** 2).sum())
    v["difference_chi2_vs_zero"] = [c, len(D), float(chi2_dist.sf(c, len(D)))]
    v["offset_v2_minus_v1_ppm"] = {q: wmean(D[det == i], S[det == i]) for i, q in enumerate(dets)}

    def two_level(d, s):
        x = sum(float((((d[det == i] - wmean(d[det == i], s[det == i])[0]) / s[det == i]) ** 2).sum()) for i in (0, 1))
        return [x, len(d) - 2, float(chi2_dist.sf(x, len(d) - 2))]

    def one_level(d, s):
        x = float((((d - wmean(d, s)[0]) / s) ** 2).sum())
        return [x, len(d) - 1, float(chi2_dist.sf(x, len(d) - 1))]

    v["difference_chi2_after_detector_offsets"] = two_level(D, S)
    X = np.column_stack([det == 0, det == 1]).astype(float)

    def gls(d, s, T):
        M = np.column_stack([X, T]) / s[:, None]
        cv = np.linalg.inv(M.T @ M)
        b = cv @ (M.T @ (d / s))
        return float(b[2]), float(np.sqrt(cv[2, 2]))

    wc = np.array([0.5 * (r["wl_lo_um"] + r["wl_hi_um"]) for r in A])
    box = ((wc > 3.3) & (wc < 4.79)).astype(float)
    feats = {"box_3.3_to_4.8um": box}
    feats.update({"template_" + k + "_per_scale_height": t for k, t in sulfur_templates(A).items()})
    v["feature"] = {}
    for nm, T in feats.items():
        (a1, e1), (a2, e2) = gls(d1, s1, T), gls(d2, s2, T)
        e = float(np.hypot(e1, e2))
        v["feature"][nm] = dict(visit1_ppm=[a1, e1], visit1_sigma=a1 / e1, visit2_ppm=[a2, e2], visit2_sigma=a2 / e2,
                                v2_minus_v1_ppm=[a2 - a1, e], tension_sigma=(a1 - a2) / e,
                                combined_ppm=wmean([a1, a2], [e1, e2]))
    r = {}
    for nm, d, s in (("visit1", d1, s1), ("visit2", d2, s2)):
        i, o = wmean(d[box > 0], s[box > 0]), wmean(d[box == 0], s[box == 0])
        r[nm + "_ppm"] = [i[0] - o[0], float(np.hypot(i[1], o[1]))]
        v[nm + "_flat_chi2_with_detector_offsets"] = two_level(d, s)
        v[nm + "_flat_chi2_single_level"] = one_level(d, s)
    r["tension_sigma"] = (r["visit1_ppm"][0] - r["visit2_ppm"][0]) / float(np.hypot(r["visit1_ppm"][1], r["visit2_ppm"][1]))
    v["box_contrast_no_detector_offset"] = r
    x, y = d1.copy(), d2.copy()
    for i in (0, 1):
        x[det == i] -= x[det == i].mean()
        y[det == i] -= y[det == i].mean()
    v["pearson_r_after_detector_offsets"] = float(np.corrcoef(x, y)[0, 1])
    return v


def wasp39_stats(rows1, rows2, dk="depth_ppm", ek="err_ppm"):
    def diff(a, c):
        e = float(np.hypot(a[1], c[1]))
        return [a[0] - c[0], e, (a[0] - c[0]) / e]

    def lsq(M, d, s):
        cv = np.linalg.inv((M / s[:, None]).T @ (M / s[:, None]))
        return cv @ (M.T @ (d / s**2)), np.sqrt(np.diag(cv))

    def b(r, lo, hi):
        return band_mean(r, lo, hi, dk, ek)

    out = {}
    cont, pk = b(rows2, 3.82, 3.94), b(rows2, 4.26, 4.42)
    out["co2_band_4p26_4p42_minus_3p82_3p94_ppm_err_sigma"] = diff(pk, cont)
    top = max((r for r in rows2 if 4.2 < r["wl_eff_um"] < 4.6), key=lambda r: r[dk])
    out["co2_peak_bin"] = dict(wl_um=top["wl_eff_um"], depth_ppm=top[dk], err_ppm=top[ek],
                               amplitude_over_continuum_ppm_err_sigma=diff((top[dk], top[ek]), cont))
    out["h2o_2p88_3p04_minus_3p56_3p72_ppm_err_sigma"] = diff(b(rows1, 2.88, 3.04), b(rows1, 3.56, 3.72))
    m = [r for r in rows1 if r["wl_hi_um"] <= 3.53]
    x, d, s = col(m, "wl_eff_um"), col(m, dk), col(m, ek)
    c, e = lsq(np.column_stack([np.ones_like(x), x - x.mean()]), d, s)
    out["slope_2p88_3p5_ppm_per_um_err_sigma"] = [c[1], e[1], c[1] / e[1]]
    # SO2: bins inside 4.02-4.10 against a straight line through 3.86-3.98 and 4.14-4.18.
    f = [r for r in rows2 if 3.85 < r["wl_eff_um"] < 4.19]
    x, d, s = col(f, "wl_eff_um"), col(f, dk), col(f, ek)
    T = ((x > 4.01) & (x < 4.11)).astype(float)
    use = (T > 0) | (x < 3.99) | (x > 4.13)
    c, e = lsq(np.column_stack([np.ones_like(x), x - 4.05, T])[use], d[use], s[use])
    out["so2_4p05_bump_ppm_err_sigma"] = [c[2], e[2], c[2] / e[2]]
    return out


def self_test():
    """Synthetic recovery: L 98-59 d Visit 1 sampling (b = 0.93) and the MIRI eclipse + transit + ramp."""
    rng = np.random.default_rng(98)
    pulls, pe, pk = [], [], []
    t = 2460121.0834637 + np.arange(2121) * 6.33 / 86400
    e = PRIORS["L 98-59 d"]
    for _ in range(60):
        X = make_basis(t, 2)
        lc = LC("s", "v", t, np.ones(t.size), X, "L 98-59 d", (0.07, 0.18))
        p = {"k:s": 0.0452, "u1:s": 0.07, "u2:s": 0.18, "a": 37.0, "b": 0.926, "t0:v": 2460121.11248}
        lc.f = lc.signal(p) * (X @ np.array([1.0, -4e-4, 5e-5])) + rng.normal(0, 7e-4, t.size)
        lc.sig = 7e-4
        r = fit([lc], {**p, "k:s": e["pl_ratror"]}, ["k:s"], {})
        pulls.append((r["p"]["k:s"] - 0.0452) / r["err"]["k:s"])
    t = 2460553.0482 + np.arange(4210) * 3.66 / 86400
    ecl = eclipse_curve(t, "TOI-1468 b")[0]
    for _ in range(60):
        X = make_basis(t, 1)
        lc = LC("s", "v", t, np.ones(t.size), X, "TOI-1468 c", (0.05, 0.13), True, ecl)
        p = {"k:s": 0.0540, "u1:s": 0.05, "u2:s": 0.13, "a": 51.8, "b": 0.666, "t0:v": 2460553.15618, "fp:s": 1e-4, "lt:s": np.log(0.48)}
        lc.f = lc.signal(p) * (lc.basis(p) @ np.array([1.0, 1e-3, -4e-3])) + rng.normal(0, 5e-4, t.size)
        lc.sig = 5e-4
        r = fit([lc], {**p, "k:s": 0.0526, "fp:s": 0.0, "lt:s": np.log(0.7)}, ["k:s", "fp:s", "lt:s"], {})
        pk.append((r["p"]["k:s"] - 0.0540) / r["err"]["k:s"])
        pe.append((r["p"]["fp:s"] - 1e-4) / r["err"]["fp:s"])
    ok = True
    for nm, x in (("L 98-59 d depth", pulls), ("TOI-1468 c depth", pk), ("TOI-1468 b eclipse", pe)):
        m, sd = np.mean(x), np.std(x, ddof=1)
        good = abs(m) < 0.45 and 0.7 < sd < 1.35
        ok = ok and good
        print("%-20s pull mean %+.2f sd %.2f %s" % (nm, m, sd, "PASS" if good else "FAIL"))
    return 0 if ok else 1


def main():
    if "--self-test" in sys.argv:
        return self_test()
    t_start = time.time()
    with mp.get_context("spawn").Pool(4) as pool:
        whites, regsets, geoms = {}, {}, {}
        for out, rs, geom in pool.imap_unordered(task_white, ["L 98-59 d", "TOI-1468 c", "TOI-700 d", "WASP-39 b"]):
            whites[out["planet"]] = out
            regsets.update(rs)
            geoms[out["planet"]] = geom
        print("white-light done %.0f s" % (time.time() - t_start), flush=True)
        # Pre-transit baseline of L 98-59 d Visit 1, used to truncate Visit 2 identically.
        t1 = load_cube("jw01224-o001")["NRS1_ord-1"]["t"][0] - geoms["L 98-59 d"]["t0:jw01224-o001"]
        tasks = []
        for obs, cfg in VISITS.items():
            dq = whites[cfg["planet"]]["visits"][obs]["detectors"]
            for q in cfg["bins"]:
                tau = dq[q if q in dq else "NIS_ord1"]["gp_white"]["tau_min"]
                tasks.append((obs, q, regsets, geoms[cfg["planet"]], tau, t1 if obs == "jw04098-o002" else None))
        order = {"jw01224-o001": 0, "jw04098-o002": 0, "jw03557-o009": 0, "jw01366-o003": 1, "jw03557-o008": 1}
        tasks.sort(key=lambda a: order.get(a[0], 2))
        r_bad = pool.apply_async(bad_soss_forensics, (geoms["L 98-59 d"],))
        r_ch = pool.apply_async(bad_channel_test)
        spec = {}
        for obs, q, rows in pool.imap_unordered(task_spec, tasks, chunksize=1):
            spec.setdefault(obs, {})[q] = rows
        bad_soss, bad_ch = r_bad.get(), r_ch.get()
    print("spectra done %.0f s" % (time.time() - t_start), flush=True)

    comp = {"primary": compare_l98(spec), "gp": compare_l98(spec, "gp_depth_ppm", "gp_err_ppm")}
    for q in REG_SETS:
        comp["basis_" + q] = compare_l98(spec, "depth_" + q + "_ppm", "err_" + q + "_ppm")
    comp["visit2_truncated_to_visit1_prebaseline"] = compare_l98(
        spec, "depth_ppm", "err_ppm", "depth_truncated_baseline_ppm", "err_truncated_baseline_ppm")

    comp["archive_geometry"] = compare_l98(spec, "depth_archive_geometry_ppm", "err_archive_geometry_ppm")
    # Achromatic offset with white-light errors: bins of one visit share red noise, so the
    # bin-averaged offset error in compare_l98 is too small.
    vv = whites["L 98-59 d"]["visits"]
    comp["white_level_offset_v2_minus_v1_ppm_err_sigma"] = {}
    for q in ("NRS1_ord-1", "NRS2_ord-1"):
        a, b = (vv[o]["detectors"][q] for o in ("jw01224-o001", "jw04098-o002"))
        for nm, dd in (("beta", [x["depth_fixed_geometry_ld_ppm"] for x in (a, b)] + [x["err_fixed_geometry_ld_ppm"] for x in (a, b)]),
                       ("gp", [x["gp_white"]["depth_ppm"] for x in (a, b)] + [x["gp_white"]["err_ppm"] for x in (a, b)])):
            e = float(np.hypot(dd[2], dd[3]))
            comp["white_level_offset_v2_minus_v1_ppm_err_sigma"][q + "|" + nm] = [dd[1] - dd[0], e, (dd[1] - dd[0]) / e]

    depths = depth_summary(whites, spec)
    m = spec["jw03557-o009"]["MIRIMAGE_ord1"]
    sh = col(m, "deblend_shift_ppm")
    miri = dict(white=whites["TOI-1468 c"].pop("eclipse_deblending"), spectral_shift_mean_ppm=sh.mean(),
                spectral_shift_min_ppm=sh.min(), spectral_shift_max_ppm=sh.max(), spectral_shift_rms_ppm=sh.std(),
                spectral_shift_blackbody_max_mean_ppm=col(m, "deblend_shift_blackbody_max_ppm").mean(),
                spectral_shift_blackbody_full_mean_ppm=col(m, "deblend_shift_blackbody_full_ppm").mean(),
                spectral_blackbody_max_weighted_mean_ppm=wmean(col(m, "eclipse_b_blackbody_max_ppm"), col(m, "eclipse_b_err_ppm"))[0],
                spectral_eclipse_b_weighted_mean_ppm=wmean(col(m, "eclipse_b_ppm"), col(m, "eclipse_b_err_ppm")))

    o1 = spec["jw06193-o001"]["NIS_ord1"]
    d700 = whites["TOI-700 d"]["visits"]["jw06193-o001"]["detectors"]["NIS_ord1"]
    for x in o1 + spec["jw06193-o001"]["NIS_ord2"]:
        x["quality"] = "telegraph_noise_compromised" if x["wl_lo_um"] >= 2.44 else "ok"
    ok1 = [x for x in o1 if x["quality"] == "ok"]
    toi = dict(white_red_noise_16min_ppm=d700["red16_ppm"],
               white_red_noise_columns=["correlated", "measured_binned_rms", "white_expectation"], gp_white=d700["gp_white"],
               flat_chi2_order1_primary=flat_test(o1), flat_chi2_order1_gp=flat_test(o1, "gp_depth_ppm", "gp_err_ppm"),
               flat_chi2_order1_below_2p45um=flat_test(ok1), flat_chi2_order1_below_2p45um_gp=flat_test(ok1, "gp_depth_ppm", "gp_err_ppm"),
               white_noise_without_trace_regressors=whites["TOI-700 d"].pop("noise_p1"),
               bluest_order1_bin={k: o1[0][k] for k in ("depth_ppm", "err_ppm", "gp_depth_ppm", "gp_err_ppm", "beta", "red16_ppm")},
               order1_rest_mean_ppm=wmean(col(o1[1:], "depth_ppm"), col(o1[1:], "err_ppm")),
               order1_rest_mean_gp_ppm=wmean(col(o1[1:], "gp_depth_ppm"), col(o1[1:], "gp_err_ppm")),
               median_red16_other_bins_ppm=float(np.median(col(o1[1:], "red16_ppm"))))
    w39 = spec["jw01366-o003"]["NRS1_ord-1"], spec["jw01366-o003"]["NRS2_ord-1"]
    result = dict(
        pipeline="B (independent reduction)", project="jwst-transmission-l98-59d-toi1468c-toi700d",
        usable_visits=sorted(VISITS), excluded_visit="jw04098-o001", created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        implementation="independent_pipeline_B", script="ROUND_1/pipelineB_independent_reduction.py",
        units=dict(depth="(Rp/Rs)^2 in ppm", time="BJD_TDB", timing="minutes"),
        notes=["Spectroscopic errors hold a/Rs, b, t0 (and limb darkening except WASP-39 b) fixed: they are relative errors.",
               "Limb-darkening prior centres are approximate values, not table look-ups; see ddepth_u*_plus0p1_ppm.",
               "jw01366-o001 (WASP-39 b SOSS): field-star order-0 contamination is not modelled, so single-bin dips can be dilution.",
               "Quote depths only through depth_summary, whose keys name the estimator.",
               "err_ppm = residual scatter times Pont beta. gp_* columns are Matern-3/2 GP fits.",
               "jw04098-o001 is excluded from spectroscopy: the archive extraction holds only about 0.3 to 12 percent of the stellar flux."],
        depth_summary=depths, white_light=whites, spectra=spec, l98_59_d_repeatability=comp, toi_1468_c_miri_deblending=miri, toi_700_d=toi,
        wasp_39_b=dict(primary=wasp39_stats(*w39), gp=wasp39_stats(*w39, "gp_depth_ppm", "gp_err_ppm")),
        excluded_visits={"jw04098-o001": bad_soss}, channel_forensics=bad_ch)
    OUT_JSON.write_text(json.dumps(rnd(result), indent=1), encoding="utf-8")
    print("wrote %s in %.0f s" % (OUT_JSON.name, time.time() - t_start))
    return 0


if __name__ == "__main__":
    sys.exit(main())
