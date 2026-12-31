#!/usr/bin/env python3
"""
JWST Level-3 x1dints.fits Downloader, Custody Verifier, and Compact .npz Cube Extractor
for jwst-transmission-l98-59d-toi1468c-toi700d.

Downloads public STScI MAST Level-3 *_x1dints.fits products on demand, verifies exact
raw FITS byte size and SHA-256 digest against ROUND_0/parent_custody_manifest.json and
ROUND_0/parent_wasp39b_soss_custody.json (failing closed on missing, truncated, or
corrupted inputs), extracts per-detector/per-order time-series spectral cubes with
bad-channel forensics to a temporary .npz file, verifies NPZ structure plus exact
expected byte size and SHA-256 digest BEFORE atomically moving the cube into place
and BEFORE optionally pruning the raw FITS file.

Zero Python assert statements; zero U+2013/U+2014 dashes.
"""

import argparse
import datetime
import hashlib
import json
import os
import sys
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

WS = Path(__file__).resolve().parent.parent
RAW_DIR = WS / "data" / "tmp_raw"
CUBE_DIR = WS / "data" / "cubes"
MANIFEST_1 = WS / "ROUND_0" / "parent_custody_manifest.json"
MANIFEST_2 = WS / "ROUND_0" / "parent_wasp39b_soss_custody.json"

# Historical compact meta_json layout used exclusively for the ERS 1366 SOSS cube
COMPACT_META_OBS_IDS = frozenset({
    "jw01366-o001_t001_niriss_clear-gr700xd-substrip256",
})

COMPACT_CHANNEL_KEYS = (
    "n_wave_total",
    "n_wave_good",
    "n_flagged_bad_mad",
    "n_flagged_flux_spike",
    "n_flagged_var_rnoise_100x",
    "flagged_bad_mad_wavelengths_um",
    "flagged_flux_spike_wavelengths_um",
)

VISIT_ROLES: Dict[str, Dict[str, str]] = {
    "jw01366-o001_t001_niriss_clear-gr700xd-substrip256": {
        "target": "WASP-39 b", "role": "positive_control", "proposal_id": "1366", "mode": "NIRISS/SOSS",
    },
    "jw01366-o003_t001_nirspec_f290lp-g395h-s1600a1-sub2048": {
        "target": "WASP-39 b", "role": "positive_control", "proposal_id": "1366", "mode": "NIRSpec/G395H",
    },
    "jw01224-o001_t009_nirspec_f290lp-g395h-s1600a1-sub2048": {
        "target": "L 98-59 d", "role": "lead_1", "proposal_id": "1224", "mode": "NIRSpec/G395H",
    },
    "jw04098-o002_t011_nirspec_f290lp-g395h-s1600a1-sub2048": {
        "target": "L 98-59 d", "role": "lead_1", "proposal_id": "4098", "mode": "NIRSpec/G395H",
    },
    "jw01201-o311_t019_niriss_clear-gr700xd-substrip96": {
        "target": "L 98-59 d", "role": "lead_1", "proposal_id": "1201", "mode": "NIRISS/SOSS",
    },
    "jw04098-o001_t001_niriss_clear-gr700xd-substrip96": {
        "target": "L 98-59 d", "role": "lead_1", "proposal_id": "4098", "mode": "NIRISS/SOSS",
    },
    "jw03557-o007_t005_niriss_clear-gr700xd-substrip256": {
        "target": "TOI-1468 c", "role": "lead_2", "proposal_id": "3557", "mode": "NIRISS/SOSS",
    },
    "jw03557-o008_t005_nirspec_f290lp-g395h-s1600a1-sub2048": {
        "target": "TOI-1468 c", "role": "lead_2", "proposal_id": "3557", "mode": "NIRSpec/G395H",
    },
    "jw03557-o009_t005_miri_p750l-slitlessprism": {
        "target": "TOI-1468 c", "role": "lead_2", "proposal_id": "3557", "mode": "MIRI/LRS",
    },
    "jw06193-o001_t001_niriss_clear-gr700xd-substrip256": {
        "target": "TOI-700 d", "role": "lead_3", "proposal_id": "6193", "mode": "NIRISS/SOSS",
    },
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(2 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def load_custody_catalog(ws: Path) -> Dict[str, Dict[str, Any]]:
    """Build obs_id -> custody record map from both ROUND_0 parent custody manifests."""
    m1 = json.loads((ws / "ROUND_0" / "parent_custody_manifest.json").read_text(encoding="utf-8"))
    m2 = json.loads((ws / "ROUND_0" / "parent_wasp39b_soss_custody.json").read_text(encoding="utf-8"))

    by_cube: Dict[str, Dict[str, Any]] = {}
    for entry in m1.get("files", []):
        if entry.get("status") == "pruned_after_extraction":
            by_cube[entry["derived_product"]] = {
                "raw_path": entry["relative_path"],
                "raw_sha256": entry["sha256"],
                "raw_bytes": int(entry["size_bytes"]),
                "mast_uri": entry["mast_uri"],
                "download_url": entry["download_url"],
                "retrieved_utc": entry.get("retrieved_utc", ""),
                "cube_path": entry["derived_product"],
            }
    catalog: Dict[str, Dict[str, Any]] = {}
    for entry in m1.get("files", []):
        if entry.get("status") == "present":
            obs_id = entry["obs_id"]
            rec = dict(by_cube.get(entry["relative_path"], {}))
            rec.update({
                "obs_id": obs_id,
                "cube_path": entry["relative_path"],
                "cube_sha256": entry["sha256"],
                "cube_bytes": int(entry["size_bytes"]),
                "target": entry.get("target", VISIT_ROLES.get(obs_id, {}).get("target", "")),
                "mode": entry.get("mode", VISIT_ROLES.get(obs_id, {}).get("mode", "")),
                "role": VISIT_ROLES.get(obs_id, {}).get("role", ""),
                "proposal_id": VISIT_ROLES.get(obs_id, {}).get("proposal_id", ""),
            })
            catalog[obs_id] = rec

    obs2 = m2["obs_id"]
    catalog[obs2] = {
        "obs_id": obs2,
        "raw_path": f"data/tmp_raw/{obs2}_x1dints.fits",
        "raw_sha256": m2["raw_sha256"],
        "raw_bytes": int(m2["raw_bytes"]),
        "mast_uri": m2["mast_uri"],
        "download_url": m2["download_url"],
        "retrieved_utc": m2.get("retrieved_utc", ""),
        "cube_path": m2["cube_path"],
        "cube_sha256": m2["cube_sha256"],
        "cube_bytes": int(m2["cube_bytes"]),
        "target": VISIT_ROLES.get(obs2, {}).get("target", "WASP-39 b"),
        "mode": VISIT_ROLES.get(obs2, {}).get("mode", "NIRISS/SOSS"),
        "role": VISIT_ROLES.get(obs2, {}).get("role", "positive_control"),
        "proposal_id": VISIT_ROLES.get(obs2, {}).get("proposal_id", "1366"),
    }
    return catalog


def download_file(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "jwst-transmission-extractor/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=600) as resp, tmp.open("wb") as out:
            while True:
                chunk = resp.read(2 * 1024 * 1024)
                if not chunk:
                    break
                out.write(chunk)
        tmp.replace(dest)
    except Exception:
        if tmp.exists():
            tmp.unlink()
        raise


def verify_input_fits(raw_path: Path, expect_bytes: Optional[int], expect_sha: Optional[str]) -> Tuple[int, str]:
    if not raw_path.is_file():
        raise FileNotFoundError(f"INPUT_FITS_MISSING: {raw_path}")
    actual_bytes = raw_path.stat().st_size
    if actual_bytes <= 0:
        raise ValueError(f"INPUT_FITS_EMPTY: {raw_path}")
    if expect_bytes is not None and actual_bytes != expect_bytes:
        raise ValueError(
            f"INPUT_FITS_SIZE_MISMATCH: {raw_path.name} expected {expect_bytes} bytes, got {actual_bytes}"
        )
    actual_sha = sha256_file(raw_path)
    if expect_sha is not None and actual_sha.lower() != expect_sha.lower():
        raise ValueError(
            f"INPUT_FITS_SHA256_MISMATCH: {raw_path.name} expected {expect_sha}, got {actual_sha}"
        )
    return actual_bytes, actual_sha


def flag_bad_wavelength_channels(
    np_mod: Any,
    wave: Any,
    flux: Any,
    err: Any,
    var_rn: Optional[Any],
) -> Tuple[Any, Dict[str, Any]]:
    """
    Identify bad spectral columns / pixels (NaN/zero/negative median flux,
    extreme temporal scatter, spatial flux spikes, or VAR_RNOISE anomalies).
    Returns boolean mask `good_ch` of shape (n_wave,) and forensics dict.
    """
    n_w = int(flux.shape[1])
    finite_frac = np_mod.mean(np_mod.isfinite(flux) & np_mod.isfinite(err) & (err > 0), axis=0)
    with np_mod.errstate(all="ignore"):
        med_flux = np_mod.nanmedian(flux, axis=0)
        med_err = np_mod.nanmedian(err, axis=0)
        norm_f = flux / np_mod.where(med_flux > 0, med_flux, np_mod.nan)
        mad_t = 1.4826 * np_mod.nanmedian(np_mod.abs(norm_f - np_mod.nanmedian(norm_f, axis=0)), axis=0)

    good = (
        np_mod.isfinite(wave)
        & (wave > 0.5)
        & (wave < 15.0)
        & (finite_frac > 0.85)
        & np_mod.isfinite(med_flux)
        & (med_flux > 0)
        & np_mod.isfinite(med_err)
        & (med_err > 0)
    )

    if int(np_mod.sum(good)) > 20:
        bad_mad = np_mod.zeros(n_w, dtype=bool)
        bad_flux_spike = np_mod.zeros(n_w, dtype=bool)
        bad_rn = np_mod.zeros(n_w, dtype=bool)
        g_idx = np_mod.where(good)[0]
        mf_g = med_flux[g_idx]
        mt_g = mad_t[g_idx]
        for k, idx in enumerate(g_idx):
            lo = max(0, k - 10)
            hi = min(len(g_idx), k + 11)
            loc_f = np_mod.nanmedian(mf_g[lo:hi])
            loc_m = np_mod.nanmedian(mt_g[lo:hi])
            if np_mod.isfinite(loc_m) and loc_m > 0 and mt_g[k] > 5.0 * loc_m:
                bad_mad[idx] = True
            if np_mod.isfinite(loc_f) and loc_f > 0 and (mf_g[k] > 5.0 * loc_f or mf_g[k] < 0.1 * loc_f):
                bad_flux_spike[idx] = True
        if var_rn is not None:
            with np_mod.errstate(all="ignore"):
                med_rn = np_mod.nanmedian(var_rn, axis=0)
            rn_g = med_rn[g_idx]
            med_rn_global = (
                np_mod.nanmedian(rn_g[np_mod.isfinite(rn_g) & (rn_g > 0)])
                if np_mod.any(rn_g > 0)
                else np_mod.nan
            )
            if np_mod.isfinite(med_rn_global) and med_rn_global > 0:
                bad_rn = np_mod.isfinite(med_rn) & (med_rn > 100.0 * med_rn_global)
        good = good & (~bad_mad) & (~bad_flux_spike) & (~bad_rn)
        forensics: Dict[str, Any] = {
            "n_wave_total": n_w,
            "n_wave_good": int(np_mod.sum(good)),
            "n_flagged_bad_mad": int(np_mod.sum(bad_mad)),
            "n_flagged_flux_spike": int(np_mod.sum(bad_flux_spike)),
            "n_flagged_var_rnoise_100x": int(np_mod.sum(bad_rn)),
            "flagged_bad_mad_wavelengths_um": [round(float(wave[i]), 5) for i in np_mod.where(bad_mad)[0][:15]],
            "flagged_flux_spike_wavelengths_um": [round(float(wave[i]), 5) for i in np_mod.where(bad_flux_spike)[0][:15]],
        }
    else:
        forensics = {
            "n_wave_total": n_w,
            "n_wave_good": int(np_mod.sum(good)),
            "n_flagged_bad_mad": 0,
            "n_flagged_flux_spike": 0,
            "n_flagged_var_rnoise_100x": 0,
            "flagged_bad_mad_wavelengths_um": [],
            "flagged_flux_spike_wavelengths_um": [],
        }

    return good, forensics


def verify_written_cube(
    np_mod: Any,
    npz_path: Path,
    channel_keys: List[str],
    expect_bytes: Optional[int],
    expect_sha256: Optional[str],
    enforce_output_pins: bool,
) -> Tuple[int, str, Optional[bool], Optional[bool]]:
    """Validate NPZ readability, array shapes, byte size, and SHA-256 before atomic promotion."""
    with np_mod.load(npz_path, allow_pickle=False) as chk:
        if "meta_json" not in chk.files:
            raise ValueError(f"CUBE_VERIFY_FAILED: missing meta_json in {npz_path.name}")
        for key in channel_keys:
            req_keys = (
                f"{key}__int_num", f"{key}__time_bjd", f"{key}__time_mjd",
                f"{key}__wave", f"{key}__flux", f"{key}__err", f"{key}__good_ch",
            )
            for rk in req_keys:
                if rk not in chk.files:
                    raise ValueError(f"CUBE_VERIFY_FAILED: missing {rk} in {npz_path.name}")
            n_i = chk[f"{key}__int_num"].shape[0]
            n_w = chk[f"{key}__wave"].shape[0]
            if chk[f"{key}__flux"].shape != (n_i, n_w) or chk[f"{key}__err"].shape != (n_i, n_w):
                raise ValueError(f"CUBE_VERIFY_FAILED: shape mismatch for {key} in {npz_path.name}")

    actual_bytes = int(npz_path.stat().st_size)
    actual_sha256 = sha256_file(npz_path)

    size_ok: Optional[bool] = (actual_bytes == int(expect_bytes)) if expect_bytes is not None else None
    sha_ok: Optional[bool] = (
        actual_sha256.lower() == str(expect_sha256).lower() if expect_sha256 is not None else None
    )

    if enforce_output_pins:
        if expect_bytes is None or not expect_sha256:
            raise ValueError(f"OUTPUT_CUBE_PINS_UNSET: missing manifest size or sha256 for {npz_path.name}")
        if size_ok is not True:
            raise ValueError(
                f"OUTPUT_CUBE_SIZE_MISMATCH: expected {expect_bytes} bytes, got {actual_bytes}"
            )
        if sha_ok is not True:
            raise ValueError(
                f"OUTPUT_CUBE_SHA256_MISMATCH: expected {expect_sha256}, got {actual_sha256}"
            )

    return actual_bytes, actual_sha256, size_ok, sha_ok


def extract_cube_from_fits(
    raw_path: Path,
    cube_path: Path,
    rec: Dict[str, Any],
    raw_bytes: int,
    raw_sha256: str,
    retrieved_utc: Optional[str] = None,
    enforce_output_pins: bool = True,
) -> Dict[str, Any]:
    """Read JWST Level-3 *_x1dints.fits via astropy.io.fits, validate temp .npz, then atomically replace cube_path."""
    import numpy as np
    from astropy.io import fits

    obs_id = rec["obs_id"]
    compact_meta = obs_id in COMPACT_META_OBS_IDS

    if compact_meta:
        meta: Dict[str, Any] = {
            "target": rec.get("target", ""),
            "role": rec.get("role", ""),
            "proposal_id": rec.get("proposal_id", ""),
            "obs_id": obs_id,
            "mode": rec.get("mode", ""),
            "raw_sha256": raw_sha256,
            "raw_bytes": int(raw_bytes),
            "mast_uri": rec.get("mast_uri", ""),
            "download_url": rec.get("download_url", ""),
        }
    else:
        meta = {
            "target": rec.get("target", ""),
            "role": rec.get("role", ""),
            "proposal_id": rec.get("proposal_id", ""),
            "obs_id": obs_id,
            "mode": rec.get("mode", ""),
            "mast_uri": rec.get("mast_uri", ""),
            "download_url": rec.get("download_url", ""),
            "retrieved_utc": retrieved_utc or rec.get("retrieved_utc") or datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "raw_filename": raw_path.name,
            "raw_bytes": int(raw_bytes),
            "raw_sha256": raw_sha256,
        }

    with fits.open(raw_path, memmap=True) as hdul:
        if "INT_TIMES" not in hdul:
            raise ValueError(f"FITS_MISSING_INT_TIMES: {raw_path.name}")
        ph = hdul[0].header
        if not compact_meta:
            for k in [
                "TARGNAME", "INSTRUME", "DETECTOR", "FILTER", "GRATING", "SUBARRAY",
                "DATE-OBS", "CAL_VER", "CRDS_CTX", "NINTS", "NGROUPS", "TGROUP", "EFFINTTM",
            ]:
                if k in ph:
                    meta[k.lower()] = str(ph[k])

        it_data = hdul["INT_TIMES"].data
        int_num_table = np.asarray(it_data["integration_number"], dtype=np.int64)
        bjd_tdb_table = np.asarray(it_data["int_mid_BJD_TDB"], dtype=np.float64)
        mjd_utc_table = np.asarray(it_data["int_mid_MJD_UTC"], dtype=np.float64)
        if np.nanmedian(bjd_tdb_table) < 2400000.0:
            bjd_tdb_table = bjd_tdb_table + 2400000.5
        int_to_bjd = dict(zip(int_num_table.tolist(), bjd_tdb_table.tolist()))
        int_to_mjd = dict(zip(int_num_table.tolist(), mjd_utc_table.tolist()))

        grouped: Dict[str, List[Tuple[Any, Any, Any, Any, Optional[Any]]]] = {}
        for hdu in hdul:
            if hdu.name != "EXTRACT1D":
                continue
            det = str(hdu.header.get("DETECTOR", ph.get("DETECTOR", "UNK"))).strip()
            sporder = int(hdu.header.get("SPORDER", 1))
            d = hdu.data
            if d is None or len(d) == 0:
                continue
            w0 = np.asarray(d["WAVELENGTH"][0], dtype=np.float64)
            wmin = float(np.nanmin(w0))
            wmax = float(np.nanmax(w0))
            if det in ("UNK", "MULTIPLE", ""):
                if "nirspec" in obs_id and wmax < 3.78:
                    det = "NRS1"
                elif "nirspec" in obs_id and wmin > 3.75:
                    det = "NRS2"
            key = f"{det}_ord{sporder}"
            n_rows = len(d)
            if "INT_NUM" in d.names:
                inums = np.asarray(d["INT_NUM"], dtype=np.int64)
            else:
                inums = np.arange(1, n_rows + 1, dtype=np.int64)
            wl = np.asarray(d["WAVELENGTH"], dtype=np.float64)
            fl = np.asarray(d["FLUX"], dtype=np.float64)
            er = np.asarray(d["FLUX_ERROR"], dtype=np.float64)
            vrn = np.asarray(d["FLUX_VAR_RNOISE"], dtype=np.float64) if "FLUX_VAR_RNOISE" in d.names else None
            grouped.setdefault(key, []).append((inums, wl, fl, er, vrn))

    if not grouped:
        raise ValueError(f"FITS_MISSING_EXTRACT1D: no EXTRACT1D HDUs found in {raw_path.name}")

    save_dict: Dict[str, Any] = {}
    channel_summaries: Dict[str, Dict[str, Any]] = {}
    for key, parts in sorted(grouped.items()):
        inums = np.concatenate([p[0] for p in parts], axis=0)
        wl_all = np.concatenate([p[1] for p in parts], axis=0)
        fl_all = np.concatenate([p[2] for p in parts], axis=0)
        er_all = np.concatenate([p[3] for p in parts], axis=0)
        vrn_all = np.concatenate([p[4] for p in parts], axis=0) if all(p[4] is not None for p in parts) else None

        order = np.argsort(inums)
        inums = inums[order]
        wl_all = wl_all[order]
        fl_all = fl_all[order]
        er_all = er_all[order]
        if vrn_all is not None:
            vrn_all = vrn_all[order]

        wave = np.nanmedian(wl_all, axis=0)
        w_sort = np.argsort(wave)
        wave = wave[w_sort]
        fl_all = fl_all[:, w_sort]
        er_all = er_all[:, w_sort]
        if vrn_all is not None:
            vrn_all = vrn_all[:, w_sort]

        t_bjd = np.array([int_to_bjd.get(int(i), np.nan) for i in inums], dtype=np.float64)
        t_mjd = np.array([int_to_mjd.get(int(i), np.nan) for i in inums], dtype=np.float64)

        good_ch, forensics = flag_bad_wavelength_channels(np, wave, fl_all, er_all, vrn_all)

        if "miri" in obs_id:
            good_ch = good_ch & (wave >= 4.8) & (wave <= 12.2)
        elif "niriss" in obs_id:
            if key.endswith("ord1"):
                good_ch = good_ch & (wave >= 0.85) & (wave <= 2.83)
            elif key.endswith("ord2"):
                good_ch = good_ch & (wave >= 0.60) & (wave <= 0.85)
        elif "nirspec" in obs_id:
            good_ch = good_ch & (wave >= 2.86) & (wave <= 5.18)

        if compact_meta:
            channel_summaries[key] = {ck: forensics[ck] for ck in COMPACT_CHANNEL_KEYS}
        else:
            forensics["n_wave_good_in_band"] = int(np.sum(good_ch))
            if int(np.sum(good_ch)) > 0:
                forensics["wave_min_um"] = round(float(np.min(wave[good_ch])), 5)
                forensics["wave_max_um"] = round(float(np.max(wave[good_ch])), 5)
            forensics["n_ints"] = int(len(inums))
            forensics["bjd_start"] = float(np.nanmin(t_bjd))
            forensics["bjd_end"] = float(np.nanmax(t_bjd))
            channel_summaries[key] = forensics

        save_dict[f"{key}__int_num"] = inums
        save_dict[f"{key}__time_bjd"] = t_bjd
        save_dict[f"{key}__time_mjd"] = t_mjd
        save_dict[f"{key}__wave"] = wave.astype(np.float64)
        save_dict[f"{key}__flux"] = fl_all.astype(np.float32)
        save_dict[f"{key}__err"] = er_all.astype(np.float32)
        save_dict[f"{key}__good_ch"] = good_ch.astype(np.bool_)

    meta["channels"] = channel_summaries
    save_dict["meta_json"] = np.array(json.dumps(meta))

    cube_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_npz = cube_path.with_name(f".{cube_path.stem}.tmp.{os.getpid()}.npz")
    promoted = False
    try:
        np.savez_compressed(tmp_npz, **save_dict)
        cube_bytes, cube_sha256, size_ok, sha_ok = verify_written_cube(
            np,
            tmp_npz,
            list(channel_summaries.keys()),
            rec.get("cube_bytes"),
            rec.get("cube_sha256"),
            enforce_output_pins=enforce_output_pins,
        )
        tmp_npz.replace(cube_path)
        promoted = True
    finally:
        if not promoted and tmp_npz.exists():
            try:
                tmp_npz.unlink()
            except OSError:
                pass

    return {
        "obs_id": obs_id,
        "raw_path": str(raw_path),
        "raw_bytes": int(raw_bytes),
        "raw_sha256": raw_sha256,
        "cube_path": str(cube_path),
        "cube_bytes": int(cube_bytes),
        "cube_sha256": cube_sha256,
        "expected_cube_bytes": rec.get("cube_bytes"),
        "expected_cube_sha256": rec.get("cube_sha256"),
        "cube_bytes_matches_manifest": size_ok,
        "cube_sha256_matches_manifest": sha_ok,
        "channels": list(channel_summaries.keys()),
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Download, hash-verify, and extract JWST Level-3 x1dints.fits into compact .npz spectral cubes."
    )
    parser.add_argument("--workspace", type=Path, default=WS, help="Repository root directory.")
    parser.add_argument("--obs-id", default=None, help="Observation ID (e.g. jw06193-o001_t001_niriss_clear-gr700xd-substrip256).")
    parser.add_argument("--all", action="store_true", help="Process all 10 visits declared in ROUND_0 custody manifests.")
    parser.add_argument("--fits", type=Path, default=None, help="Explicit input x1dints.fits path (overrides default data/tmp_raw/<obs_id>_x1dints.fits).")
    parser.add_argument("--output", type=Path, default=None, help="Explicit output .npz path (overrides default data/cubes/<obs_id>.npz).")
    parser.add_argument("--download", action="store_true", help="Download raw FITS from STScI MAST if not already present on disk.")
    parser.add_argument("--download-only", action="store_true", help="Download (if needed) and hash-verify the raw FITS file without extracting the .npz cube.")
    parser.add_argument("--prune-raw", action="store_true", help="Delete the raw FITS file only after verified atomic .npz extraction succeeds.")
    parser.add_argument("--verify-output", action="store_true", default=True, help="Enforce exact output .npz byte size and SHA-256 against custody manifests (enabled by default).")
    parser.add_argument("--strict-output-hash", action="store_true", help="Alias for --verify-output (always enforced unless --skip-output-verify is set).")
    parser.add_argument("--skip-input-hash", action="store_true", help="Test-only bypass: skip manifest SHA-256/size verification of input FITS.")
    parser.add_argument("--skip-output-verify", action="store_true", help="Test-only bypass: skip manifest byte-size/SHA-256 verification of extracted .npz.")
    args = parser.parse_args(argv)

    ws = args.workspace.resolve()
    catalog = load_custody_catalog(ws)

    if args.all:
        targets = sorted(catalog.keys())
    elif args.obs_id:
        if args.obs_id not in catalog:
            print(f"ERROR: unknown --obs-id {args.obs_id!r}. Valid IDs: {sorted(catalog.keys())}", file=sys.stderr)
            return 1
        targets = [args.obs_id]
    else:
        print("ERROR: specify --obs-id <OBS_ID> or --all", file=sys.stderr)
        return 1

    if len(targets) > 1 and (args.fits is not None or args.output is not None):
        print("ERROR: --fits and --output cannot be combined with --all", file=sys.stderr)
        return 1

    enforce_output_pins = not args.skip_output_verify
    summaries = []
    for obs_id in targets:
        rec = catalog[obs_id]
        raw_path = args.fits.resolve() if args.fits is not None else (ws / rec["raw_path"])
        cube_path = args.output.resolve() if args.output is not None else (ws / rec["cube_path"])

        if (args.download or args.download_only) and not raw_path.is_file():
            download_file(rec["download_url"], raw_path)

        exp_bytes = None if args.skip_input_hash else rec["raw_bytes"]
        exp_sha = None if args.skip_input_hash else rec["raw_sha256"]
        try:
            raw_bytes, raw_sha256 = verify_input_fits(raw_path, exp_bytes, exp_sha)
        except Exception as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1

        if args.download_only:
            summaries.append({
                "obs_id": obs_id,
                "raw_path": str(raw_path),
                "raw_bytes": int(raw_bytes),
                "raw_sha256": raw_sha256,
                "verified_against_manifest": not args.skip_input_hash,
            })
            continue

        try:
            res = extract_cube_from_fits(
                raw_path,
                cube_path,
                rec,
                raw_bytes,
                raw_sha256,
                enforce_output_pins=enforce_output_pins,
            )
        except Exception as exc:
            print(f"ERROR: extraction failed for {obs_id}: {exc}", file=sys.stderr)
            return 1

        if args.prune_raw and raw_path.is_file():
            raw_path.unlink()
            res["raw_pruned"] = True
        summaries.append(res)

    print(json.dumps({"status": "OK", "n_processed": len(summaries), "results": summaries}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
