#!/usr/bin/env python3
"""
Optimization-Safe, Mutation-Hardened Release Verifier for
jwst-transmission-l98-59d-toi1468c-toi700d (v1.0.0).

Design invariants:
- Pure Python 3.9+ standard library only (runs identically under system
  `python3 -I -B -O` and `python3 -I -B -OO`).
- ZERO bare `assert` statements anywhere in this file or any workspace `.py` file.
- Relative-path dynamic workspace resolution (defaults to Path(__file__).resolve().parent.parent)
  so fresh copies verify the copy, never the original workspace.
- Read-only safe: prints JSON to stdout; only writes an output file if `--output <path>`
  is explicitly supplied.
- Binds trusted release inventory (`CUSTODY_RECEIPT.json`), both parent manifests, all 10
  extracted `.npz` cubes (verified on disk or via exact SHA-256 declaration in
  `UNSHIPPED_INPUTS.json`), all 10 pruned raw FITS entries, all opacity grids (including
  archived HITRAN reference sums and CH4-gap-repaired v3), priors, per-trial blind spectral
  and end-to-end light-curve injection records, converged multi-seed Pipeline A and
  Pipeline B retrievals, calibrated CLs exclusions, Round 4 clean-room audit payload hash,
  prose-vs-JSON numerical consistency across FINAL_REPORT.md and RIVAL_TABLE.md, hygiene
  (zero U+2013/U+2014 dashes, zero local user-home path leaks, zero ast.Assert nodes),
  disk cap (< 2.0 GB), and self-hash verification.
- Reports Correctness, Completeness, and Novelty strictly separately.
"""

# sys is built in, so it cannot be shadowed. Drop the script directory from the
# import path BEFORE any other import (a planted verifier/hashlib.py or
# verifier/__future__.py would otherwise run instead of the stdlib module).
import sys

sys.path[:] = sys.path[1:] if not sys.flags.isolated else sys.path[:]

import argparse
import array
import ast
import hashlib
import json
import math
import os
import re
import stat
import struct
import zipfile
from pathlib import Path
from typing import Any, Optional


REQUIRED_LEAD_TARGETS = ("L 98-59 d", "TOI-1468 c", "TOI-700 d")
REQUIRED_ALL_TARGETS = ("L 98-59 d", "TOI-1468 c", "TOI-700 d", "WASP-39 b")
REQUIRED_USABLE_OBS = (
    "jw01201-o311",
    "jw01224-o001",
    "jw04098-o002",
    "jw03557-o007",
    "jw03557-o008",
    "jw03557-o009",
    "jw06193-o001",
    "jw01366-o001",
    "jw01366-o003",
)
REQUIRED_EXCLUDED_OBS = ("jw04098-o001",)
EXPECTED_RAW_FITS_TOTAL_BYTES = 5_807_165_760
DISK_CAP_BYTES = 2_000_000_000

REQUIRED_FIGURES = (
    "figures/fig1_wasp39b_positive_control.png",
    "figures/fig2_l98_59d_repeatability_and_tlse.png",
    "figures/fig3_toi1468c_full_0p85_11um_and_miri_eclipse.png",
    "figures/fig4_toi700d_and_blind_audit.png",
)

REQUIRED_OPACITIES = (
    "data/opacities/opacities_exotransmit_0p55_12p5um.npz",
    "data/opacities/opacities_hitran_verified_v2.npz",
    "data/opacities/opacities_hitran_verified_v3_ch4fixed.npz",
    "data/opacities/opacities_dms_dmds_nist.npz",
    "data/opacities/stellar_btsettl_templates.npz",
    "data/opacities/opacity_provenance.json",
    "data/opacities/hitran_reference_sums.json",
)

REQUIRED_CITATIONS = (
    "Cadieux",
    "Benneke",
    "10498",
    "Haney",
    "Pass",
    "TRAPPIST-1 e",
    "TRAPPIST-1 f",
    "PLATON II",
    "Alderson",
    "28.5",
    "21.5",
)

FORBIDDEN_REPORT_PHRASES = (
    "First Spectroscopic 0.85-2.52 um Spectrum of a Habitable-Zone Earth-Size World",
    "First Spectroscopic 0.85--2.52 um Spectrum of a Habitable-Zone Earth-Size World",
    "Multi-Epoch 4-Visit",
    "Zero arXiv papers",
)


# Round 0 trust anchor: immutable inputs pinned inside the frozen verifier.
# "" means unset and always fails (fail closed); fill every "" before chmod 0444.
FROZEN_INPUT_SHA256 = {
    "data/cubes/jw01201-o311_t019_niriss_clear-gr700xd-substrip96.npz": "02df8d08214ad1e28ae2dee4520921e1b80f88591a6cd85e07eaec350331827f",
    "data/cubes/jw01224-o001_t009_nirspec_f290lp-g395h-s1600a1-sub2048.npz": "3e0dad3805a82dc6bd86ace177bf99ff9183cb3d907108e1ec3c98fa9555106e",
    "data/cubes/jw01366-o001_t001_niriss_clear-gr700xd-substrip256.npz": "9a0655eab61722955fcb79839c68b6a30ccc0224330c7211da558e4678787618",
    "data/cubes/jw01366-o003_t001_nirspec_f290lp-g395h-s1600a1-sub2048.npz": "4f0081f240cd331c2e821e809aa876503247bdbb7b0b861f0ebe08ac845b84c0",
    "data/cubes/jw03557-o007_t005_niriss_clear-gr700xd-substrip256.npz": "0be3fd452f42480963f78ca342b6c33ee331ebe10118aec995e19c656bff09ab",
    "data/cubes/jw03557-o008_t005_nirspec_f290lp-g395h-s1600a1-sub2048.npz": "f269bb759fbe893c2645f962db6df1249f9bc15acfe3bf48ba0fad098a796f02",
    "data/cubes/jw03557-o009_t005_miri_p750l-slitlessprism.npz": "460376f27e26515e0f99300b620337e35a6d15a024e1d51f391e976bafacd226",
    "data/cubes/jw04098-o001_t001_niriss_clear-gr700xd-substrip96.npz": "a4f701ac8ad029a6cc23c193e066cdf6e2f6cce1b06efa5caba1ee3fcad5406a",
    "data/cubes/jw04098-o002_t011_nirspec_f290lp-g395h-s1600a1-sub2048.npz": "a606591a89d34527fadbe5921400b91ff83dba89bd95edeed00beb73146287c5",
    "data/cubes/jw06193-o001_t001_niriss_clear-gr700xd-substrip256.npz": "414c748e30eab32f86b7520e1a4af8e75f59629ab25dc978ac801135607e0845",
    "data/opacities/opacities_dms_dmds_nist.npz": "e7411e4234d0934dc5429608caa2b1cb29b244ebaf375a1bda68ec027a8cc556",
    "data/opacities/opacities_exotransmit_0p55_12p5um.npz": "3959cf4ae4992bf1317d47b821e80a12bebaf94c98649ccbe0c4a92906e543ed",
    "data/opacities/opacities_hitran_verified_v2.npz": "678cc630460c1aaf5f92a823914d42c8208198b9dacc3bddba45d7d862558034",
    "data/opacities/stellar_btsettl_templates.npz": "7dc561f1b49f35363c9fa5145cb2f439468d574c5f1e0ac3726858ec790d3656",
    "data/opacities/opacities_hitran_verified_v3_ch4fixed.npz": "9b8a0f500827c93180eba0f502480c175496045316acab2099eb671bd0f7d83f",
    "data/opacities/hitran_reference_sums.json": "8b91898f39dc0932b192c7d57bf78e37c7a2fb607698f3c7537ab3ab10ff3615",
    "ROUND_0/parent_custody_manifest.json": "60676a2e960826cdf1a5ed7f3ea84661ee2da1c0377e43cb75c97db24a64647f",
    "ROUND_0/parent_wasp39b_soss_custody.json": "559bf20afd500a9140bb7c8ab6bf8e0c044b7bf20ed914d06a7a69834c7db704",
    "ROUND_0/target_ephemerides_and_priors.json": "0696f3821a4e21903f3de16b1f51c8e2014095b57f002b0b48f926f69a69698a",
    "ROUND_0/CLEAN_PIVOT_SPEC.md": "6d6c5202f16d4291df9b18868f1a9bca1c91c3000b607169b1e54e48547ff237",
}

SPEC_COUNTS = {"full_requested_grid": "35/52", "strong_signal": "35/38", "null_triggers": "0/94"}

# Independent reference median depths (ppm); Round 4 must agree within 10 percent.
REFERENCE_DEPTH_PPM = {
    "jw01201-o311": 2007.0, "jw01224-o001": 1976.0, "jw04098-o002": 1943.0,
    "jw03557-o007": 3145.0, "jw03557-o008": 3066.0, "jw03557-o009": 2865.0,
    "jw06193-o001": 652.0, "jw01366-o001": 21130.0, "jw01366-o003": 21412.0,
}

REQUIRED_IDS = (
    "2507.09343", "10498", "25768930", "2604.05235", "2608.17207", "2509.05414",
    "2509.05407", "2004.09513", "2607.00950", "2609.05264", "2407.13893",
)
FORBIDDEN_REGEX = (
    r"\brefut(?:e|es|ed)\b",
    r"\bzero arxiv papers\b",
    r"\b(?:4|four)-visit\b",
    r"\bfirst\b[^.]{0,80}\bspectrum of (?:a|any) habitable[- ]zone",
)
LITERATURE_SIGMA = (0.0, 0.9, 1.0, 1.4, 1.8, 2.0, 2.4, 2.6, 2.8, 3.0, 3.2, 3.22, 3.23, 3.6, 3.69, 3.9, 4.5, 4.8, 4.9, 5.0, 5.3, 5.6, 8.0, 9.5, 9.77, 10.0, 17.78, 20.0, 21.5, 23.0, 28.5)
LITERATURE_LNB = (3.0, 4.0, 5.0, 12.5, 32.0, 5.209, -9.114, -4.63, 4.64, 5.19, 6.80, 11.49, 2.62, -0.817, -0.436, 3.35, 14.27, 16.62, -10.96, 6.40, 16.35, 13.06, -8.63, -2.56, 13.84, 10.13, 3.71, 9.66, -0.15, 2.70, 0.32, 0.36, 0.46, 0.27, 0.13, 0.56, 0.14)
CLAIMS_BEGIN = "<!-- VERIFIED_CLAIMS_BEGIN -->"
CLAIMS_END = "<!-- VERIFIED_CLAIMS_END -->"
UNSEALED_OK = ("CUSTODY_RECEIPT.json", "SHA256SUMS", "BLACKBOARD.md", "SCOREBOARD.json")


def collect_by_key(obj: Any, key_re: str, out: list[float], hit: bool = False) -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            collect_by_key(v, key_re, out, bool(re.search(key_re, str(k), re.I)))
    elif isinstance(obj, list):
        for v in obj:
            collect_by_key(v, key_re, out, hit)
    elif hit and is_finite_num(obj):
        out.append(float(obj))


def matches_known(token: str, known: list[float]) -> bool:
    dec = len(token.split(".")[1]) if "." in token else 0
    tol = 0.5 * 10.0 ** (-dec) + 1e-9
    return any(abs(float(token) - k) <= tol for k in known)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def is_valid_hex64(val: Any) -> bool:
    if not isinstance(val, str) or len(val) != 64:
        return False
    if val == "0" * 64 or len(set(val)) < 6:
        return False
    for ch in val:
        if ch not in "0123456789abcdef":
            return False
    return True


def is_finite_num(val: Any) -> bool:
    if isinstance(val, bool):
        return False
    if not isinstance(val, (int, float)):
        return False
    return math.isfinite(float(val))


def lnB_to_sigma(ln_b: float) -> float:
    if ln_b <= 0.0:
        return 0.0
    return math.sqrt(2.0 * ln_b)


def load_json_checked(path: Path, label: str, errors: list[str]) -> Any:
    if not path.is_file():
        errors.append(f"MISSING_FILE: {label} ({path.name})")
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        errors.append(f"INVALID_JSON: {label}: {exc}")
        return None


def check_npz_integrity(path: Path, expected_keys: tuple[str, ...], errors: list[str]) -> bool:
    if not path.is_file():
        errors.append(f"MISSING_NPZ: {path.name}")
        return False
    try:
        with zipfile.ZipFile(path, "r") as zf:
            names = set(zf.namelist())
            for k in expected_keys:
                if f"{k}.npy" not in names:
                    errors.append(f"NPZ_MISSING_KEY: {path.name} missing {k}.npy")
                    return False
        return True
    except Exception as exc:
        errors.append(f"NPZ_CORRUPT: {path.name}: {exc}")
        return False


def compute_workspace_bytes(ws: Path) -> int:
    total = 0
    for root, dirs, files in os.walk(ws):
        dirs[:] = [d for d in dirs if d != "__pycache__" and d != ".git"]
        for fn in files:
            fp = Path(root) / fn
            try:
                if not fp.is_symlink():
                    total += fp.stat().st_size
            except OSError:
                pass
    return total


def check_hygiene_and_ast(ws: Path, errors: list[str]) -> dict[str, Any]:
    bad_dashes: list[str] = []
    assert_files: list[str] = []
    path_leaks: list[str] = []
    text_exts = {".md", ".py", ".json", ".jsonl", ".txt", ".csv"}
    public_docs = {
        "README.md",
        ".zenodo.json",
        "FINAL_REPORT.md",
        "RIVAL_TABLE.md",
        "DEAD_ENDS.md",
        "ROUND_0/CLEAN_PIVOT_SPEC.md",
        "ROUND_4/CLEANROOM_AUDIT_REPORT.md",
    }
    user_prefix = chr(47) + "Users" + chr(47)
    home_prefix = chr(47) + "home" + chr(47)

    py_count = 0
    text_count = 0
    for root, dirs, files in os.walk(ws):
        dirs[:] = [d for d in dirs if d not in (".venv", "__pycache__", ".git")]
        for fn in sorted(files):
            fp = Path(root) / fn
            rel = fp.relative_to(ws).as_posix()
            if fp.is_symlink():
                errors.append(f"SYMLINK_NOT_ALLOWED: {rel}")
                continue
            ext = fp.suffix.lower()
            if ext in text_exts:
                text_count += 1
                try:
                    txt = fp.read_text(encoding="utf-8")
                except Exception as exc:
                    errors.append(f"UTF8_READ_ERROR: {rel}: {exc}")
                    continue
                escaped = ext in (".json", ".jsonl") and re.search(r"\\u201[34]", txt)
                if "\u2013" in txt or "\u2014" in txt or escaped:
                    bad_dashes.append(rel)
                if rel in public_docs and (user_prefix in txt or home_prefix in txt):
                    path_leaks.append(rel)
            if ext == ".py":
                py_count += 1
                try:
                    tree = ast.parse(fp.read_text(encoding="utf-8"), filename=rel)
                except SyntaxError as exc:
                    errors.append(f"PY_SYNTAX_ERROR: {rel}: {exc}")
                    continue
                for node in ast.walk(tree):
                    if isinstance(node, ast.Assert):
                        assert_files.append(f"{rel}:{getattr(node, 'lineno', 0)}")
                        break

    if bad_dashes:
        errors.append(f"HYGIENE_UNICODE_DASHES: found U+2013/U+2014 in {bad_dashes[:10]}")
    if assert_files:
        errors.append(f"OPTIMIZATION_UNSAFE_ASSERT: ast.Assert found in {assert_files[:10]}")
    if path_leaks:
        errors.append(f"PRIVACY_LOCAL_PATH_LEAK: local path found in {path_leaks}")

    return {
        "py_files_scanned": py_count,
        "text_files_scanned": text_count,
        "unicode_dash_violations": bad_dashes,
        "ast_assert_violations": assert_files,
        "local_path_leaks": path_leaks,
        "passed": (not bad_dashes and not assert_files and not path_leaks),
    }


def check_custody_and_inventory(ws: Path, self_path: Path, errors: list[str], round0_only: bool) -> dict[str, Any]:
    m1 = load_json_checked(ws / "ROUND_0/parent_custody_manifest.json", "parent_custody_manifest.json", errors)
    m2 = load_json_checked(ws / "ROUND_0/parent_wasp39b_soss_custody.json", "parent_wasp39b_soss_custody.json", errors)
    priors = load_json_checked(ws / "ROUND_0/target_ephemerides_and_priors.json", "target_ephemerides_and_priors.json", errors)

    # Load optional UNSHIPPED_INPUTS.json for bulk .npz cubes omitted from compact git archive
    unshipped_map: dict[str, dict[str, Any]] = {}
    unshipped_path = ws / "UNSHIPPED_INPUTS.json"
    if unshipped_path.is_file():
        uobj = load_json_checked(unshipped_path, "UNSHIPPED_INPUTS.json", errors)
        if isinstance(uobj, dict) and isinstance(uobj.get("inputs"), list):
            for entry in uobj["inputs"]:
                if isinstance(entry, dict) and isinstance(entry.get("path"), str):
                    if (
                        is_valid_hex64(entry.get("sha256", ""))
                        and isinstance(entry.get("reason"), str) and entry["reason"].strip()
                        and isinstance(entry.get("regeneration_command"), str) and entry["regeneration_command"].strip()
                    ):
                        unshipped_map[entry["path"]] = entry

    for rel, want in FROZEN_INPUT_SHA256.items():
        fp = ws / rel
        if not want:
            errors.append(f"FROZEN_PIN_UNSET: {rel}")
        elif fp.is_file():
            if sha256_file(fp) != want:
                errors.append(f"FROZEN_INPUT_MISMATCH: {rel}")
        elif rel.startswith("data/cubes/") and rel in unshipped_map and unshipped_map[rel].get("sha256") == want:
            pass
        else:
            errors.append(f"FROZEN_INPUT_MISMATCH: {rel}")
    extra = sorted(p.name for p in (ws / "verifier").iterdir() if p.name != "verify_lab03.py") if (ws / "verifier").is_dir() else ["(no verifier dir)"]
    if extra:
        errors.append(f"VERIFIER_DIR_NOT_CLEAN: {extra}")

    if priors is not None:
        planets = priors.get("planets", {})
        if not isinstance(planets, dict):
            errors.append("PRIORS_INVALID: planets not dict")
        else:
            for t in REQUIRED_ALL_TARGETS:
                if t not in planets:
                    errors.append(f"PRIORS_MISSING_TARGET: {t}")

    present_cubes: dict[str, dict[str, Any]] = {}
    declared_unshipped_cubes: dict[str, dict[str, Any]] = {}
    pruned_raws: dict[str, dict[str, Any]] = {}
    raw_bytes_sum = 0
    extractor_ok = (ws / "scripts/extract_x1dints_cube.py").is_file()

    def _valid_unshipped_cube(rel_path: str, exp_sha: str, exp_sz: int) -> bool:
        entry = unshipped_map.get(rel_path)
        if not isinstance(entry, dict):
            return False
        if entry.get("sha256") != exp_sha or entry.get("size_bytes") != exp_sz:
            return False
        cmd = str(entry.get("regeneration_command", ""))
        return (
            extractor_ok
            and "scripts/extract_x1dints_cube.py" in cmd
            and "--skip-output-verify" not in cmd
            and "--skip-input-hash" not in cmd
        )

    if isinstance(m1, dict):
        files = m1.get("files", [])
        if not isinstance(files, list) or len(files) < 18:
            errors.append("CUSTODY_M1_INCOMPLETE: expected >= 18 entries (9 raw + 9 present)")
        else:
            for entry in files:
                st = entry.get("status")
                rel = entry.get("relative_path", "")
                sha = entry.get("sha256", "")
                sz = entry.get("size_bytes", 0)
                if st == "pruned_after_extraction":
                    if not is_valid_hex64(sha):
                        errors.append(f"PRUNED_SHA_INVALID: {rel}")
                    if not isinstance(sz, int) or sz <= 0:
                        errors.append(f"PRUNED_SIZE_INVALID: {rel}")
                    if not entry.get("mast_uri") or not entry.get("download_url") or not entry.get("derived_product"):
                        errors.append(f"PRUNED_METADATA_MISSING: {rel}")
                    raw_bytes_sum += int(sz) if isinstance(sz, int) else 0
                    pruned_raws[rel] = {"sha256": sha, "size_bytes": sz, "derived_product": entry.get("derived_product")}
                elif st == "present":
                    if not is_valid_hex64(sha):
                        errors.append(f"PRESENT_SHA_INVALID: {rel}")
                    fp = ws / rel
                    meta_cube = {"sha256": sha, "size_bytes": sz, "obs_id": entry.get("obs_id", "")}
                    if fp.is_file():
                        actual_sha = sha256_file(fp)
                        actual_sz = fp.stat().st_size
                        if actual_sha != sha:
                            errors.append(f"CUBE_SHA_MISMATCH: {rel} expected {sha[:16]} got {actual_sha[:16]}")
                        if actual_sz != sz:
                            errors.append(f"CUBE_SIZE_MISMATCH: {rel} expected {sz} got {actual_sz}")
                        check_npz_integrity(fp, (), errors)
                        present_cubes[rel] = meta_cube
                    elif _valid_unshipped_cube(rel, sha, sz):
                        declared_unshipped_cubes[rel] = meta_cube
                    else:
                        errors.append(f"MISSING_CUBE: {rel}")

    if isinstance(m2, dict):
        raw_sha2 = m2.get("raw_sha256", "")
        raw_sz2 = m2.get("raw_bytes", 0)
        cube_rel2 = m2.get("cube_path", "")
        cube_sha2 = m2.get("cube_sha256", "")
        cube_sz2 = m2.get("cube_bytes", 0)
        if not is_valid_hex64(raw_sha2):
            errors.append("SOSS_RAW_SHA_INVALID: jw01366-o001")
        if not is_valid_hex64(cube_sha2):
            errors.append("SOSS_CUBE_SHA_INVALID: jw01366-o001")
        if not isinstance(raw_sz2, int) or raw_sz2 <= 0:
            errors.append("SOSS_RAW_SIZE_INVALID: jw01366-o001")
        else:
            raw_bytes_sum += raw_sz2
        fp2 = ws / cube_rel2
        meta_cube2 = {"sha256": cube_sha2, "size_bytes": cube_sz2, "obs_id": m2.get("obs_id", "")}
        if fp2.is_file():
            actual_sha2 = sha256_file(fp2)
            actual_sz2 = fp2.stat().st_size
            if actual_sha2 != cube_sha2:
                errors.append(f"SOSS_CUBE_SHA_MISMATCH: {cube_rel2} expected {cube_sha2[:16]} got {actual_sha2[:16]}")
            if actual_sz2 != cube_sz2:
                errors.append(f"SOSS_CUBE_SIZE_MISMATCH: {cube_rel2} expected {cube_sz2} got {actual_sz2}")
            check_npz_integrity(fp2, (), errors)
            present_cubes[cube_rel2] = meta_cube2
        elif _valid_unshipped_cube(cube_rel2, cube_sha2, cube_sz2):
            declared_unshipped_cubes[cube_rel2] = meta_cube2
        else:
            errors.append(f"MISSING_SOSS_CUBE: {cube_rel2}")
        pruned_raws[f"data/tmp_raw/{m2.get('obs_id', '')}_x1dints.fits"] = {
            "sha256": raw_sha2,
            "size_bytes": raw_sz2,
            "derived_product": cube_rel2,
        }

    accounted_cubes = {**present_cubes, **declared_unshipped_cubes}
    if len(accounted_cubes) != 10:
        errors.append(f"CUBE_COUNT_MISMATCH: expected 10 accounted cubes, found {len(accounted_cubes)} (present={len(present_cubes)}, declared_unshipped={len(declared_unshipped_cubes)})")
    if len(pruned_raws) != 10:
        errors.append(f"RAW_COUNT_MISMATCH: expected 10 pruned raw entries, found {len(pruned_raws)}")
    if raw_bytes_sum != EXPECTED_RAW_FITS_TOTAL_BYTES:
        errors.append(f"RAW_BYTES_TOTAL_MISMATCH: expected {EXPECTED_RAW_FITS_TOTAL_BYTES}, got {raw_bytes_sum}")

    # Verify all 10 required obs prefixes are represented
    all_obs_text = " ".join(accounted_cubes.keys())
    for obs in REQUIRED_USABLE_OBS + REQUIRED_EXCLUDED_OBS:
        if obs not in all_obs_text:
            errors.append(f"MISSING_REQUIRED_VISIT_CUBE: {obs}")

    # Check verifier mode and self-hash
    self_sha = sha256_file(self_path)
    self_mode = stat.S_IMODE(self_path.stat().st_mode)
    receipt_checked = False

    if not round0_only:
        if self_mode not in (0o444, 0o644):
            errors.append(f"VERIFIER_BAD_MODE: mode is {oct(self_mode)} (expected 0o444 or 0o644)")

        receipt = load_json_checked(ws / "CUSTODY_RECEIPT.json", "CUSTODY_RECEIPT.json", errors)
        if isinstance(receipt, dict):
            receipt_checked = True
            r_files = receipt.get("files", {})
            r_pruned = receipt.get("pruned_raw_fits", {})
            if not isinstance(r_files, dict) or len(r_files) < 25:
                errors.append("CUSTODY_RECEIPT_INCOMPLETE: fewer than 25 sealed files")
            else:
                # Must bind verifier itself
                v_entry = r_files.get("verifier/verify_lab03.py")
                if not isinstance(v_entry, dict) or v_entry.get("sha256") != self_sha:
                    errors.append("VERIFIER_SELF_HASH_MISMATCH: verifier modified relative to CUSTODY_RECEIPT.json")

                required_sealed = (
                    "verifier/verify_lab03.py",
                    "scripts/extract_x1dints_cube.py",
                    "UNSHIPPED_INPUTS.json",
                    "FINAL_REPORT.md",
                    "RIVAL_TABLE.md",
                    "DEAD_ENDS.md",
                    "ROUND_0/CLEAN_PIVOT_SPEC.md",
                    "ROUND_0/parent_custody_manifest.json",
                    "ROUND_0/parent_wasp39b_soss_custody.json",
                    "ROUND_0/target_ephemerides_and_priors.json",
                    "ROUND_1/reduction_summary.json",
                    "ROUND_1/pipelineB_spectra.json",
                    "ROUND_1/hitran_ch4_audit.json",
                    "ROUND_2/pipelineA_converged_retrieval.json",
                    "ROUND_2/pipelineB_retrieval.json",
                    "ROUND_3/controls_validation.json",
                    "ROUND_3/blind_injection_audit.json",
                    "ROUND_3/pipelineB_endtoend_lc_injection_audit.json",
                    "ROUND_3/exclusions_vs_sensitivity_ledger.json",
                    "ROUND_4/cleanroom_audit_results.json",
                    "ROUND_4/CLEANROOM_AUDIT_REPORT.md",
                    "figures/figure_data.json",
                    *REQUIRED_FIGURES,
                    *REQUIRED_OPACITIES,
                )
                for req_rel in required_sealed:
                    if req_rel not in r_files:
                        errors.append(f"RECEIPT_MISSING_REQUIRED_FILE: {req_rel}")

                # Allow restored unshipped cubes ONLY when exact size + SHA-256 match
                # both UNSHIPPED_INPUTS.json and CUSTODY_RECEIPT.json["unshipped_extracted_cubes"]
                r_unshipped = receipt.get("unshipped_extracted_cubes", {})
                verified_restored_cubes: set[str] = set()
                if isinstance(r_unshipped, dict):
                    for rel, meta in present_cubes.items():
                        if rel in r_files:
                            continue
                        ru = r_unshipped.get(rel)
                        uu = unshipped_map.get(rel)
                        fp = ws / rel
                        if (
                            isinstance(ru, dict)
                            and isinstance(uu, dict)
                            and fp.is_file()
                            and ru.get("sha256") == meta["sha256"]
                            and ru.get("size_bytes") == meta["size_bytes"]
                            and uu.get("sha256") == meta["sha256"]
                            and uu.get("size_bytes") == meta["size_bytes"]
                            and fp.stat().st_size == meta["size_bytes"]
                            and sha256_file(fp) == meta["sha256"]
                        ):
                            verified_restored_cubes.add(rel)

                # Receipt and disk must list exactly the same files (plus any verified-exact restored cubes)
                on_disk = set()
                for root, dirs, names in os.walk(ws):
                    dirs[:] = [d for d in dirs if d not in (".venv", "__pycache__", ".git")]
                    on_disk.update((Path(root) / n).relative_to(ws).as_posix() for n in names if n != ".DS_Store")
                for rel in sorted(on_disk - set(r_files) - set(UNSEALED_OK) - verified_restored_cubes):
                    errors.append(f"UNSEALED_FILE_ON_DISK: {rel}")

                # Verify every file listed in receipt matches disk
                for rel, meta in r_files.items():
                    if Path(rel).is_absolute() or ".." in Path(rel).parts:
                        errors.append(f"RECEIPT_PATH_ESCAPE: {rel}")
                        continue
                    if not isinstance(meta, dict):
                        errors.append(f"RECEIPT_BAD_ENTRY: {rel}")
                        continue
                    exp_sha = meta.get("sha256", "")
                    exp_sz = meta.get("size_bytes", -1)
                    if not is_valid_hex64(exp_sha):
                        errors.append(f"RECEIPT_INVALID_SHA: {rel}")
                        continue
                    fp = ws / rel
                    if not fp.is_file():
                        errors.append(f"RECEIPT_FILE_MISSING_ON_DISK: {rel}")
                        continue
                    act_sha = sha256_file(fp)
                    act_sz = fp.stat().st_size
                    if act_sha != exp_sha:
                        errors.append(f"RECEIPT_SHA_MISMATCH: {rel} expected {exp_sha[:16]} got {act_sha[:16]}")
                    if act_sz != exp_sz:
                        errors.append(f"RECEIPT_SIZE_MISMATCH: {rel} expected {exp_sz} got {act_sz}")

            # Verify pruned raw FITS digests in receipt match parent manifests
            if not isinstance(r_pruned, dict) or len(r_pruned) != 10:
                errors.append("RECEIPT_PRUNED_RAW_INCOMPLETE: expected 10 pruned raw FITS entries")
            else:
                for rel, meta in pruned_raws.items():
                    rm = r_pruned.get(rel)
                    if not isinstance(rm, dict) or rm.get("sha256") != meta["sha256"] or rm.get("size_bytes") != meta["size_bytes"]:
                        errors.append(f"RECEIPT_PRUNED_MISMATCH: {rel}")

    return {
        "n_present_cubes": len(present_cubes),
        "n_declared_unshipped_cubes": len(declared_unshipped_cubes),
        "n_accounted_cubes": len(accounted_cubes),
        "n_pruned_raw_fits": len(pruned_raws),
        "raw_fits_total_bytes": raw_bytes_sum,
        "verifier_sha256": self_sha,
        "verifier_mode_octal": oct(self_mode),
        "custody_receipt_checked": receipt_checked,
    }


def count_zero_wave_rows_in_npz(path: Path, key: str, errors: list[str]) -> Optional[int]:
    """Pure-stdlib reader for 3D float32/float64 .npy inside .npz counting all-zero axis-0 rows."""
    try:
        with zipfile.ZipFile(path, "r") as zf:
            raw = zf.read(f"{key}.npy")
        if len(raw) < 12 or raw[:6] != b"\x93NUMPY":
            errors.append(f"NPY_BAD_MAGIC: {path.name}:{key}")
            return None
        major, _minor = raw[6], raw[7]
        if major == 1:
            hlen = struct.unpack("<H", raw[8:10])[0]
            hstart = 10
        elif major in (2, 3):
            hlen = struct.unpack("<I", raw[8:12])[0]
            hstart = 12
        else:
            errors.append(f"NPY_UNSUPPORTED_VERSION: {path.name}:{key} v{major}")
            return None
        hdr = ast.literal_eval(raw[hstart : hstart + hlen].decode("latin1").strip())
        descr = str(hdr["descr"])
        shape = tuple(int(x) for x in hdr["shape"])
        if len(shape) != 3:
            errors.append(f"NPY_UNEXPECTED_SHAPE: {path.name}:{key} {shape}")
            return None
        if descr in ("<f4", "=f4", "f4"):
            typecode = "f"
        elif descr in ("<f8", "=f8", "f8"):
            typecode = "d"
        else:
            errors.append(f"NPY_UNSUPPORTED_DTYPE: {path.name}:{key} {descr}")
            return None
        arr = array.array(typecode)
        arr.frombytes(raw[hstart + hlen :])
        if sys.byteorder == "big":
            arr.byteswap()
        n0, n1, n2 = shape
        stride = n1 * n2
        if len(arr) != n0 * stride:
            errors.append(f"NPY_TRUNCATED: {path.name}:{key}")
            return None
        zeros = 0
        for i in range(n0):
            base = i * stride
            row = arr[base : base + stride]
            if not any(row):
                zeros += 1
        return zeros
    except Exception as exc:
        errors.append(f"NPY_READ_ERROR: {path.name}:{key}: {exc}")
        return None


def check_opacities_and_hitran(ws: Path, errors: list[str]) -> dict[str, Any]:
    for rel in REQUIRED_OPACITIES:
        fp = ws / rel
        if not fp.is_file():
            errors.append(f"MISSING_OPACITY_FILE: {rel}")
    v2_path = ws / "data/opacities/opacities_hitran_verified_v2.npz"
    v3_path = ws / "data/opacities/opacities_hitran_verified_v3_ch4fixed.npz"
    check_npz_integrity(
        v3_path,
        ("wave_um", "T_grid_K", "P_grid_Pa", "sigma_CH4_m2", "sigma_CO2_m2", "sigma_O3_m2", "sigma_H2O_m2", "sigma_H2S_m2", "sigma_SO2_m2"),
        errors,
    )
    hsum = load_json_checked(ws / "data/opacities/hitran_reference_sums.json", "hitran_reference_sums.json", errors)
    audit = load_json_checked(ws / "ROUND_1/hitran_ch4_audit.json", "hitran_ch4_audit.json", errors)
    out: dict[str, Any] = {}
    if isinstance(hsum, dict):
        co2_43 = hsum.get("co2_2250_2400_exotransmit_vs_hitran")
        co2_27 = hsum.get("co2_3550_3750_exotransmit_vs_hitran")
        o3_96 = hsum.get("o3_980_1080_exotransmit_vs_hitran")
        o3_48 = hsum.get("o3_2050_2140_exotransmit_vs_hitran")
        rep_co2_43 = hsum.get("co2_2250_2400_exomolop_vs_hitran")
        for name, val, lo, hi in (
            ("co2_43_ratio", co2_43, 0.24, 0.28),
            ("co2_27_ratio", co2_27, 0.27, 0.31),
            ("o3_96_ratio", o3_96, 9.8, 10.3),
            ("o3_48_ratio", o3_48, 9.4, 10.0),
            ("rep_co2_43_ratio", rep_co2_43, 0.50, 0.62),
        ):
            if not is_finite_num(val) or not (lo <= float(val) <= hi):
                errors.append(f"HITRAN_RATIO_OUT_OF_RANGE: {name}={val} not in [{lo}, {hi}]")
            else:
                out[name] = float(val)
        sources = hsum.get("archived_hitran_sources", [])
        if not isinstance(sources, list) or len(sources) < 4:
            errors.append("HITRAN_SOURCES_INCOMPLETE: expected >= 4 archived HITRAN line-list references")
        else:
            for src in sources:
                if not is_valid_hex64(src.get("sha256", "")) or not is_finite_num(src.get("sum_S_296K_cm_per_mol")):
                    errors.append(f"HITRAN_SOURCE_INVALID: {src.get('band', 'unknown')}")

    # Direct binary inspection of sigma_CH4_m2 inside v2 and v3_ch4fixed .npz files
    direct_v2_zeros = count_zero_wave_rows_in_npz(v2_path, "sigma_CH4_m2", errors) if v2_path.is_file() else None
    direct_v3_zeros = count_zero_wave_rows_in_npz(v3_path, "sigma_CH4_m2", errors) if v3_path.is_file() else None
    if direct_v2_zeros != 265:
        errors.append(f"DIRECT_NPZ_CH4_GAP_V2_MISMATCH: expected 265 zero rows, got {direct_v2_zeros}")
    if direct_v3_zeros != 0:
        errors.append(f"DIRECT_NPZ_CH4_GAP_V3_UNRESOLVED: expected 0 zero rows, got {direct_v3_zeros}")
    out["direct_npz_ch4_zeros_v2"] = direct_v2_zeros
    out["direct_npz_ch4_zeros_v3"] = direct_v3_zeros

    if isinstance(audit, dict):
        v2_zeros = audit.get("ch4_zero_count_v2")
        v3_zeros = audit.get("ch4_zero_count_v3_ch4fixed")
        if v2_zeros != 265:
            errors.append(f"CH4_GAP_V2_UNEXPECTED: expected 265 zero points, got {v2_zeros}")
        if v3_zeros != 0:
            errors.append(f"CH4_GAP_V3_UNRESOLVED: expected 0 zero points in v3_ch4fixed, got {v3_zeros}")
        out["ch4_zero_count_v2"] = v2_zeros
        out["ch4_zero_count_v3_ch4fixed"] = v3_zeros
    return out


def check_round2_retrievals(ws: Path, errors: list[str]) -> dict[str, Any]:
    pa = load_json_checked(ws / "ROUND_2/pipelineA_converged_retrieval.json", "pipelineA_converged_retrieval.json", errors)
    pb = load_json_checked(ws / "ROUND_2/pipelineB_retrieval.json", "pipelineB_retrieval.json", errors)
    summary: dict[str, Any] = {}
    disclose: list[str] = []
    a_c2: dict[str, float] = {}
    a_c1: dict[str, dict[str, float]] = {t: {} for t in REQUIRED_LEAD_TARGETS}
    summary["must_disclose"] = disclose

    if isinstance(pa, dict):
        outcome = pa.get("outcome_classification")
        if outcome not in ("CALIBRATED_NULL_VERIFIED", "OBSERVATIONAL_CALIBRATED"):
            errors.append(f"PA_INVALID_OUTCOME: {outcome}")
        summary["outcome_classification"] = outcome

        # Check Pass-1 historical H2S +5.209 disclosure
        hist = pa.get("pass1_historical_disclosure", {})
        if not isinstance(hist, dict):
            errors.append("PA_MISSING_PASS1_DISCLOSURE")
        else:
            h_lnb = hist.get("lnB_H2S_loo")
            h_full = hist.get("lnB_full_vs_null")
            if not is_finite_num(h_lnb) or abs(float(h_lnb) - 5.209) > 0.02:
                errors.append(f"PA_PASS1_H2S_DISCLOSURE_MISMATCH: got {h_lnb}")
            if not is_finite_num(h_full) or abs(float(h_full) - (-9.114)) > 0.02:
                errors.append(f"PA_PASS1_NULL_DISCLOSURE_MISMATCH: got {h_full}")

        targets = pa.get("targets", {})
        if not isinstance(targets, dict):
            errors.append("PA_MISSING_TARGETS")
        else:
            for req_t in REQUIRED_LEAD_TARGETS:
                if req_t not in targets:
                    errors.append(f"PA_MISSING_LEAD_TARGET: {req_t}")

            # Converged multi-seed L 98-59 d check
            l98 = targets.get("L 98-59 d")
            if not isinstance(l98, dict):
                errors.append("PA_L98_INVALID: target is not an object")
            else:
                runs = l98.get("multi_seed_runs", [])
                if not isinstance(runs, list) or len(runs) < 3:
                    errors.append("PA_L98_MULTISEED_INCOMPLETE: expected >= 3 converged seeds")
                else:
                    seeds_seen: set[int] = set()
                    lnb_vals: list[float] = []
                    h2s_vals: list[float] = []
                    for r in runs:
                        sd = r.get("seed")
                        if not isinstance(sd, int) or sd in seeds_seen:
                            errors.append(f"PA_L98_DUPLICATE_OR_BAD_SEED: {sd}")
                        else:
                            seeds_seen.add(sd)
                        if not isinstance(r.get("nlive"), int) or r["nlive"] < 300:
                            errors.append(f"PA_L98_NLIVE_TOO_LOW: seed {sd} nlive={r.get('nlive')}")
                        if not is_finite_num(r.get("dlogz")) or not (0.0 < float(r["dlogz"]) <= 0.05):
                            errors.append(f"PA_L98_DLOGZ_TOO_HIGH: seed {sd} dlogz={r.get('dlogz')}")
                        if r.get("hit_maxcall") is not False:
                            errors.append(f"PA_L98_HIT_MAXCALL: seed {sd}")
                        lnz_f = r.get("lnZ_full_atmo_tlse_gp")
                        lnz_n = r.get("lnZ_null_tlse_gp")
                        lnb_rep = r.get("lnB_atmo_vs_tlse_gp")
                        if not (is_finite_num(lnz_f) and is_finite_num(lnz_n) and is_finite_num(lnb_rep)):
                            errors.append(f"PA_L98_NONFINITE: seed {sd}")
                            continue
                        recomp = float(lnz_f) - float(lnz_n)
                        if abs(recomp - float(lnb_rep)) > 0.02:
                            errors.append(f"PA_L98_LNB_ARITH_MISMATCH: seed {sd} recomp={recomp:.3f} vs {lnb_rep}")
                        lnb_vals.append(recomp)
                        a_c2["L 98-59 d"] = min(recomp, a_c2.get("L 98-59 d", math.inf))
                        if outcome == "CALIBRATED_NULL_VERIFIED" and recomp >= 5.0:
                            errors.append(f"PA_L98_NULL_CONTRADICTION: seed {sd} lnB={recomp:.3f} >= 5.0")
                        elif recomp >= 3.0:
                            disclose.append(f"Pipeline A L 98-59 d seed {sd} joint lnB = {recomp:+.3f}")
                        loo = r.get("species_loo", {})
                        if not isinstance(loo, dict) or "H2S" not in loo or "SO2" not in loo:
                            errors.append(f"PA_L98_MISSING_SULFUR_LOO: seed {sd}")
                        else:
                            for sp, sdic in loo.items():
                                lnz_no = sdic.get("lnZ_without")
                                sp_lnb = sdic.get("lnB_full_vs_no_sp")
                                sp_sig = sdic.get("equiv_sigma")
                                if not (is_finite_num(lnz_no) and is_finite_num(sp_lnb) and is_finite_num(sp_sig)):
                                    errors.append(f"PA_L98_LOO_NONFINITE: seed {sd} {sp}")
                                    continue
                                r_sp = float(lnz_f) - float(lnz_no)
                                if abs(r_sp - float(sp_lnb)) > 0.02:
                                    errors.append(f"PA_L98_LOO_ARITH_MISMATCH: seed {sd} {sp}")
                                if abs(lnB_to_sigma(r_sp) - float(sp_sig)) > 0.08:
                                    errors.append(f"PA_L98_SIGMA_MISMATCH: seed {sd} {sp} sig={sp_sig} vs {lnB_to_sigma(r_sp):.2f}")
                                a_c1["L 98-59 d"][sp] = min(r_sp, a_c1["L 98-59 d"].get(sp, math.inf))
                                if r_sp >= 5.0:
                                    disclose.append(f"Pipeline A L 98-59 d seed {sd} {sp} C1 crossing lnB = {r_sp:+.3f}")
                                if sp == "H2S":
                                    h2s_vals.append(r_sp)
                    if lnb_vals:
                        mean_lnb = sum(lnb_vals) / len(lnb_vals)
                        spread = max(lnb_vals) - min(lnb_vals)
                        if spread > 1.5:
                            errors.append(f"PA_L98_UNCONVERGED_SPREAD: {spread:.3f} > 1.5")
                        cons = l98.get("consensus", {})
                        if not is_finite_num(cons.get("lnB_atmo_vs_tlse_gp_mean")) or abs(float(cons["lnB_atmo_vs_tlse_gp_mean"]) - mean_lnb) > 0.05:
                            errors.append("PA_L98_CONSENSUS_MEAN_MISMATCH")
                        summary["pa_l98_lnB_mean"] = round(mean_lnb, 3)
                        summary["pa_l98_h2s_lnB_mean"] = round(sum(h2s_vals) / len(h2s_vals), 3) if h2s_vals else 0.0

            # Check TOI-1468 c and TOI-700 d in Pipeline A
            for lt in ("TOI-1468 c", "TOI-700 d"):
                td = targets.get(lt)
                if not isinstance(td, dict):
                    errors.append(f"PA_LEAD_INVALID: {lt} is not an object")
                    continue
                mods = td.get("models", {})
                bf = td.get("bayes_factors", {})
                m_null = mods.get("M2_flat_tlse_gp", {})
                m_full = mods.get("M4_full_atmo_tlse_gp", {})
                lnz_n = m_null.get("lnZ")
                lnz_f = m_full.get("lnZ")
                lnb_rep = bf.get("lnB_atmo_vs_tlse_gp")
                sig_rep = bf.get("atmo_over_tlse_gp_sigma")
                if not (is_finite_num(lnz_n) and is_finite_num(lnz_f) and is_finite_num(lnb_rep) and is_finite_num(sig_rep)):
                    errors.append(f"PA_LEAD_NONFINITE: {lt}")
                    continue
                recomp = float(lnz_f) - float(lnz_n)
                if abs(recomp - float(lnb_rep)) > 0.02:
                    errors.append(f"PA_LEAD_LNB_ARITH_MISMATCH: {lt} recomp={recomp:.3f} vs {lnb_rep}")
                if abs(lnB_to_sigma(recomp) - float(sig_rep)) > 0.08:
                    errors.append(f"PA_LEAD_SIGMA_MISMATCH: {lt} sig={sig_rep} vs {lnB_to_sigma(recomp):.2f}")
                a_c2[lt] = recomp
                if outcome == "CALIBRATED_NULL_VERIFIED" and recomp >= 5.0:
                    errors.append(f"PA_LEAD_NULL_CONTRADICTION: {lt} lnB={recomp:.3f} sig={sig_rep}")
                elif recomp >= 3.0:
                    disclose.append(f"Pipeline A {lt} joint lnB = {recomp:+.3f}")
                summary[f"pa_{lt}_lnB"] = round(recomp, 3)

                loo = td.get("species_loo", {})
                if not isinstance(loo, dict) or len(loo) < 3:
                    errors.append(f"PA_LEAD_LOO_INCOMPLETE: {lt}")
                else:
                    for sp, sdic in loo.items():
                        lnz_no = sdic.get("lnZ_without")
                        sp_lnb = sdic.get("lnB_full_vs_no_sp")
                        sp_sig = sdic.get("equiv_sigma")
                        if not (is_finite_num(lnz_no) and is_finite_num(sp_lnb) and is_finite_num(sp_sig)):
                            errors.append(f"PA_LEAD_LOO_NONFINITE: {lt} {sp}")
                            continue
                        r_sp = float(lnz_f) - float(lnz_no)
                        if abs(r_sp - float(sp_lnb)) > 0.02:
                            errors.append(f"PA_LEAD_LOO_ARITH_MISMATCH: {lt} {sp}")
                        if abs(lnB_to_sigma(r_sp) - float(sp_sig)) > 0.08:
                            errors.append(f"PA_LEAD_LOO_SIGMA_MISMATCH: {lt} {sp}")
                        a_c1[lt][sp] = r_sp
                        if r_sp >= 5.0:
                            disclose.append(f"Pipeline A {lt} {sp} C1 crossing lnB = {r_sp:+.3f}")

    # Check Pipeline B
    if isinstance(pb, dict):
        pb_targets = pb.get("targets", {})
        if not isinstance(pb_targets, dict):
            errors.append("PB_MISSING_TARGETS")
        else:
            for req_t in REQUIRED_LEAD_TARGETS:
                td = pb_targets.get(req_t)
                if not isinstance(td, dict):
                    errors.append(f"PB_MISSING_LEAD_TARGET: {req_t}")
                    continue
                lnz_n = td.get("lnZ_flat_tlse_gp")
                lnz_f = td.get("lnZ_full_atmo_tlse_gp")
                lnb_rep = td.get("lnB_full_vs_tlse_gp")
                if not (is_finite_num(lnz_n) and is_finite_num(lnz_f) and is_finite_num(lnb_rep)):
                    errors.append(f"PB_LEAD_NONFINITE: {req_t}")
                    continue
                recomp = float(lnz_f) - float(lnz_n)
                if abs(recomp - float(lnb_rep)) > 0.03:
                    errors.append(f"PB_LEAD_LNB_ARITH_MISMATCH: {req_t} recomp={recomp:.3f} vs {lnb_rep}")
                if summary.get("outcome_classification") == "CALIBRATED_NULL_VERIFIED" and recomp >= 5.0:
                    errors.append(f"PB_LEAD_NULL_CONTRADICTION: {req_t} lnB={recomp:.3f}")
                elif recomp >= 3.0:
                    disclose.append(f"Pipeline B {req_t} joint lnB = {recomp:+.3f}")
                summary[f"pb_{req_t}_lnB"] = round(recomp, 3)

                loo = td.get("species_loo", {})
                if not isinstance(loo, dict) or not loo:
                    errors.append(f"PB_LOO_MISSING: {req_t}")
                else:
                    for sp, val in loo.items():
                        if not is_finite_num(val):
                            errors.append(f"PB_LOO_NONFINITE: {req_t} {sp}")
                            continue
                        if float(val) >= 5.0:
                            disclose.append(f"Pipeline B {req_t} {sp} C1 crossing lnB = {float(val):+.3f}")
                        # C1 + C2 + C3 in both pipelines, recomputed from evidence
                        rep = pa.get("visit_replication", {}).get(sp, {}) if isinstance(pa, dict) else {}
                        c3 = req_t != "L 98-59 d" or (
                            is_finite_num(rep.get("delta_sigma_v1_v2")) and abs(float(rep["delta_sigma_v1_v2"])) <= 2.0
                            and is_finite_num(rep.get("lnB_without_visit1")) and float(rep["lnB_without_visit1"]) > 0.0
                        )
                        if a_c1[req_t].get(sp, -math.inf) >= 5.0 and a_c2.get(req_t, -math.inf) >= 5.0 and recomp >= 5.0 and float(val) >= 4.0 and c3:
                            summary.setdefault("rule_detections", []).append(f"{req_t} {sp}")

        derived = "OBSERVATIONAL_CALIBRATED" if summary.get("rule_detections") else "CALIBRATED_NULL_VERIFIED"
        if summary.get("outcome_classification") != derived:
            errors.append(f"OUTCOME_RULE_MISMATCH: declared {summary.get('outcome_classification')} but C1-C3 give {derived}")

        # Check calibrated CLs exclusions (kills TOI-700 CLs 0.99 mutation!)
        cls_rows = pb.get("calibrated_cls_exclusions", [])
        if not isinstance(cls_rows, list) or len(cls_rows) < 8:
            errors.append("PB_CLS_EXCLUSIONS_INCOMPLETE: expected >= 8 calibrated CLs rows")
        else:
            found_toi700_mu43 = False
            found_toi700_ch4fixed = False
            found_toi700_mu324_v3 = False
            ids = [row.get("case_id") for row in cls_rows]
            if len(set(ids)) != len(ids) or None in ids:
                errors.append("PB_CLS_DUPLICATE_OR_MISSING_CASE_ID")
            ledger = load_json_checked(ws / "ROUND_3/exclusions_vs_sensitivity_ledger.json", "exclusions_vs_sensitivity_ledger.json", errors)
            key = ("case_id", "target", "CLs", "excluded_95", "n_sims")
            led_rows = ledger.get("calibrated_cls_exclusions") if isinstance(ledger, dict) else None
            if not isinstance(led_rows, list) or [[x.get(k) for k in key] for x in led_rows] != [[x.get(k) for k in key] for x in cls_rows]:
                errors.append("LEDGER_CLS_ROWS_DIFFER_FROM_PIPELINE_B")
            for row in cls_rows:
                cls_val = row.get("CLs")
                excl = row.get("excluded_95")
                if not isinstance(excl, bool):
                    errors.append(f"PB_CLS_FLAG_NOT_BOOL: {row.get('case_id')}")
                nsim = row.get("n_sims")
                if not is_finite_num(cls_val) or not (0.0 <= float(cls_val) <= 1.0):
                    errors.append(f"PB_CLS_INVALID: {row.get('case_id')}")
                    continue
                if not isinstance(nsim, int) or nsim < 1000:
                    errors.append(f"PB_CLS_NSIMS_LOW: {row.get('case_id')} n_sims={nsim}")
                for req_field in ("target", "composition", "mass_earth", "p_cloud_bar", "opacity_coverage"):
                    if req_field not in row:
                        errors.append(f"PB_CLS_MISSING_FIELD: {row.get('case_id')} missing {req_field}")
                if excl is True and float(cls_val) >= 0.05:
                    errors.append(f"PB_CLS_FLAG_CONTRADICTION: {row.get('case_id')} excluded_95=True but CLs={cls_val}")
                if excl is False and float(cls_val) < 0.05:
                    errors.append(f"PB_CLS_FLAG_CONTRADICTION: {row.get('case_id')} excluded_95=False but CLs={cls_val}")
                if row.get("target") == "TOI-700 d" and row.get("case_id") == "toi700d_clear_1pct_ch4_mu4p34_v2":
                    found_toi700_mu43 = True
                    if float(cls_val) >= 0.05 or excl is not True:
                        errors.append(f"PB_TOI700_MU43_CLS_FAILED: CLs={cls_val}")
                    summary["toi700d_cls_mu43_v2"] = float(cls_val)
                if row.get("target") == "TOI-700 d" and row.get("case_id") == "toi700d_clear_1pct_ch4_mu4p34_v3_ch4fixed":
                    found_toi700_ch4fixed = True
                    # Round 2 documented scientific finding: repairing the 1.59-2.07 um CH4 opacity gap
                    # removes the artificial v2 dip so mu=4.34 rises to CLs ~ 0.074 (not excluded at 95%).
                    if float(cls_val) < 0.05 or excl is not False:
                        errors.append(f"PB_TOI700_MU43_V3_CLS_UNEXPECTED: CLs={cls_val} excl={excl}")
                    summary["toi700d_cls_mu43_v3"] = float(cls_val)
                if row.get("target") == "TOI-700 d" and row.get("case_id") == "toi700d_clear_1pct_ch4_mu3p24_v3_ch4fixed":
                    found_toi700_mu324_v3 = True
                    if float(cls_val) >= 0.05 or excl is not True:
                        errors.append(f"PB_TOI700_MU324_V3_CLS_FAILED: CLs={cls_val}")
                    summary["toi700d_cls_mu324_v3"] = float(cls_val)
            if not found_toi700_mu43:
                errors.append("PB_MISSING_TOI700_MU43_V2_CLS")
            if not found_toi700_ch4fixed:
                errors.append("PB_MISSING_TOI700_MU43_V3_CH4FIXED_CLS")
            if not found_toi700_mu324_v3:
                errors.append("PB_MISSING_TOI700_MU324_V3_CH4FIXED_CLS")

    return summary


def check_round3_controls_and_injections(ws: Path, errors: list[str]) -> dict[str, Any]:
    ctrl = load_json_checked(ws / "ROUND_3/controls_validation.json", "controls_validation.json", errors)
    spec_inj = load_json_checked(ws / "ROUND_3/blind_injection_audit.json", "blind_injection_audit.json", errors)
    lc_inj = load_json_checked(ws / "ROUND_3/pipelineB_endtoend_lc_injection_audit.json", "pipelineB_endtoend_lc_injection_audit.json", errors)
    ledger = load_json_checked(ws / "ROUND_3/exclusions_vs_sensitivity_ledger.json", "exclusions_vs_sensitivity_ledger.json", errors)
    summary: dict[str, Any] = {}

    # 1. Positive & Negative Controls (C5)
    if isinstance(ctrl, dict):
        r2_hist = ctrl.get("positive_control_wasp39b_r2_history", {})
        if not isinstance(r2_hist, dict) or r2_hist.get("amended_with_soss") is not True:
            errors.append("CTRL_MISSING_WASP_R2_HISTORY_DISCLOSURE")
        else:
            if not is_finite_num(r2_hist.get("pipelineA_g395h_h2o_sigma")) or float(r2_hist["pipelineA_g395h_h2o_sigma"]) >= 5.0:
                errors.append("CTRL_WASP_R2_HISTORY_INVALID")
            for k, want in (("pipelineA_g395h_h2o_sigma", 3.22), ("pipelineB_g395h_h2o_sigma", 0.0)):
                if not is_finite_num(r2_hist.get(k)) or abs(float(r2_hist[k]) - want) > 0.005:
                    errors.append(f"CTRL_WASP_R2_HISTORY_MISMATCH: {k}={r2_hist.get(k)} expected {want}")

        pos = ctrl.get("positive_control_wasp39b", {})
        if not isinstance(pos, dict):
            errors.append("CTRL_MISSING_WASP39B")
        else:
            co2_sig = pos.get("co2_sigma")
            h2o_sig = pos.get("h2o_sigma")
            lnb_co2 = pos.get("ln_B_co2")
            lnb_h2o = pos.get("ln_B_h2o")
            base_ppm = pos.get("baseline_depth_ppm")
            for k, v in (("co2_sigma", co2_sig), ("h2o_sigma", h2o_sig), ("ln_B_co2", lnb_co2), ("ln_B_h2o", lnb_h2o), ("baseline_depth_ppm", base_ppm)):
                if not is_finite_num(v):
                    errors.append(f"CTRL_WASP_NONFINITE: {k}")
            if is_finite_num(co2_sig) and float(co2_sig) < 8.0:
                errors.append(f"C5_FAIL_CO2_SIGMA: {co2_sig} < 8.0")
            if is_finite_num(lnb_co2) and float(lnb_co2) < 32.0:
                errors.append(f"C5_FAIL_LN_B_CO2: {lnb_co2} < 32.0")
            if is_finite_num(h2o_sig) and float(h2o_sig) < 5.0:
                errors.append(f"C5_FAIL_H2O_SIGMA: {h2o_sig} < 5.0")
            if is_finite_num(lnb_h2o) and float(lnb_h2o) < 12.5:
                errors.append(f"C5_FAIL_LN_B_H2O: {lnb_h2o} < 12.5")
            if is_finite_num(co2_sig) and is_finite_num(lnb_co2):
                if abs(lnB_to_sigma(float(lnb_co2)) - float(co2_sig)) > 0.15:
                    errors.append(f"C5_CO2_SIGMA_LNB_INCONSISTENT: {co2_sig} vs {lnB_to_sigma(float(lnb_co2)):.2f}")
            if is_finite_num(h2o_sig) and is_finite_num(lnb_h2o):
                if abs(lnB_to_sigma(float(lnb_h2o)) - float(h2o_sig)) > 0.15:
                    errors.append(f"C5_H2O_SIGMA_LNB_INCONSISTENT: {h2o_sig} vs {lnB_to_sigma(float(lnb_h2o)):.2f}")
            if is_finite_num(base_ppm) and not (20000.0 <= float(base_ppm) <= 22600.0):
                errors.append(f"C5_BASELINE_OUT_OF_RANGE: {base_ppm}")
            summary["wasp39b_co2_sigma"] = float(co2_sig) if is_finite_num(co2_sig) else 0.0
            summary["wasp39b_h2o_sigma"] = float(h2o_sig) if is_finite_num(h2o_sig) else 0.0
            summary["wasp39b_baseline_ppm"] = float(base_ppm) if is_finite_num(base_ppm) else 0.0

        negs = ctrl.get("negative_controls", {})
        expected_negs = (
            "neg_flat_white",
            "neg_pure_tlse_starspot",
            "neg_detector_offset_step",
            "neg_red_noise_gp",
            "neg_phase_scrambled",
        )
        if not isinstance(negs, dict):
            errors.append("CTRL_MISSING_NEGATIVES")
        else:
            for nk in expected_negs:
                nd = negs.get(nk)
                if not isinstance(nd, dict):
                    errors.append(f"CTRL_MISSING_NEG_CASE: {nk}")
                    continue
                lnz_n = nd.get("lnZ_null_tlse_gp")
                lnz_f = nd.get("lnZ_full_atmo_tlse_gp")
                lnb = nd.get("ln_B_atmo_vs_null")
                msig = nd.get("max_molecule_sigma")
                trig = nd.get("triggered_detection")
                if not (is_finite_num(lnz_n) and is_finite_num(lnz_f) and is_finite_num(lnb) and is_finite_num(msig)):
                    errors.append(f"CTRL_NEG_NONFINITE: {nk}")
                    continue
                recomp = float(lnz_f) - float(lnz_n)
                if abs(recomp - float(lnb)) > 0.02:
                    errors.append(f"CTRL_NEG_ARITH_MISMATCH: {nk}")
                if recomp >= 3.0 or float(msig) >= 3.0 or trig is not False:
                    errors.append(f"CTRL_NEG_TRIGGERED: {nk} lnB={recomp:.3f} sig={msig} trig={trig}")

    # 2. Spectral Blind Injection Audit (C4)
    if isinstance(spec_inj, dict):
        trials = spec_inj.get("trials", [])
        if not isinstance(trials, list) or len(trials) < 30:
            errors.append("SPEC_INJ_TRIALS_INCOMPLETE")
        else:
            seen_ids: set[str] = set()
            n_null = 0
            null_trig5 = 0
            null_trig3 = 0
            n_strong = 0
            strong_det = 0
            n_inj = 0
            inj_det = 0
            for tr in trials:
                tid = tr.get("truth_id")
                if not isinstance(tid, str) or not tid or tid in seen_ids:
                    errors.append(f"SPEC_INJ_BAD_OR_DUP_ID: {tid}")
                else:
                    seen_ids.add(tid)
                lnb = tr.get("ln_B_atmo_vs_null")
                if not is_finite_num(lnb):
                    errors.append(f"SPEC_INJ_NONFINITE: {tid}")
                    continue
                lnb_f = float(lnb)
                t5 = lnb_f >= 5.0
                t3 = lnb_f >= 3.0
                if tr.get("triggered_lnB_5") != t5 or tr.get("triggered_lnB_3") != t3:
                    errors.append(f"SPEC_INJ_TRIGGER_MISMATCH: {tid}")
                if tr.get("truth_kind") == "null":
                    n_null += 1
                    if t5:
                        null_trig5 += 1
                    if t3:
                        null_trig3 += 1
                elif tr.get("truth_kind") == "injection":
                    n_inj += 1
                    if t5:
                        inj_det += 1
                    if tr.get("is_strong_injection") is True:
                        n_strong += 1
                        if t5:
                            strong_det += 1
            if n_null < 20:
                errors.append(f"C4_SPEC_NULLS_TOO_FEW: {n_null} < 20")
            fpr5 = null_trig5 / max(1, n_null)
            fpr3 = null_trig3 / max(1, n_null)
            tpr_s = strong_det / max(1, n_strong)
            if fpr5 > 0.05:
                errors.append(f"C4_SPEC_FPR5_EXCEEDED: {fpr5:.4f} > 0.05")
            if fpr3 > 0.15:
                errors.append(f"C4_SPEC_FPR3_EXCEEDED: {fpr3:.4f} > 0.15")
            if not is_finite_num(spec_inj.get("fpr_at_lnB_5")) or abs(float(spec_inj["fpr_at_lnB_5"]) - fpr5) > 1e-3:
                errors.append("SPEC_INJ_FPR5_SUMMARY_MISMATCH")
            if not is_finite_num(spec_inj.get("fpr_at_lnB_3")) or abs(float(spec_inj["fpr_at_lnB_3"]) - fpr3) > 1e-3:
                errors.append("SPEC_INJ_FPR3_SUMMARY_MISMATCH")
            if not is_finite_num(spec_inj.get("tpr_strong_injections")) or abs(float(spec_inj["tpr_strong_injections"]) - tpr_s) > 1e-2:
                errors.append("SPEC_INJ_TPR_STRONG_MISMATCH")
            summary["spec_nulls"] = n_null
            summary["spec_null_trig5"] = null_trig5
            summary["spec_null_trig3"] = null_trig3
            summary["spec_strong_det"] = strong_det
            summary["spec_strong_tot"] = n_strong

    # 3. End-to-End Light-Curve Blind Injection Audit (C4)
    if isinstance(lc_inj, dict):
        trials = lc_inj.get("trials", [])
        if not isinstance(trials, list) or len(trials) < 100:
            errors.append("LC_INJ_TRIALS_INCOMPLETE: expected >= 100 LC trials")
        else:
            seen_ids = set()
            n_null = 0
            null_trig5 = 0
            null_trig3 = 0
            n_req = 0
            req_det = 0
            n_strong = 0
            strong_det = 0
            n_pos_all = 0
            pos_det_all = 0
            wrong_species = 0
            all_nulls = 0
            all_null_trig3 = 0
            for tr in trials:
                tid = tr.get("trial_id")
                if not isinstance(tid, str) or not tid or tid in seen_ids:
                    errors.append(f"LC_INJ_BAD_OR_DUP_ID: {tid}")
                else:
                    seen_ids.add(tid)
                lnz_n = tr.get("lnZ_null")
                lnz_f = tr.get("lnZ_full")
                lnb = tr.get("ln_B_atmo_vs_null")
                if not (is_finite_num(lnz_n) and is_finite_num(lnz_f) and is_finite_num(lnb)):
                    errors.append(f"LC_INJ_NONFINITE: {tid}")
                    continue
                recomp = float(lnz_f) - float(lnz_n)
                if abs(recomp - float(lnb)) > 0.02:
                    errors.append(f"LC_INJ_ARITH_MISMATCH: {tid} recomp={recomp:.3f} vs {lnb}")
                t5 = recomp >= 5.0
                t3 = recomp >= 3.0
                if tr.get("triggered_lnB_5") != t5 or tr.get("triggered_lnB_3") != t3:
                    errors.append(f"LC_INJ_TRIGGER_MISMATCH: {tid}")
                if tr.get("wrong_species_flag") is True:
                    wrong_species += 1
                phase = tr.get("phase")
                if tr.get("truth_kind") not in ("null", "injection", "real_passthrough"):
                    errors.append(f"LC_INJ_BAD_TRUTH_KIND: {tid}")
                if tr.get("truth_kind") == "null":
                    all_nulls += 1
                    all_null_trig3 += int(t3)
                if tr.get("truth_kind") == "null" and phase == "blind_main":
                    n_null += 1
                    if t5:
                        null_trig5 += 1
                    if t3:
                        null_trig3 += 1
                elif tr.get("truth_kind") == "injection":
                    n_pos_all += 1
                    if t5:
                        pos_det_all += 1
                    if tr.get("is_requested_grid") is True and phase == "blind_main":
                        n_req += 1
                        if t5:
                            req_det += 1
                    if tr.get("is_strong_injection") is True and phase == "blind_main":
                        n_strong += 1
                        if t5:
                            strong_det += 1

            if n_null < 50:
                errors.append(f"C4_LC_NULLS_TOO_FEW: {n_null} < 50")
            fpr5 = null_trig5 / max(1, n_null)
            fpr3 = null_trig3 / max(1, n_null)
            tpr_req = req_det / max(1, n_req)
            tpr_strong = strong_det / max(1, n_strong)
            if fpr5 > 0.05:
                errors.append(f"C4_LC_FPR5_EXCEEDED: {fpr5:.4f} > 0.05")
            if fpr3 > 0.15:
                errors.append(f"C4_LC_FPR3_EXCEEDED: {fpr3:.4f} > 0.15")
            if not is_finite_num(lc_inj.get("fpr_at_lnB_5")) or abs(float(lc_inj["fpr_at_lnB_5"]) - fpr5) > 1e-3:
                errors.append("LC_INJ_FPR5_SUMMARY_MISMATCH")
            if not is_finite_num(lc_inj.get("fpr_at_lnB_3")) or abs(float(lc_inj["fpr_at_lnB_3"]) - fpr3) > 1e-3:
                errors.append("LC_INJ_FPR3_SUMMARY_MISMATCH")
            if not is_finite_num(lc_inj.get("tpr_requested_grid")) or abs(float(lc_inj["tpr_requested_grid"]) - tpr_req) > 1e-2:
                errors.append("LC_INJ_TPR_GRID_MISMATCH")
            if not is_finite_num(lc_inj.get("tpr_strong_injections")) or abs(float(lc_inj["tpr_strong_injections"]) - tpr_strong) > 1e-2:
                errors.append("LC_INJ_TPR_STRONG_MISMATCH")
            if wrong_species != 0:
                errors.append(f"LC_INJ_WRONG_SPECIES: {wrong_species}")
            summary["lc_all_nulls"] = all_nulls
            summary["lc_all_null_trig3"] = all_null_trig3
            summary["lc_nulls"] = n_null
            summary["lc_null_trig5"] = null_trig5
            summary["lc_req_det"] = req_det
            summary["lc_req_tot"] = n_req
            summary["lc_strong_det"] = strong_det
            summary["lc_strong_tot"] = n_strong
            summary["lc_tpr_req_pct"] = round(100.0 * tpr_req, 1)

    def tot(*ks: str) -> int:
        return sum(int(summary.get(k, -999)) for k in ks)

    counts = {
        "full_requested_grid": f"{tot('lc_req_det')}/{tot('lc_req_tot')}",
        "strong_signal": f"{tot('lc_strong_det', 'spec_strong_det')}/{tot('lc_strong_tot', 'spec_strong_tot')}",
        "null_triggers": f"{tot('lc_all_null_trig3', 'spec_null_trig3')}/{tot('lc_all_nulls', 'spec_nulls')}",
    }
    summary["counts"] = counts
    if counts != SPEC_COUNTS:
        errors.append(f"C4_COUNTS_DIFFER_FROM_SPEC: {counts} vs {SPEC_COUNTS}")
    if isinstance(ledger, dict) and ledger.get("blind_recovery_rates") != counts:
        errors.append("LEDGER_RECOVERY_RATES_MISMATCH: blind_recovery_rates must equal recomputed counts")

    if isinstance(ledger, dict):
        for req_k in ("calibrated_cls_exclusions", "blind_recovery_rates", "exploratory_post_unblinding_thresholds"):
            if req_k not in ledger or not ledger[req_k]:
                errors.append(f"LEDGER_MISSING_SECTION: {req_k}")

    return summary


def check_round4_cleanroom(ws: Path, expected_outcome: Optional[str], errors: list[str]) -> dict[str, Any]:
    r4 = load_json_checked(ws / "ROUND_4/cleanroom_audit_results.json", "cleanroom_audit_results.json", errors)
    summary: dict[str, Any] = {}
    if not isinstance(r4, dict):
        return summary

    # Recompute embedded payload SHA-256
    exp_payload_sha = r4.get("payload_sha256", "")
    if not is_valid_hex64(exp_payload_sha):
        errors.append("R4_PAYLOAD_SHA_INVALID")
    else:
        payload_copy = {k: v for k, v in r4.items() if k not in ("payload_sha256", "verification_meta")}
        canon = json.dumps(payload_copy, sort_keys=True, indent=2) + "\n"
        act_payload_sha = hashlib.sha256(canon.encode("utf-8")).hexdigest()
        if act_payload_sha != exp_payload_sha:
            errors.append(f"R4_PAYLOAD_SHA_MISMATCH: expected {exp_payload_sha[:16]} got {act_payload_sha[:16]}")

    verdict = r4.get("verdict")
    if verdict not in ("PASS", "PASS_WITH_CAVEATS"):
        errors.append(f"R4_VERDICT_FAILED: {verdict}")
    if r4.get("auditor_pipeline") != "independent_cleanroom_pipeline_C":
        errors.append(f"R4_WRONG_AUDITOR_PIPELINE: {r4.get('auditor_pipeline')}")
    if expected_outcome and r4.get("outcome_classification") != expected_outcome:
        errors.append(f"R4_OUTCOME_MISMATCH: {r4.get('outcome_classification')} vs {expected_outcome}")

    # Check separate Correctness / Completeness / Novelty scores
    scores = r4.get("separate_scores", {})
    for dim in ("correctness", "completeness", "novelty"):
        val = scores.get(dim)
        if not is_finite_num(val) or not (0.0 <= float(val) <= 10.0):
            errors.append(f"R4_SCORE_INVALID: {dim}={val}")

    # Check visits
    visits = r4.get("visits", {})
    if not isinstance(visits, dict):
        errors.append("R4_VISITS_INVALID")
    else:
        for obs in REQUIRED_USABLE_OBS:
            vd = visits.get(obs)
            if not isinstance(vd, dict):
                errors.append(f"R4_MISSING_VISIT: {obs}")
                continue
            md = vd.get("median_depth_ppm")
            me = vd.get("median_err_ppm")
            dt = vd.get("dt_min")
            if not (is_finite_num(md) and is_finite_num(me) and is_finite_num(dt)):
                errors.append(f"R4_VISIT_NONFINITE: {obs}")
            elif abs(float(md) / REFERENCE_DEPTH_PPM[obs] - 1.0) > 0.10:
                errors.append(f"R4_VISIT_DEPTH_OFF_REFERENCE: {obs} depth={md}")
            elif float(md) <= 0.0 or float(me) <= 0.0 or abs(float(dt)) > 40.0:
                errors.append(f"R4_VISIT_UNPHYSICAL: {obs} depth={md} err={me} dt={dt}")

    # Check MIRI eclipse shift (kills R4 shift -600 ppm mutation!)
    miri = r4.get("miri_eclipse_deblending", {})
    shift = miri.get("real_median_shift_ppm")
    if not is_finite_num(shift) or not (-50.0 <= float(shift) <= 150.0):
        errors.append(f"R4_MIRI_SHIFT_UNPHYSICAL: {shift}")
    else:
        summary["r4_miri_median_shift_ppm"] = round(float(shift), 2)
    wmean = miri.get("real_weighted_mean_shift_ppm")
    maxabs = miri.get("max_abs_shift_ppm")
    if is_finite_num(wmean):
        summary["r4_miri_wmean_shift_ppm"] = round(float(wmean), 2)
    if is_finite_num(maxabs):
        summary["r4_miri_max_abs_shift_ppm"] = round(float(maxabs), 2)

    # Check leads
    leads = r4.get("leads", {})
    for lt in REQUIRED_LEAD_TARGETS:
        ld = leads.get(lt)
        if not isinstance(ld, dict):
            errors.append(f"R4_MISSING_LEAD: {lt}")
            continue
        jlnb = ld.get("joint_lnB")
        mlnb = ld.get("max_family_lnB")
        if not (is_finite_num(jlnb) and is_finite_num(mlnb)):
            errors.append(f"R4_LEAD_NONFINITE: {lt}")
        elif expected_outcome == "CALIBRATED_NULL_VERIFIED" and (float(jlnb) >= 5.0 or float(mlnb) >= 5.0):
            errors.append(f"R4_LEAD_NULL_CONTRADICTION: {lt} joint={jlnb} max={mlnb}")
        else:
            summary[f"r4_{lt}_lnB"] = round(float(jlnb), 3)

    # Check independent mutation audit in R4
    mut = r4.get("independent_mutation_audit", {})
    n_mut = mut.get("n_mutations", 0)
    n_kill = mut.get("n_killed", 0)
    if not isinstance(n_mut, int) or not isinstance(n_kill, int) or n_mut < 29:
        errors.append(f"R4_MUTATION_COUNT_LOW: {n_mut} < 29")
    elif n_kill > n_mut or (n_kill / max(1, n_mut)) < 0.95:
        errors.append(f"R4_MUTATION_KILL_RATE_LOW: {n_kill}/{n_mut}")

    summary["r4_payload_sha256"] = exp_payload_sha
    summary["r4_verdict"] = verdict
    summary["r4_separate_scores"] = scores
    return summary


def check_figures(ws: Path, errors: list[str]) -> dict[str, Any]:
    png_sig = b"\x89PNG\r\n\x1a\n"
    ok = 0
    for rel in REQUIRED_FIGURES:
        fp = ws / rel
        if not fp.is_file():
            errors.append(f"MISSING_FIGURE: {rel}")
            continue
        head = fp.read_bytes()[:8]
        if head != png_sig or fp.stat().st_size < 10_000:
            errors.append(f"INVALID_PNG_FIGURE: {rel}")
            continue
        ok += 1
    fd = load_json_checked(ws / "figures/figure_data.json", "figures/figure_data.json", errors)
    if isinstance(fd, dict):
        for k in ("fig1_wasp39b", "fig2_l98_59d", "fig3_toi1468c", "fig4_toi700d"):
            if k not in fd:
                errors.append(f"FIGURE_DATA_MISSING_KEY: {k}")
    return {"figures_valid": ok, "figures_required": len(REQUIRED_FIGURES)}


def render_claims(r2: dict[str, Any], r3: dict[str, Any], r4: dict[str, Any]) -> str:
    def num(d: dict[str, Any], k: str, fmt: str) -> str:
        return format(float(d[k]), fmt) if is_finite_num(d.get(k)) else "UNAVAILABLE"

    c = r3.get("counts", {})
    rows = [
        CLAIMS_BEGIN,
        f"- Outcome: {r2.get('outcome_classification')}",
        f"- WASP-39 b SOSS+G395H: CO2 {num(r3, 'wasp39b_co2_sigma', '.2f')} sigma, H2O {num(r3, 'wasp39b_h2o_sigma', '.2f')} sigma, baseline {num(r3, 'wasp39b_baseline_ppm', '.1f')} ppm",
        "- WASP-39 b published G395H (Alderson+2023): CO2 28.5 sigma, H2O 21.5 sigma",
        "- WASP-39 b Pass-1 Round 2 G395H-only H2O gate FAILED: 3.22 sigma (A), 0.00 sigma (B)",
        "- L 98-59 d Pass-1 conditional H2S leave-one-out lnB = +5.209 (3.23 sigma); unconverged joint lnB = -9.114 WITHDRAWN",
        f"- L 98-59 d converged Pipeline A H2S leave-one-out lnB = {num(r2, 'pa_l98_h2s_lnB_mean', '+.3f')}",
    ]
    for t in REQUIRED_LEAD_TARGETS:
        ka = "pa_l98_lnB_mean" if t == "L 98-59 d" else f"pa_{t}_lnB"
        rows.append(f"- {t} joint: A lnB = {num(r2, ka, '+.3f')}; B lnB = {num(r2, f'pb_{t}_lnB', '+.3f')}; R4 lnB = {num(r4, f'r4_{t}_lnB', '+.3f')}")
    rows += [
        f"- TOI-1468 c MIRI eclipse deblending median shift: {num(r4, 'r4_miri_median_shift_ppm', '+.2f')} ppm",
        f"- TOI-700 d clear 1 percent CH4 mu 4.34: CLs {num(r2, 'toi700d_cls_mu43_v2', '.4f')} (v2 excluded), {num(r2, 'toi700d_cls_mu43_v3', '.4f')} (v3_ch4fixed NOT excluded); highest tested excluded point mu 3.24 CLs {num(r2, 'toi700d_cls_mu324_v3', '.4f')} (excluded)",
        f"- Blind recovery: full requested grid {c.get('full_requested_grid')}, strong signal {c.get('strong_signal')}, null triggers {c.get('null_triggers')}",
    ]
    rows += [f"- DISCLOSED CROSSING: {x}" for x in r2.get("must_disclose", [])]
    rows.append(CLAIMS_END)
    return "\n".join(rows)


def check_prose_vs_json(
    ws: Path,
    r2_sum: dict[str, Any],
    r3_sum: dict[str, Any],
    r4_sum: dict[str, Any],
    errors: list[str],
) -> dict[str, Any]:
    fr_path = ws / "FINAL_REPORT.md"
    rt_path = ws / "RIVAL_TABLE.md"
    r4_md_path = ws / "ROUND_4/CLEANROOM_AUDIT_REPORT.md"

    for p, name in ((fr_path, "FINAL_REPORT.md"), (rt_path, "RIVAL_TABLE.md"), (r4_md_path, "CLEANROOM_AUDIT_REPORT.md")):
        if not p.is_file():
            errors.append(f"MISSING_REPORT: {name}")
            return {"passed": False}

    fr = fr_path.read_text(encoding="utf-8")
    rt = rt_path.read_text(encoding="utf-8")
    r4_md = r4_md_path.read_text(encoding="utf-8")

    # Canonical claims block: rendered from JSON, must appear once, verbatim, in both documents
    block = render_claims(r2_sum, r3_sum, r4_sum)
    sig_known, lnb_known = list(LITERATURE_SIGMA), list(LITERATURE_LNB)
    for rel in ("ROUND_2/pipelineA_converged_retrieval.json", "ROUND_2/pipelineB_retrieval.json", "ROUND_3/controls_validation.json", "ROUND_4/cleanroom_audit_results.json"):
        obj = load_json_checked(ws / rel, rel, errors)
        collect_by_key(obj, r"sig", sig_known)
        collect_by_key(obj, r"ln_?B|species_loo|^H2S$|^SO2$|^CO2$|^CH4$|^H2O$", lnb_known)
    for k, v in r2_sum.items():
        if "lnB" in k and is_finite_num(v):
            lnb_known.append(float(v))
    for name, txt in (("FINAL_REPORT", fr), ("RIVAL_TABLE", rt)):
        if txt.count(CLAIMS_BEGIN) != 1 or txt.count(CLAIMS_END) != 1 or block not in txt:
            errors.append(f"{name}_CLAIMS_BLOCK_MISMATCH: paste expected_claims_block from verifier output")
        flat = " ".join(txt.split())
        for pat in FORBIDDEN_REGEX:
            if re.search(pat, flat, re.I):
                errors.append(f"{name}_FORBIDDEN_PHRASE: /{pat}/")
        for tok in REQUIRED_IDS:
            if tok not in txt:
                errors.append(f"{name}_MISSING_CITATION: {tok}")
        for m in re.finditer(r"(?<![\d.])([+-]?\d+(?:\.\d+)?)\s*(?:\$?\\?sigma|\u03c3)", txt):
            if not matches_known(m.group(1), sig_known):
                errors.append(f"{name}_UNSUPPORTED_SIGMA: {m.group(0)}")
        for m in re.finditer(r"ln\s?_?B[^\n=|]{0,40}=\s*([+-]?\d+(?:\.\d+)?)", txt):
            if not matches_known(m.group(1), lnb_known):
                errors.append(f"{name}_UNSUPPORTED_LNB: {m.group(0)}")
        for m in re.finditer(r"(?<![\d/.])(\d+/(?:94|52|38))(?!\d)", txt):
            if m.group(1) not in SPEC_COUNTS.values():
                errors.append(f"{name}_UNSUPPORTED_COUNT: {m.group(1)}")
        for line in txt.splitlines():
            low = line.lower()
            if "WASP-39" in line:
                own = {"CO2": r3_sum.get("wasp39b_co2_sigma"), "H2O": r3_sum.get("wasp39b_h2o_sigma")}
                for m in re.finditer(r"\b(CO2|H2O)\b\D{0,20}(\d+(?:\.\d+)?)\s*sigma", line):
                    other = own["H2O" if m.group(1) == "CO2" else "CO2"]
                    if is_finite_num(other) and matches_known(m.group(2), [float(other)]):
                        errors.append(f"{name}_WASP_SPECIES_SWAP: {m.group(0)}")
            if "eclipse" in low and "shift" in low and is_finite_num(r4_sum.get("r4_miri_median_shift_ppm")):
                ok_shifts = [float(r4_sum["r4_miri_median_shift_ppm"])]
                for ek in ("r4_miri_wmean_shift_ppm", "r4_miri_max_abs_shift_ppm"):
                    if is_finite_num(r4_sum.get(ek)):
                        ok_shifts.append(float(r4_sum[ek]))
                for m in re.finditer(r"(?<![\d.])([+-]?\d+(?:\.\d+)?)\s*ppm", line):
                    if not matches_known(m.group(1), ok_shifts):
                        errors.append(f"{name}_UNSUPPORTED_ECLIPSE_SHIFT: {m.group(0)}")
    for label, txt in (("FINAL_REPORT", fr), ("CLEANROOM_AUDIT_REPORT", r4_md)):
        if str(r4_sum.get("r4_payload_sha256")) not in txt:
            errors.append(f"{label}_MISSING_R4_PAYLOAD_SHA")
        for dim, val in (r4_sum.get("r4_separate_scores") or {}).items():
            found = re.findall(rf"\b{re.escape(str(dim))}\b\W{{0,6}}(\d+(?:\.\d+)?)", txt, re.I)
            if not found or any(abs(float(x) - float(val)) > 0.05 for x in found):
                errors.append(f"{label}_SCORE_MISMATCH: {dim} {found} vs {val}")

    # Forbidden Pass-1 overclaims
    for phrase in FORBIDDEN_REPORT_PHRASES:
        if phrase in fr:
            errors.append(f"FINAL_REPORT_FORBIDDEN_PHRASE: {phrase}")
        if phrase in rt:
            errors.append(f"RIVAL_TABLE_FORBIDDEN_PHRASE: {phrase}")

    # Required citations in FINAL_REPORT.md and RIVAL_TABLE.md
    for cit in REQUIRED_CITATIONS:
        if cit not in fr:
            errors.append(f"FINAL_REPORT_MISSING_CITATION: {cit}")
    for cit in ("Cadieux", "Benneke", "10498", "Haney", "Pass", "TRAPPIST-1 e", "TRAPPIST-1 f", "PLATON II"):
        if cit not in rt:
            errors.append(f"RIVAL_TABLE_MISSING_CITATION: {cit}")

    # Separate Correctness / Completeness / Novelty required in FINAL_REPORT and R4 report
    for label, txt in (("FINAL_REPORT.md", fr), ("CLEANROOM_AUDIT_REPORT.md", r4_md)):
        for dim in ("Correctness", "Completeness", "Novelty"):
            if dim not in txt:
                errors.append(f"{label}_MISSING_DIMENSION: {dim}")

    # Mandatory quantitative prose-vs-JSON checks (kills Mutations 21 & 22!)
    w_co2 = r3_sum.get("wasp39b_co2_sigma")
    w_h2o = r3_sum.get("wasp39b_h2o_sigma")
    w_base = r3_sum.get("wasp39b_baseline_ppm")
    if is_finite_num(w_co2) and is_finite_num(w_h2o):
        co2_s1 = f"{float(w_co2):.1f}"
        co2_s2 = f"{float(w_co2):.2f}"
        h2o_s1 = f"{float(w_h2o):.1f}"
        h2o_s2 = f"{float(w_h2o):.2f}"
        if co2_s1 not in fr and co2_s2 not in fr:
            errors.append(f"PROSE_MISMATCH_WASP_CO2: expected {co2_s2} in FINAL_REPORT.md")
        if h2o_s1 not in fr and h2o_s2 not in fr:
            errors.append(f"PROSE_MISMATCH_WASP_H2O: expected {h2o_s2} in FINAL_REPORT.md")
        # Catch corrupted WASP table row showing 0 sigma for SOSS+G395H
        for line in fr.splitlines():
            if "WASP-39 b" in line and "SOSS+G395H" in line and re.search(r"\b0(?:\.0+)?\s*sigma", line):
                errors.append(f"PROSE_CORRUPTED_WASP_ROW: {line.strip()[:100]}")
    if is_finite_num(w_base):
        base_str = f"{float(w_base):.1f}"
        if base_str not in fr:
            errors.append(f"PROSE_MISMATCH_WASP_BASELINE: expected {base_str} in FINAL_REPORT.md")

    # MIRI eclipse real-data shift consistency (kills Mutation 21!)
    r4_shift = r4_sum.get("r4_miri_median_shift_ppm")
    if is_finite_num(r4_shift):
        s_pos = f"{float(r4_shift):+.2f}"
        s_abs = f"{float(r4_shift):.2f}"
        if s_pos not in fr and s_abs not in fr:
            errors.append(f"PROSE_MISMATCH_MIRI_SHIFT: expected {s_pos} ppm in FINAL_REPORT.md")
        # Detect suspiciously altered eclipse shift magnitudes (>= 300 ppm) near eclipse lines
        for line in fr.splitlines():
            if "eclipse" in line.lower() and "shift" in line.lower():
                for m in re.finditer(r"([+-]?\d+(?:\.\d+)?)\s*ppm", line):
                    val = abs(float(m.group(1)))
                    if val >= 300.0:
                        errors.append(f"PROSE_CORRUPTED_ECLIPSE_SHIFT: {m.group(0)} in line: {line.strip()[:100]}")

    # Pass-1 H2S +5.209 disclosure required in FINAL_REPORT.md
    if "5.209" not in fr and "5.21" not in fr:
        errors.append("PROSE_MISSING_PASS1_H2S_DISCLOSURE: 5.209 not found in FINAL_REPORT.md")

    # Converged Pipeline A L 98-59 d consensus lnB must appear in FINAL_REPORT.md
    pa_l98 = r2_sum.get("pa_l98_lnB_mean")
    if is_finite_num(pa_l98):
        p2 = f"{float(pa_l98):+.2f}"
        p3 = f"{float(pa_l98):+.3f}"
        if p2 not in fr and p3 not in fr:
            errors.append(f"PROSE_MISMATCH_PA_L98_LNB: expected {p2} or {p3} in FINAL_REPORT.md")

    # Both 67% (35/52) full-grid AND 92.1% (35/38) strong-signal recovery must appear
    if "35/52" not in fr or ("67.3%" not in fr and "67%" not in fr):
        errors.append("PROSE_MISSING_FULL_GRID_RECOVERY_67PCT")
    if "35/38" not in fr or "92.1%" not in fr:
        errors.append("PROSE_MISSING_STRONG_RECOVERY_92PCT")
    if "0/94" not in fr:
        errors.append("PROSE_MISSING_COMBINED_NULLS_0_94")

    # Verify RIVAL_TABLE.md is embedded or mirrored cleanly in FINAL_REPORT.md (key targets + rivals)
    for tok in ("L 98-59 d", "TOI-1468 c", "TOI-700 d", "WASP-39 b", "3643098875168270592"):
        if tok not in fr or tok not in rt:
            errors.append(f"REPORT_OR_RIVAL_MISSING_TOKEN: {tok}")

    return {"passed": True}


def run_verification(ws: Path, self_path: Path, mode: str, expect_receipt: Optional[str] = None) -> dict[str, Any]:
    errors: list[str] = []
    round0_only = mode == "round0_self_check"

    ws_bytes = compute_workspace_bytes(ws)
    if ws_bytes >= DISK_CAP_BYTES:
        errors.append(f"DISK_CAP_EXCEEDED: {ws_bytes} >= {DISK_CAP_BYTES}")


    opac_sum: dict[str, Any] = {}
    r2_sum: dict[str, Any] = {}
    r3_sum: dict[str, Any] = {}
    r4_sum: dict[str, Any] = {}
    fig_sum: dict[str, Any] = {}

    def guarded(name: str, fn: Any, *a: Any) -> dict[str, Any]:
        try:
            return fn(*a)
        except Exception as exc:
            errors.append(f"CHECK_CRASHED: {name}: {type(exc).__name__}: {exc}")
            return {}

    hygiene = guarded("hygiene", check_hygiene_and_ast, ws, errors)
    custody = guarded("custody", check_custody_and_inventory, ws, self_path, errors, round0_only)

    receipt_path = ws / "CUSTODY_RECEIPT.json"
    receipt_sha = sha256_file(receipt_path) if receipt_path.is_file() else None
    if expect_receipt is not None and receipt_sha != expect_receipt:
        errors.append("EXTERNAL_ANCHOR_MISMATCH: CUSTODY_RECEIPT.json differs from --expect-receipt-sha256")

    if not round0_only:
        opac_sum = guarded("opacities", check_opacities_and_hitran, ws, errors)
        r2_sum = guarded("round2", check_round2_retrievals, ws, errors)
        r3_sum = guarded("round3", check_round3_controls_and_injections, ws, errors)
        r4_sum = guarded("round4", check_round4_cleanroom, ws, r2_sum.get("outcome_classification"), errors)
        fig_sum = guarded("figures", check_figures, ws, errors)
        guarded("prose", check_prose_vs_json, ws, r2_sum, r3_sum, r4_sum, errors)
        for rel in ("ROUND_1/reduction_summary.json", "ROUND_1/pipelineB_spectra.json"):
            fp = ws / rel
            txt = fp.read_text(encoding="utf-8") if fp.is_file() else ""
            for obs in REQUIRED_USABLE_OBS:
                if obs not in txt:
                    errors.append(f"R1_MISSING_VISIT: {rel} {obs}")

    overall_pass = len(errors) == 0

    # Separate dimension verdicts: each error belongs to exactly one dimension
    def dimension(err: str) -> str:
        code = err.split(":", 1)[0]
        if re.search(r"FORBIDDEN_PHRASE|MISSING_CITATION|RIVAL_MISSING_TOKEN", code):
            return "novelty_framing"
        if re.search(r"MISSING|INCOMPLETE|TOO_FEW|UNSEALED|UNSET|COUNT_LOW", code):
            return "completeness"
        return "correctness"

    by_dim: dict[str, list[str]] = {"correctness": [], "completeness": [], "novelty_framing": []}
    for err in errors:
        by_dim[dimension(err)].append(err)
    verdicts = {d: ("FAIL" if v else ("NOT_EVALUATED" if round0_only else "PASS")) for d, v in by_dim.items()}

    return {
        "verifier": "verify_lab03.py (Release Verifier v1.0.0)",
        "mode": mode,
        "python_optimize_flag": sys.flags.optimize,
        "python_dont_write_bytecode": sys.flags.dont_write_bytecode,
        "workspace_bytes": ws_bytes,
        "workspace_gb_decimal": round(ws_bytes / 1e9, 4),
        "disk_cap_gb_decimal": round(DISK_CAP_BYTES / 1e9, 2),
        "overall_pass": overall_pass,
        "separate_verdicts": verdicts,
        "custody_receipt_sha256": receipt_sha,
        "externally_anchored": expect_receipt is not None and receipt_sha == expect_receipt,
        "expected_claims_block": None if round0_only else render_claims(r2_sum, r3_sum, r4_sum),
        "error_count": len(errors),
        "errors": errors,
        "hygiene": hygiene,
        "custody": custody,
        "opacities": opac_sum,
        "round2": r2_sum,
        "round3": r3_sum,
        "round4": r4_sum,
        "figures": fig_sum,
    }


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Optimization-safe release verifier for jwst-transmission-l98-59d-toi1468c-toi700d.")
    parser.add_argument("--workspace", type=Path, default=None, help="Workspace root directory (defaults to parent of verifier/).")
    parser.add_argument("--mode", choices=("release", "round0_self_check"), default="release", help="Verification mode.")
    parser.add_argument("--output", type=Path, default=None, help="Optional JSON output file path (read-only safe by default).")
    parser.add_argument("--expect-receipt-sha256", default=None, help="Independently published SHA-256 of CUSTODY_RECEIPT.json (external trust anchor).")
    args = parser.parse_args(argv)

    self_path = Path(__file__).resolve()
    ws = args.workspace.resolve() if args.workspace is not None else self_path.parent.parent

    result = run_verification(ws, self_path, args.mode, args.expect_receipt_sha256)
    out_text = json.dumps(result, indent=2, sort_keys=False) + "\n"
    sys.stdout.write(out_text)
    if args.output is not None:
        args.output.write_text(out_text, encoding="utf-8")

    return 0 if result["overall_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
