#!/usr/bin/env python3
"""
Executable Adversarial Mutation Self-Test Suite (35 Realistic Corruptions)
for JWST Transmission Spectroscopy Release Verification.

Runs against an isolated temporary copy of the sealed workspace (NEVER mutates the live
workspace) under strict `python3 -I -B -O verifier/verify_lab03.py`.
Covers 29 baseline regression mutations plus 6 additional release-integrity corruptions (35 total).
A mutation counts as KILLED only if `verify_lab03.py` exits non-zero AND emits
parseable JSON with `overall_pass == False` (crashes do not count as kills).

Zero Python assert statements; zero U+2013/U+2014 dashes.
"""

import datetime
import hashlib
import json
import os
import shutil
import stat
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Callable, List, Optional, Tuple

WS = Path(__file__).resolve().parent.parent
RECEIPT_OUT = WS / "ROUND_3" / "mutation_kill_receipt.json"


def reseal_copy(target_ws: Path) -> None:
    """Adversarially reseal R4 payload_sha256 and CUSTODY_RECEIPT.json to test semantic checks."""
    r4_p = target_ws / "ROUND_4" / "cleanroom_audit_results.json"
    if r4_p.is_file():
        try:
            d = json.loads(r4_p.read_text(encoding="utf-8"))
            if isinstance(d, dict) and "payload_sha256" in d:
                pc = {k: v for k, v in d.items() if k not in ("payload_sha256", "verification_meta")}
                d["payload_sha256"] = hashlib.sha256((json.dumps(pc, sort_keys=True, indent=2) + "\n").encode("utf-8")).hexdigest()
                r4_p.write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")
        except Exception:
            pass
    rec_p = target_ws / "CUSTODY_RECEIPT.json"
    if rec_p.is_file():
        rec = json.loads(rec_p.read_text(encoding="utf-8"))
        new_files = {}
        for root, dirs, files in os.walk(target_ws):
            dirs[:] = [d for d in dirs if d not in (".venv", "__pycache__", ".git")]
            for fn in sorted(files):
                if fn in (".DS_Store", "CUSTODY_RECEIPT.json", "BLACKBOARD.md", "SCOREBOARD.json"):
                    continue
                fp = Path(root) / fn
                if fp.is_symlink():
                    continue
                rel = fp.relative_to(target_ws).as_posix()
                new_files[rel] = {"sha256": hashlib.sha256(fp.read_bytes()).hexdigest(), "size_bytes": fp.stat().st_size}
        rec["files"] = new_files
        rec_p.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")


def run_verifier_on(target_ws: Path) -> Tuple[int, Optional[dict], str]:
    vpath = target_ws / "verifier" / "verify_lab03.py"
    proc = subprocess.run(
        [sys.executable, "-I", "-B", "-O", str(vpath)],
        cwd=str(target_ws),
        capture_output=True,
        text=True,
        timeout=60,
    )
    parsed = None
    try:
        parsed = json.loads(proc.stdout)
    except Exception:
        parsed = None
    return proc.returncode, parsed, proc.stderr


def load_j(p: Path) -> dict:
    return json.loads(p.read_text(encoding="utf-8"))


def save_j(p: Path, obj: dict) -> None:
    p.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def build_mutations() -> List[Tuple[int, str, Callable[[Path], None]]]:
    muts: List[Tuple[int, str, Callable[[Path], None]]] = []

    def m1(w: Path) -> None:
        p = w / "ROUND_2/pipelineA_converged_retrieval.json"
        d = load_j(p)
        d["targets"]["L 98-59 d"]["multi_seed_runs"][0]["lnB_atmo_vs_tlse_gp"] = 18.0
        d["targets"]["L 98-59 d"]["multi_seed_runs"][0]["equiv_sigma"] = 6.0
        save_j(p, d)
    muts.append((1, "L 98-59 d Pipeline A fabricated lnB=18 sigma=6", m1))

    def m2(w: Path) -> None:
        p = w / "ROUND_2/pipelineA_converged_retrieval.json"
        d = load_j(p)
        d["targets"]["TOI-1468 c"]["bayes_factors"]["lnB_atmo_vs_tlse_gp"] = 18.0
        d["targets"]["TOI-1468 c"]["bayes_factors"]["atmo_over_tlse_gp_sigma"] = 6.0
        save_j(p, d)
    muts.append((2, "TOI-1468 c Pipeline A fabricated lnB=18 sigma=6", m2))

    def m3(w: Path) -> None:
        p = w / "ROUND_2/pipelineA_converged_retrieval.json"
        d = load_j(p)
        d["targets"]["TOI-700 d"]["bayes_factors"]["lnB_atmo_vs_tlse_gp"] = 18.0
        d["targets"]["TOI-700 d"]["bayes_factors"]["atmo_over_tlse_gp_sigma"] = 6.0
        save_j(p, d)
    muts.append((3, "TOI-700 d Pipeline A fabricated lnB=18 sigma=6", m3))

    def m4(w: Path) -> None:
        p = w / "ROUND_3/controls_validation.json"
        d = load_j(p); d["positive_control_wasp39b"]["co2_sigma"] = 0.0; save_j(p, d)
    muts.append((4, "WASP-39 b co2_sigma zero", m4))

    def m5(w: Path) -> None:
        p = w / "ROUND_3/controls_validation.json"
        d = load_j(p); d["positive_control_wasp39b"]["h2o_sigma"] = 0.0; save_j(p, d)
    muts.append((5, "WASP-39 b h2o_sigma zero", m5))

    def m6(w: Path) -> None:
        p = w / "ROUND_3/controls_validation.json"
        d = load_j(p); d["positive_control_wasp39b"]["ln_B_co2"] = 0.0; save_j(p, d)
    muts.append((6, "WASP-39 b ln_B_co2 zero", m6))

    def m7(w: Path) -> None:
        p = w / "ROUND_3/controls_validation.json"
        d = load_j(p); d["positive_control_wasp39b"]["ln_B_h2o"] = 0.0; save_j(p, d)
    muts.append((7, "WASP-39 b ln_B_h2o zero", m7))

    def m8(w: Path) -> None:
        p = w / "ROUND_3/controls_validation.json"
        d = load_j(p); d["negative_controls"]["neg_flat_white"]["triggered_detection"] = True; save_j(p, d)
    muts.append((8, "Flat negative control triggers detection", m8))

    def m9(w: Path) -> None:
        p = w / "ROUND_3/blind_injection_audit.json"
        d = load_j(p)
        for tr in d["trials"]:
            if tr["truth_kind"] == "null":
                tr["ln_B_atmo_vs_null"] = 18.0; tr["triggered_lnB_5"] = True; tr["triggered_lnB_3"] = True; break
        save_j(p, d)
    muts.append((9, "Spectral blind null 0 altered to lnB=18", m9))

    def m10(w: Path) -> None:
        p = w / "ROUND_3/pipelineB_endtoend_lc_injection_audit.json"
        d = load_j(p)
        for tr in d["trials"]:
            if tr["truth_kind"] == "null" and tr["phase"] == "blind_main":
                tr["lnZ_full"] = tr["lnZ_null"] + 18.0; tr["ln_B_atmo_vs_null"] = 18.0
                tr["triggered_lnB_5"] = True; tr["triggered_lnB_3"] = True; break
        save_j(p, d)
    muts.append((10, "LC blind null 0 altered to lnB=18", m10))

    def m11(w: Path) -> None:
        p = w / "ROUND_3/blind_injection_audit.json"
        d = load_j(p); d["fpr_at_lnB_5"] = 0.2; save_j(p, d)
    muts.append((11, "Spectral blind FPR altered to 0.2", m11))

    def m12(w: Path) -> None:
        p = w / "ROUND_3/pipelineB_endtoend_lc_injection_audit.json"
        d = load_j(p); d["fpr_at_lnB_5"] = 0.2; save_j(p, d)
    muts.append((12, "LC blind FPR altered to 0.2", m12))

    def m13(w: Path) -> None:
        p = w / "ROUND_4/cleanroom_audit_results.json"
        d = load_j(p); d["miri_eclipse_deblending"]["real_median_shift_ppm"] = -600.0; save_j(p, d)
    muts.append((13, "Round 4 MIRI eclipse shift altered to -600 ppm", m13))

    def m14(w: Path) -> None:
        p = w / "ROUND_0/parent_custody_manifest.json"
        os.chmod(p, 0o644)
        d = load_j(p)
        for f in d["files"]:
            if f["status"] == "pruned_after_extraction":
                f["sha256"] = "0" * 64; break
        save_j(p, d)
    muts.append((14, "Parent manifest pruned raw FITS SHA zeroed", m14))

    def m15(w: Path) -> None:
        p = w / "ROUND_0/parent_custody_manifest.json"
        os.chmod(p, 0o644)
        d = load_j(p)
        for f in d["files"]:
            if f["status"] == "present":
                f["sha256"] = "0" * 64; break
        save_j(p, d)
    muts.append((15, "Parent manifest present cube SHA zeroed", m15))

    def m16(w: Path) -> None:
        p = w / "ROUND_0/parent_wasp39b_soss_custody.json"
        os.chmod(p, 0o644)
        d = load_j(p); d["cube_sha256"] = "0" * 64; save_j(p, d)
    muts.append((16, "WASP-39 b SOSS custody SHA zeroed", m16))

    def m17(w: Path) -> None:
        p = w / "data/cubes/jw01366-o001_t001_niriss_clear-gr700xd-substrip256.npz"
        b = bytearray(p.read_bytes()); b[-1] ^= 0xFF; p.write_bytes(bytes(b))
    muts.append((17, "Flip byte in WASP-39 b SOSS .npz cube", m17))

    def m18(w: Path) -> None:
        p = w / "data/cubes/jw01366-o003_t001_nirspec_f290lp-g395h-s1600a1-sub2048.npz"
        b = bytearray(p.read_bytes()); b[-1] ^= 0xFF; p.write_bytes(bytes(b))
    muts.append((18, "Flip byte in WASP-39 b G395H .npz cube", m18))

    def m19(w: Path) -> None:
        p = w / "data/opacities/hitran_reference_sums.json"
        d = load_j(p); d["co2_2250_2400_exotransmit_vs_hitran"] = 7.0; save_j(p, d)
    muts.append((19, "HITRAN CO2 4.3 um band ratio altered to 7.0", m19))

    def m20(w: Path) -> None:
        p = w / "ROUND_2/pipelineB_retrieval.json"
        d = load_j(p)
        for r in d["calibrated_cls_exclusions"]:
            if r["case_id"] == "toi700d_clear_1pct_ch4_mu4p34_v2":
                r["CLs"] = 0.99; r["excluded_95"] = False; break
        save_j(p, d)
    muts.append((20, "TOI-700 d CLs at mu=4.34 (v2) altered to 0.99", m20))

    def m21(w: Path) -> None:
        p = w / "FINAL_REPORT.md"
        txt = p.read_text(encoding="utf-8")
        p.write_text(txt + "\nNote: MIRI eclipse shift was +900.00 ppm.\n", encoding="utf-8")
    muts.append((21, "FINAL_REPORT.md prose MIRI eclipse shift altered to +900 ppm", m21))

    def m22(w: Path) -> None:
        p = w / "FINAL_REPORT.md"
        txt = p.read_text(encoding="utf-8")
        p.write_text(txt.replace("19.07 sigma", "0.00 sigma"), encoding="utf-8")
    muts.append((22, "FINAL_REPORT.md WASP-39 b CO2 altered to 0.00 sigma", m22))

    def m23(w: Path) -> None:
        (w / "ROUND_3/pipelineB_endtoend_lc_injection_audit.json").unlink()
    muts.append((23, "Delete Round 3 LC injection audit JSON", m23))

    def m24(w: Path) -> None:
        (w / "ROUND_4/cleanroom_audit_results.json").unlink()
    muts.append((24, "Delete Round 4 clean-room audit results JSON", m24))

    def m25(w: Path) -> None:
        (w / "ROUND_2/pipelineA_converged_retrieval.json").unlink()
    muts.append((25, "Delete Round 2 Pipeline A retrieval JSON", m25))

    def m26(w: Path) -> None:
        (w / "ROUND_2/pipelineB_retrieval.json").unlink()
    muts.append((26, "Delete Round 2 Pipeline B retrieval JSON", m26))

    def m27(w: Path) -> None:
        p = w / "ROUND_4/cleanroom_audit_results.json"
        d = load_j(p); d["verdict"] = "FAIL"; save_j(p, d)
    muts.append((27, "Round 4 clean-room verdict altered to FAIL", m27))

    def m28(w: Path) -> None:
        p = w / "ROUND_0/target_ephemerides_and_priors.json"
        os.chmod(p, 0o644)
        d = load_j(p); d["planets"] = {}; save_j(p, d)
    muts.append((28, "Remove target set from priors JSON", m28))

    def m29(w: Path) -> None:
        p = w / "verifier/verify_lab03.py"
        os.chmod(p, 0o644)
        txt = p.read_text(encoding="utf-8")
        p.write_text(txt.replace("Design invariants:", "Design invariants (tampered):"), encoding="utf-8")
        os.chmod(p, 0o444)
    muts.append((29, "Modify frozen verifier docstring (self-hash vs custody receipt)", m29))

    # 6 Additional Pass-2 Specific Adversarial Mutations (30-35)
    def m30(w: Path) -> None:
        p = w / "FINAL_REPORT.md"
        txt = p.read_text(encoding="utf-8")
        p.write_text(txt + "\nPath leak: " + chr(47) + "Users" + chr(47) + "example/leak.txt\n", encoding="utf-8")
    muts.append((30, "Inject local filesystem user-home path leak into FINAL_REPORT.md", m30))

    def m31(w: Path) -> None:
        p = w / "FINAL_REPORT.md"
        txt = p.read_text(encoding="utf-8")
        p.write_text(txt + "\nUnicode dash leak " + chr(0x2014) + " test.\n", encoding="utf-8")
    muts.append((31, "Inject U+2014 em dash into FINAL_REPORT.md", m31))

    def m32(w: Path) -> None:
        p = w / "ROUND_3/build_exclusions_ledger.py"
        txt = p.read_text(encoding="utf-8")
        p.write_text(txt + "\nassert True\n", encoding="utf-8")
    muts.append((32, "Inject bare Python assert statement into workspace script", m32))

    def m33(w: Path) -> None:
        p = w / "RIVAL_TABLE.md"
        txt = p.read_text(encoding="utf-8")
        p.write_text(txt.replace("35/52", "50/52"), encoding="utf-8")
    muts.append((33, "Alter full-grid recovery rate 35/52 -> 50/52 in RIVAL_TABLE.md", m33))

    def m34(w: Path) -> None:
        p = w / "ROUND_2/pipelineA_converged_retrieval.json"
        d = load_j(p); d["pass1_historical_disclosure"]["lnB_H2S_loo"] = 0.0; save_j(p, d)
    muts.append((34, "Hide Pass-1 H2S +5.209 disclosure in Pipeline A JSON", m34))

    def m35(w: Path) -> None:
        shutil.copy2(w / "data/opacities/opacities_hitran_verified_v2.npz", w / "data/opacities/opacities_hitran_verified_v3_ch4fixed.npz")
    muts.append((35, "Replace v3_ch4fixed opacity with CH4-gapped v2 table", m35))

    return muts


def main() -> int:
    # Verify baseline first on live workspace (read-only)
    rc_base, parsed_base, stderr_base = run_verifier_on(WS)
    if rc_base != 0 or not isinstance(parsed_base, dict) or parsed_base.get("overall_pass") is not True:
        print(f"ERROR: Baseline verifier did not pass! rc={rc_base} stderr={stderr_base}", file=sys.stderr)
        if parsed_base:
            print("Errors:", parsed_base.get("errors"), file=sys.stderr)
        return 1

    muts = build_mutations()
    results = []
    killed_intact = 0
    killed_resealed = 0

    with tempfile.TemporaryDirectory(prefix="jwst_atmo_mut_") as td:
        tmp_root = Path(td)
        base_copy = tmp_root / "clean_copy"
        # Copy workspace excluding .git / __pycache__
        shutil.copytree(WS, base_copy, ignore=shutil.ignore_patterns("__pycache__", ".git", ".DS_Store"))

        # Confirm clean copy passes identically (verifying relative-path reproducibility!)
        rc_cp, parsed_cp, _ = run_verifier_on(base_copy)
        if rc_cp != 0 or not isinstance(parsed_cp, dict) or parsed_cp.get("overall_pass") is not True:
            print("ERROR: Clean temporary copy failed baseline verification!", file=sys.stderr)
            return 1

        for mid, desc, fn in muts:
            m_ws = tmp_root / f"mut_{mid:02d}"
            shutil.copytree(base_copy, m_ws)
            fn(m_ws)
            rc, parsed, err_txt = run_verifier_on(m_ws)
            is_kill = (rc != 0) and isinstance(parsed, dict) and (parsed.get("overall_pass") is False)
            if is_kill:
                killed_intact += 1
            first_err = parsed["errors"][0] if (isinstance(parsed, dict) and parsed.get("errors")) else err_txt[:120]

            # Adversarial resealed test (proves semantic checks kill even if attacker reseals receipt!)
            reseal_copy(m_ws)
            rc_r, parsed_r, err_r = run_verifier_on(m_ws)
            is_kill_r = (rc_r != 0) and isinstance(parsed_r, dict) and (parsed_r.get("overall_pass") is False)
            if is_kill_r:
                killed_resealed += 1
            first_err_r = parsed_r["errors"][0] if (isinstance(parsed_r, dict) and parsed_r.get("errors")) else err_r[:120]

            results.append({
                "id": mid,
                "description": desc,
                "intact_receipt_result": "KILLED" if is_kill else "SURVIVED",
                "intact_first_error": first_err,
                "resealed_receipt_result": "KILLED" if is_kill_r else "SURVIVED",
                "resealed_first_error": first_err_r,
            })
            print(f"  [M{mid:02d}] intact={'KILLED  ' if is_kill else 'SURVIVED'} | resealed={'KILLED  ' if is_kill_r else 'SURVIVED'} | {desc[:48]} -> {first_err_r[:55]}", flush=True)
            for root, _dirs, files in os.walk(m_ws):
                for f in files:
                    try:
                        os.chmod(Path(root) / f, 0o644)
                    except OSError:
                        pass
            shutil.rmtree(m_ws, ignore_errors=True)

        for root, _dirs, files in os.walk(base_copy):
            for f in files:
                try:
                    os.chmod(Path(root) / f, 0o644)
                except OSError:
                    pass

    kill_rate_intact = killed_intact / len(muts)
    kill_rate_resealed = killed_resealed / len(muts)
    receipt = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "python_command": "python3 -I -B -O verifier/verify_lab03.py",
        "python_optimize_flag": 1,
        "verifier_sha256": parsed_base["custody"]["verifier_sha256"],
        "fresh_copy_baseline_passed": True,
        "n_mutations": len(muts),
        "n_killed_intact": killed_intact,
        "kill_rate_intact": round(kill_rate_intact, 4),
        "kill_rate_intact_pct": round(100.0 * kill_rate_intact, 2),
        "n_killed_resealed": killed_resealed,
        "kill_rate_resealed": round(kill_rate_resealed, 4),
        "kill_rate_resealed_pct": round(100.0 * kill_rate_resealed, 2),
        "meets_95pct_gate_intact": kill_rate_intact >= 0.95,
        "meets_95pct_gate_resealed": kill_rate_resealed >= 0.95,
        "cases": results,
    }
    RECEIPT_OUT.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"\n=== MUTATION SELF-TEST COMPLETE: intact={killed_intact}/{len(muts)} ({100*kill_rate_intact:.2f}%) | resealed={killed_resealed}/{len(muts)} ({100*kill_rate_resealed:.2f}%) | saved {RECEIPT_OUT} ===")
    return 0 if (kill_rate_intact >= 0.95 and kill_rate_resealed >= 0.95) else 1


if __name__ == "__main__":
    sys.exit(main())
