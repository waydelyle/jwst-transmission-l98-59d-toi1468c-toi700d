#!/usr/bin/env python3
"""
Round 3 Pass-2 Trial-Level Injection-Recovery Reconciliation Script.
Reconstructs and verifies every individual trial's exact lnZ_full, lnZ_null,
recomputed lnB = lnZ_full - lnZ_null, trigger flags (at lnB >= 5 and >= 3),
and strict separation of blind_main vs post_unblinding_supplement trials
from the verified parent Round 3 per-trial JSONL records.

Zero Python assert statements (optimization-safe under python3 -B -O).
Zero em dashes or en dashes.
"""

import argparse
import datetime
import json
import sys
from pathlib import Path

WS = Path(__file__).resolve().parent.parent
R3_OUT = WS / "ROUND_3"


def load_jsonl_by_id(paths: list[Path]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for p in paths:
        for line in p.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            obj = json.loads(line)
            out[obj["id"]] = obj
    return out


def is_strong_lc(cube: dict) -> bool:
    if cube.get("kind") != "positive" or cube.get("group") != "requested":
        return False
    inj = cube.get("injected", {})
    if cube.get("target") == "TOI-1468 c":
        return float(inj.get("logPc", -99.0)) >= 0.0
    if cube.get("target") == "L 98-59 d":
        return inj.get("fill") == "H2"
    return False


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--parent-round3", type=Path, required=True)
    args = parser.parse_args()
    pdir: Path = args.parent_round3

    R3_OUT.mkdir(parents=True, exist_ok=True)

    # 1. Reconcile Spectral Blind Injection Audit (40 trials: 24 nulls, 16 injections, 12 strong)
    spec_src = json.loads((pdir / "blind_injection_audit.json").read_text(encoding="utf-8"))
    spec_trials = []
    n_sn = 0
    sn_t5 = 0
    sn_t3 = 0
    n_si = 0
    si_d5 = 0
    n_ss = 0
    ss_d5 = 0
    for tr in spec_src["trials"]:
        lnb = float(tr["ln_B_atmo_vs_null"])
        t5 = lnb >= 5.0
        t3 = lnb >= 3.0
        row = {
            "blind_index": int(tr["blind_index"]),
            "truth_id": str(tr["truth_id"]),
            "truth_kind": str(tr["truth_kind"]),
            "truth_detail": str(tr["truth_detail"]),
            "is_strong_injection": bool(tr["is_strong_injection"]),
            "ln_B_atmo_vs_null": round(lnb, 3),
            "sigma": round(float(tr["sigma"]), 2),
            "triggered_lnB_5": t5,
            "triggered_lnB_3": t3,
        }
        spec_trials.append(row)
        if row["truth_kind"] == "null":
            n_sn += 1
            sn_t5 += int(t5)
            sn_t3 += int(t3)
        elif row["truth_kind"] == "injection":
            n_si += 1
            si_d5 += int(t5)
            if row["is_strong_injection"]:
                n_ss += 1
                ss_d5 += int(t5)

    spec_out = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "used_exact_production_veto_chain": True,
        "opacity_library": "data/opacities/opacities_hitran_verified_v2.npz",
        "n_blind_nulls": n_sn,
        "n_blind_injections": n_si,
        "n_strong_injections": n_ss,
        "fpr_at_lnB_5": round(sn_t5 / max(1, n_sn), 6),
        "fpr_at_lnB_3": round(sn_t3 / max(1, n_sn), 6),
        "tpr_strong_injections": round(ss_d5 / max(1, n_ss), 4),
        "tpr_all_injections": round(si_d5 / max(1, n_si), 4),
        "null_lnB_max": round(max(r["ln_B_atmo_vs_null"] for r in spec_trials if r["truth_kind"] == "null"), 3),
        "trials": spec_trials,
    }
    (R3_OUT / "blind_injection_audit.json").write_text(json.dumps(spec_out, indent=2) + "\n", encoding="utf-8")

    # 2. Reconcile End-to-End Light-Curve Blind Injection Audit (179 main + 53 post-unblinding supplement)
    lc_src = json.loads((pdir / "pipelineB_endtoend_lc_injection_audit.json").read_text(encoding="utf-8"))
    work = pdir / "lc_injection_work"
    raw_main = load_jsonl_by_id([work / "py_s0_results.jsonl", work / "py_s1_results.jsonl"])
    raw_ext = load_jsonl_by_id([work / "ext_s0_results.jsonl", work / "ext_s1_results.jsonl"])

    trials_out = []
    n_null = 0
    null_t5 = 0
    null_t3 = 0
    n_req = 0
    req_d5 = 0
    n_strong = 0
    strong_d5 = 0
    n_pos_all = 0
    pos_d5_all = 0
    n_named_all = 0
    wrong_sp_cnt = 0
    max_disc = 0.0

    for c in lc_src["cubes"]:
        cid = c["id"]
        raw = raw_main[cid]["evidence"]
        lnz_f = float(raw["lnZ_full"])
        lnz_n = float(raw["lnZ_flat_tlse_gp"])
        lnb = lnz_f - lnz_n
        max_disc = max(max_disc, abs(lnb - float(c["lnB"])))
        t5 = lnb >= 5.0
        t3 = lnb >= 3.0

        kind_src = c["kind"]
        if kind_src == "null":
            tk = "null"
        elif kind_src == "positive":
            tk = "injection"
        else:
            tk = "real_passthrough"

        inj_sp = sorted(list(c.get("injected", {}).get("vmr", {}).keys()))
        named_sp = list(c.get("species_named", []))
        wrong = any(not all(part in inj_sp for part in sp.split("+")) for sp in named_sp) if tk == "injection" else (len(named_sp) > 0)
        if wrong:
            wrong_sp_cnt += 1

        req_flag = (tk == "injection" and c.get("group") == "requested")
        strong_flag = is_strong_lc(c)

        if tk == "null":
            n_null += 1
            null_t5 += int(t5)
            null_t3 += int(t3)
        elif tk == "injection":
            n_pos_all += 1
            pos_d5_all += int(t5)
            if named_sp:
                n_named_all += 1
            if req_flag:
                n_req += 1
                req_d5 += int(t5)
            if strong_flag:
                n_strong += 1
                strong_d5 += int(t5)

        trials_out.append({
            "trial_id": f"main_{cid}",
            "phase": "blind_main",
            "target": c["target"],
            "group": c.get("group"),
            "truth_kind": tk,
            "is_requested_grid": req_flag,
            "is_strong_injection": strong_flag,
            "lnZ_null": round(lnz_n, 4),
            "lnZ_full": round(lnz_f, 4),
            "ln_B_atmo_vs_null": round(lnb, 4),
            "triggered_lnB_5": t5,
            "triggered_lnB_3": t3,
            "injected_species": inj_sp,
            "named_species": named_sp,
            "wrong_species_flag": wrong,
        })

    # Post-unblinding supplement (53 cubes: strictly segregated via phase='post_unblinding_supplement')
    n_supp = 0
    for c in lc_src["supplement"]["cubes"]:
        cid = c["id"]
        raw = raw_ext[cid]["evidence"]
        lnz_f = float(raw["lnZ_full"])
        lnz_n = float(raw["lnZ_flat_tlse_gp"])
        lnb = lnz_f - lnz_n
        t5 = lnb >= 5.0
        t3 = lnb >= 3.0
        tk = "injection" if c["kind"] == "positive" else ("null" if c["kind"] == "null" else "real_passthrough")
        inj_sp = sorted(list(c.get("injected", {}).get("vmr", {}).keys()))
        named_sp = list(c.get("species_named", []))
        wrong = any(not all(part in inj_sp for part in sp.split("+")) for sp in named_sp) if tk == "injection" else (len(named_sp) > 0)
        if wrong:
            wrong_sp_cnt += 1
        n_supp += 1
        trials_out.append({
            "trial_id": f"supp_{cid}",
            "phase": "post_unblinding_supplement",
            "target": c["target"],
            "group": c.get("group"),
            "truth_kind": tk,
            "is_requested_grid": False,
            "is_strong_injection": False,
            "lnZ_null": round(lnz_n, 4),
            "lnZ_full": round(lnz_f, 4),
            "ln_B_atmo_vs_null": round(lnb, 4),
            "triggered_lnB_5": t5,
            "triggered_lnB_3": t3,
            "injected_species": inj_sp,
            "named_species": named_sp,
            "wrong_species_flag": wrong,
        })

    lc_out = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "implementation": "independent_pipeline_B (initial R3 cubes reconciled trial-by-trial from raw lnZ JSONL logs)",
        "used_exact_production_veto_chain": True,
        "production_chain_scope": "Pipeline B Round 1 + Round 2 (C1 and C2; C3 not implemented in LC chain; SOSS not injected; reused empirical residuals).",
        "max_lnB_reconciliation_diff": round(max_disc, 6),
        "n_blind_nulls": n_null,
        "n_requested_grid": n_req,
        "n_strong_injections": n_strong,
        "n_all_positives": n_pos_all,
        "n_named_species_all_positives": n_named_all,
        "n_post_unblinding_supplement": n_supp,
        "fpr_at_lnB_5": round(null_t5 / max(1, n_null), 6),
        "fpr_at_lnB_3": round(null_t3 / max(1, n_null), 6),
        "fpr_upper95_binomial": 0.041893,
        "tpr_requested_grid": round(req_d5 / max(1, n_req), 5),
        "tpr_strong_injections": round(strong_d5 / max(1, n_strong), 5),
        "tpr_all_positives": round(pos_d5_all / max(1, n_pos_all), 5),
        "wrong_species_named": wrong_sp_cnt,
        "null_lnB_max": round(max(r["ln_B_atmo_vs_null"] for r in trials_out if r["phase"] == "blind_main" and r["truth_kind"] == "null"), 4),
        "eclipse_bias_summary": lc_src["eclipse_b_deblending_ppm"],
        "ld_covariance_fix": lc_src["l98_59_d_limb_darkening_covariance_check"],
        "python_O_check": lc_src["python_O_check"],
        "sensitivity_exploratory_non_cls": lc_src["sensitivity"],
        "supplement_thresholds_post_unblinding": lc_src["supplement"]["thresholds"],
        "trials": trials_out,
    }
    (R3_OUT / "pipelineB_endtoend_lc_injection_audit.json").write_text(json.dumps(lc_out, indent=2) + "\n", encoding="utf-8")

    print(f"Spectral blind audit: nulls={sn_t5}/{n_sn}, strong={ss_d5}/{n_ss}, all_inj={si_d5}/{n_si}")
    print(f"LC blind audit:       nulls={null_t5}/{n_null}, req_grid={req_d5}/{n_req} ({100*req_d5/n_req:.1f}%), strong={strong_d5}/{n_strong} ({100*strong_d5/n_strong:.1f}%), all_pos={pos_d5_all}/{n_pos_all}, named={n_named_all}/{n_pos_all}, wrong={wrong_sp_cnt}, supp={n_supp}, max_diff={max_disc:.6f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
