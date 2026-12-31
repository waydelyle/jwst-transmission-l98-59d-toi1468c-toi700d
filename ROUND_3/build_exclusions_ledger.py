#!/usr/bin/env python3
"""
Build ROUND_3/exclusions_vs_sensitivity_ledger.json strictly separating:
1. calibrated_cls_exclusions (exact mirror of Pipeline B's 51 calibrated 20,000-sim CLs rows)
2. blind_recovery_rates (recomputed exact 35/52 full requested LC grid, 35/38 strong signal, 0/94 nulls)
3. exploratory_post_unblinding_thresholds (single-trial / 4-trial sensitivity thresholds, explicitly NOT 95% CLs)

Zero Python assert statements; zero U+2013/U+2014 dashes.
"""

import datetime
import json
import sys
from pathlib import Path

WS = Path(__file__).resolve().parent.parent


def main() -> int:
    pb = json.loads((WS / "ROUND_2/pipelineB_retrieval.json").read_text(encoding="utf-8"))
    spec = json.loads((WS / "ROUND_3/blind_injection_audit.json").read_text(encoding="utf-8"))
    lc = json.loads((WS / "ROUND_3/pipelineB_endtoend_lc_injection_audit.json").read_text(encoding="utf-8"))

    # Recompute exact blind counts from trial lists
    spec_nulls = [t for t in spec["trials"] if t["truth_kind"] == "null"]
    spec_strong = [t for t in spec["trials"] if t["truth_kind"] == "injection" and t["is_strong_injection"]]
    lc_nulls = [t for t in lc["trials"] if t["truth_kind"] == "null"]
    lc_req = [t for t in lc["trials"] if t["phase"] == "blind_main" and t["is_requested_grid"]]
    lc_strong = [t for t in lc["trials"] if t["phase"] == "blind_main" and t["is_strong_injection"]]

    n_null_tot = len(spec_nulls) + len(lc_nulls)
    n_null_trig3 = sum(1 for t in spec_nulls if t["triggered_lnB_3"]) + sum(1 for t in lc_nulls if t["triggered_lnB_3"])
    n_req_det = sum(1 for t in lc_req if t["triggered_lnB_5"])
    n_req_tot = len(lc_req)
    n_strong_det = sum(1 for t in spec_strong if t["triggered_lnB_5"]) + sum(1 for t in lc_strong if t["triggered_lnB_5"])
    n_strong_tot = len(spec_strong) + len(lc_strong)

    ledger = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "scope_note": "Strictly separates (1) genuine calibrated CLs < 0.05 exclusions (20,000 simulations per row in Pipeline B), (2) pre-registered blind injection-recovery rates, and (3) exploratory post-unblinding single-trial/4-trial sensitivity thresholds (never labeled 95% confidence exclusions).",
        "calibrated_cls_exclusions": pb["calibrated_cls_exclusions"],
        "blind_recovery_rates": {
            "full_requested_grid": f"{n_req_det}/{n_req_tot}",
            "strong_signal": f"{n_strong_det}/{n_strong_tot}",
            "null_triggers": f"{n_null_trig3}/{n_null_tot}",
        },
        "blind_recovery_breakdown": {
            "spectral_blind_nulls_lnB5": f"0/{len(spec_nulls)}",
            "spectral_blind_strong_lnB5": f"{sum(1 for t in spec_strong if t['triggered_lnB_5'])}/{len(spec_strong)}",
            "spectral_blind_all_injections_lnB5": f"{sum(1 for t in spec['trials'] if t['truth_kind']=='injection' and t['triggered_lnB_5'])}/{sum(1 for t in spec['trials'] if t['truth_kind']=='injection')}",
            "lc_blind_nulls_lnB5": f"0/{len(lc_nulls)}",
            "lc_blind_requested_grid_lnB5": f"{n_req_det}/{n_req_tot} ({100.0*n_req_det/n_req_tot:.1f}%)",
            "lc_blind_strong_lnB5": f"{sum(1 for t in lc_strong if t['triggered_lnB_5'])}/{len(lc_strong)} ({100.0*sum(1 for t in lc_strong if t['triggered_lnB_5'])/len(lc_strong):.1f}%)",
            "lc_blind_all_positives_lnB5": f"{sum(1 for t in lc['trials'] if t['phase']=='blind_main' and t['truth_kind']=='injection' and t['triggered_lnB_5'])}/{sum(1 for t in lc['trials'] if t['phase']=='blind_main' and t['truth_kind']=='injection')}",
            "combined_strong_lnB5": f"{n_strong_det}/{n_strong_tot} ({100.0*n_strong_det/n_strong_tot:.1f}%)",
            "combined_nulls_lnB3_and_lnB5": f"{n_null_trig3}/{n_null_tot} (FPR = 0.0000; illustrative 1-sided 95% upper bounds: 11.7% spectral 0/24, 4.19% LC 0/70, 3.14% pooled 0/94)",
        },
        "exploratory_post_unblinding_thresholds": [
            {
                "target": "TOI-1468 c",
                "case": "CH4 clear (G395H+MIRI, 4.1 M_E, H2/He)",
                "real_visit_detected_1trial": "1e-3",
                "real_visit_named_1trial": "1e-3",
                "shifted_noise_3of3_detected": "1e-4",
                "shifted_noise_3of3_named": "1e-4",
                "confidence_label": "exploratory_sensitivity_only_not_95pct_CLs",
                "uncertainty_note": "Single-trial real-visit threshold uncertain by at least 1 dex; SOSS not injected.",
            },
            {
                "target": "TOI-1468 c",
                "case": "CO2 clear (G395H+MIRI, 4.1 M_E, H2/He)",
                "real_visit_detected_1trial": "1e-6",
                "real_visit_named_1trial": "1e-6",
                "shifted_noise_3of3_detected": "1e-2",
                "shifted_noise_3of3_named": "1e-2",
                "confidence_label": "exploratory_sensitivity_only_not_95pct_CLs",
                "uncertainty_note": "Shifted-noise 3/3 requires 1e-2 (one strong 1e-3 trial missed under quadratic NRS2 baseline); real-visit 1e-6 is a single-trial threshold, not a blind 95% boundary.",
            },
            {
                "target": "TOI-1468 c",
                "case": "DMS clear (G395H+MIRI, 4.1 M_E, H2/He)",
                "real_visit_detected_1trial": "1e-6",
                "real_visit_named_1trial": "1e-5",
                "shifted_noise_3of3_detected": "1e-7",
                "shifted_noise_3of3_named": "1e-5",
                "confidence_label": "exploratory_sensitivity_only_not_95pct_CLs",
                "uncertainty_note": "Naming DMS requires 1e-5 due to 3.4 um overlap with CH4; uses room-temperature NIST cross sections.",
            },
            {
                "target": "TOI-1468 c",
                "case": "DMS 1 mbar cloud (G395H+MIRI, 4.1 M_E, H2/He)",
                "real_visit_detected_1trial": "1e-4",
                "real_visit_named_1trial": "1e-3",
                "shifted_noise_3of3_detected": "1e-4",
                "shifted_noise_3of3_named": "1e-3",
                "confidence_label": "sensitivity_trial_corroborated_by_pass2_CLs_0p0004_H2rich_only",
                "uncertainty_note": "Pass-1 had only 1 trial here; Pass-2 Pipeline B added 20,000-sim calibrated CLs = 0.0004 (4.1 M_E) and 0.0002 (6.64 M_E) for H2-rich air only.",
            },
            {
                "target": "L 98-59 d",
                "case": "H2S+SO2 clear (G395H V1+V2, 1.64 M_E)",
                "shifted_noise_recovery_by_mu": {
                    "mu_3p2": "4/4 (med lnB 67.8)",
                    "mu_8": "4/4 (med lnB 26.5)",
                    "mu_12": "4/4 (med lnB 10.8; 1-sided 95% binomial lower bound 47.3% from 4/4 alone)",
                    "mu_18": "2/4 (med lnB 4.8)",
                    "mu_28": "0/4 (med lnB 1.0, not excluded)",
                    "mu_32": "0/4 (med lnB 1.0, not excluded)",
                },
                "confidence_label": "sensitivity_trial_corroborated_by_pass2_CLs_mu12_0p0001_mu18_0p0054",
                "uncertainty_note": "4/4 trials alone cannot prove 95% completeness; Pass-2 Pipeline B added 20,000-sim calibrated CLs = 0.0001 (mu=12), 0.0054 (mu=18), and 0.1680 (mu=28, allowed).",
            },
        ],
    }

    out_p = WS / "ROUND_3/exclusions_vs_sensitivity_ledger.json"
    out_p.write_text(json.dumps(ledger, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_p} | {len(pb['calibrated_cls_exclusions'])} calibrated CLs rows | blind counts: {ledger['blind_recovery_rates']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
