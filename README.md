# Independent Multi-Pipeline JWST Transmission Spectroscopy Audit of L 98-59 d, TOI-1468 c, and TOI-700 d

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Public data, code, calibrated exclusion ledgers, and verification artifacts for an independent multi-pipeline transmission spectroscopy audit of **10 public STScI MAST JWST Level-3 time-series observations (TSOs)** (9 usable visits plus 1 excluded archive-corrupted visit) across **NIRISS/SOSS**, **NIRSpec/G395H**, and **MIRI/LRS P750L**.

- **Classification:** `CALIBRATED_NULL_VERIFIED` (all three lead targets fall below the pre-registered `lnB >= 5.0` atmospheric detection threshold across all three independent pipelines; these non-detections do **not** establish that any of the three planets is airless).
- **Author:** Wayde Lyle (ORCID `0009-0002-3379-4540`)
- **Version:** `v1.0.0`

## Summary of Results

| Target | Usable JWST Visits | Pipeline A Joint `lnB` | Pipeline B Joint `lnB` | Pipeline C (R4) Joint `lnB` | Key Verified Findings |
|---|---|---:|---:|---:|---|
| **L 98-59 d** | `jw01201-o311` (SOSS), `jw01224-o001` (G395H V1), `jw04098-o002` (G395H V2); `jw04098-o001` excluded | `-0.540 +- 0.276` (`H2S = -0.986`, `SO2 = -0.935`) | `-0.875` (`H2S = +0.189`, `SO2 = +0.348`) | `-1.274` (`H2S = -0.995`, `SO2 = -1.077`) | 3-visit repeatability audit does not repeat or support a `>= 3 sigma` sulfur feature; clear `1% H2S + 1% SO2` excluded at `mu <= 18` (`CLs = 0.0054`) and allowed at `mu = 28` (`CLs = 0.168`). |
| **TOI-1468 c** | `jw03557-o007` (SOSS), `jw03557-o008` (G395H), `jw03557-o009` (MIRI/LRS) | `+0.328` (`CH4 = -0.018`, `DMS = -0.342`) | `-0.802` (`CH4 = -0.066`, `DMS = -0.136`) | `-0.205` (`CH4 = -0.229`, `DMS = -0.781`) | First `0.85-11.0 um` 3-instrument spectrum and first published transmission spectrum of TOI-1468 c corrected for the overlapping eclipse of TOI-1468 b (`+15.98 ppm` R4 median shift; contextualized with Meier Valdes+2025 `2503.19772`, Connors+2025 `2507.02052`, and Brian Jordan's 2026-12-29 Skydex MIRI/LRS eclipse fit). |
| **TOI-700 d** | `jw06193-o001` (SOSS) | `+0.869` (`v3_ch4fixed`) / `+0.795` (`v2`) | `-0.130` (`v3_ch4fixed`) / `-0.125` (`v2`) | `+0.012` (`v3_ch4fixed`) | First `0.85-2.52 um` transmission spectrum of TOI-700 d specifically (provisional). Repairing 265 fully-zero CH4 rows (`1.59198-2.07189 um`) in our `<= 1e6 Pa` `Exo_Transmit` subset shifts Pipeline B `mu = 4.34` clear 1% CH4 `CLs` from `0.0383` (excluded) to `0.0740` (not excluded); highest tested excluded point is `mu = 3.24` (`CLs = 0.0309`). |
| **WASP-39 b** (Control) | `jw01366-o001` (SOSS), `jw01366-o003` (G395H) | `CO2 19.07 sigma`, `H2O 6.65 sigma` | `CO2 9.5 sigma`, `H2O 2.4 sigma` (fail) | Local `CO2 11.21 sigma`, `H2O 13.86 sigma` | Positive control benchmark (compared against Alderson+2023 `10.1038/s41586-022-05591-3`, Feinstein+2023 `10.1038/s41586-022-05674-1`, and Carter+2024 `2407.13893`). Earlier G395H-only H2O failure (`3.22 sigma` A / `0.00 sigma` B) and Pipeline B's combined H2O caveat are explicitly disclosed. |

## Repository Layout

- `FINAL_REPORT.md`: Complete scientific report, concordance tables, controls, opacity forensics, and caveats.
- `RIVAL_TABLE.md`: Prior-art comparison table, search-gap disclosures, and synchronized canonical claims block.
- `DEAD_ENDS.md`: Negative findings, discarded early approaches, and transparent verifier amendment record.
- `ROUND_0/`: Pre-registered analysis specification (`CLEAN_PIVOT_SPEC.md`), MAST inventory, target ephemerides/priors, and parent custody manifests.
- `ROUND_1/`: Independent light-curve reduction scripts (`fit_transmission_spectra.py`, `pipelineB_independent_reduction.py`), extracted per-visit spectra (`spectra/`, `pipelineB_spectra.json`), and CH4 gap audit.
- `ROUND_2/`: Converged multi-seed Pipeline A retrieval (`run_converged_pipelineA.py`, `refine_l98_multiseed.py`, `pipelineA_converged_retrieval.json`) and independent Pipeline B retrieval (`pipelineB_retrieval.py`, `pipelineB_retrieval.json`, `pipelineB_aux/`).
- `ROUND_3/`: Positive/negative controls (`controls_validation.json`), trial-level spectral and end-to-end light-curve blind injection audits (`blind_injection_audit.json`, `pipelineB_endtoend_lc_injection_audit.json`), calibrated `CLs` vs sensitivity ledger (`exclusions_vs_sensitivity_ledger.json`), and 35-case mutation self-test.
- `ROUND_4/`: Zero-shared-code clean-room audit (`cleanroom_audit_pipelineC.py`, `independent_science.json`, `replay_B.json`, `freeze.sha256`, `postfreeze_checks.py`, `mutation_audit.py`, `cleanroom_audit_results.json`, `CLEANROOM_AUDIT_REPORT.md`).
- `data/opacities/`: HITRAN 296 K reference line sums (`hitran_reference_sums.json`), `Exo_Transmit`, `v2`, `v3_ch4fixed`, NIST DMS/DMDS, and BT-Settl stellar templates.
- `figures/`: Four publication figures (`fig1` through `fig4`) and machine-readable `figure_data.json`.
- `scripts/`: MAST `x1dints` downloader, hash verifier, and cube extractor (`extract_x1dints_cube.py`), figure generator (`generate_figures.py`), HITRAN reference & CH4 Voigt builder (`build_hitran_reference_and_ch4_fix.py`), and custody receipt sealer (`seal_custody_receipt.py`).
- `verifier/verify_lab03.py`: Pure Python 3.9+ standard-library, optimization-safe (`-I -B -O` and `-I -B -OO`) release verifier.
- `CUSTODY_RECEIPT.json`, `UNSHIPPED_INPUTS.json`, and `SHA256SUMS`: Cryptographic custody manifest, declaration of omitted bulk STScI MAST FITS (`5.81 GB`) and extracted `.npz` cubes (`227.8 MB`) with exact SHA-256 digests and download URLs, and full repository checksums.

## Verification

All integrity, custody, opacity, retrieval, control, and prose-vs-JSON consistency checks run with standard-library Python 3.9+ and zero third-party dependencies:

```sh
shasum -a 256 -c SHA256SUMS
anchor="$(shasum -a 256 CUSTODY_RECEIPT.json | awk '{print $1}')"
python3 -I -B -O verifier/verify_lab03.py --expect-receipt-sha256 "$anchor"
python3 -I -B -OO verifier/verify_lab03.py --expect-receipt-sha256 "$anchor"
(cd ROUND_4 && shasum -a 256 -c freeze.sha256)
```

For independent verification of a downloaded archive, supply the externally published `CUSTODY_RECEIPT.json` SHA-256 digest in `anchor` rather than computing it locally.

## Bulk Inputs Not Shipped in Git

To keep the repository well under the 100 MB GitHub size budget (`~28 MB` total, largest file `7.75 MB`), the 10 raw STScI MAST Level-3 `x1dints.fits` files (`5.81 GB`) and 10 extracted time-series `.npz` cubes (`227.8 MB`) are omitted and declared in `UNSHIPPED_INPUTS.json` with their exact SHA-256 digests, byte sizes, and `scripts/extract_x1dints_cube.py` commands (enforcing fail-closed input FITS and atomic output `.npz` size + SHA-256 verification before promoting the cube or pruning the raw FITS).

### Restoring Cubes & Optional Mutation Suites

- `verifier/verify_lab03.py` passes both on the compact archive (`n_present_cubes=0`, `n_declared_unshipped_cubes=10`) and when any subset of the 10 declared cubes has been restored to exact manifest byte size and SHA-256 (failing closed on any tampered cube or undeclared extra file).
- `ROUND_4/mutation_audit.py` runs standalone on the compact archive (and includes the two cube cases automatically when restored).
- `ROUND_3/mutation_self_test.py` cases 17 and 18 directly mutate the two WASP-39 b cubes (`jw01366-o001` and `jw01366-o003`); running all 35 cases of `ROUND_3/mutation_self_test.py` requires restoring those two cubes first via their `UNSHIPPED_INPUTS.json` commands.

## License

Released under the [MIT License](LICENSE).
