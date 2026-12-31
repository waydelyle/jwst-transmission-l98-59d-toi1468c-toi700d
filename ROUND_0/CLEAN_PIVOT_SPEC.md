# Round 0 Analysis Specification & Pre-Registered Criteria (Revised Analysis)

- **Project ID:** `jwst-transmission-l98-59d-toi1468c-toi700d`
- **Revision History:** Revised multi-pipeline re-analysis superseding an earlier internal draft.
- **Architecture:** 4-Round, 3-Pipeline Independent Verification Design
- **Independent Pipelines:**
  - **Pipeline A (Rounds 0-3):** Common-mode light-curve reduction and converged multi-seed nested sampling retrieval
  - **Pipeline B (Rounds 0-3):** Independent per-visit light-curve reduction, Laplace/importance Bayesian retrieval, and 20,000-simulation CLs exclusions
  - **Pipeline C (Round 4 Clean-Room):** Zero-shared-code independent spectral extraction, forward-model grid verification, and regression testing
- **Disk Cap:** `< 2.0 GB` total isolated workspace footprint.

---

## 1. Scientific Scope (Three Independently Verified Novel Planetary Spectroscopy Firsts)

1. **Lead 1: L 98-59 d (3-Visit Multi-Epoch Repeatability Audit):**
   - Usable visits: `jw01224-o001` (G395H V1, 0.33 h first-contact pre-transit baseline; Gressier+2024 / Banerjee+2024), `jw04098-o002` (G395H V2, 1.84 h first-contact pre-transit baseline, unpublished spectrum), `jw01201-o311` (NIRISS/SOSS V1, unpublished spectrum).
   - Excluded visit: `jw04098-o001` (NIRISS/SOSS V2, 98-137x archive `x1dints` flux collapse under `CAL_VER=3.0.0`, `jwst_1584.pmap`, `SUBSTRIP96`; cited alongside `spacetelescope/jwst` #8780 and #9070).
   - Accurate framing: **3 usable visits** (not 4 visits); **"does not repeat or support"** (not "refutes"); high-`mu` secondary atmospheres (`mu >= 28`) and ground-based high-resolution H2S hints (Cheverall+2026, up to 3.9 sigma) remain untested/unexcluded by these data.
   - Mandatory prior-art disclosures: Cadieux et al. (2025, `2507.09343`, published transit times from GTO 1201 & GO 4098), Benneke et al. (in prep.), and JWST GO 10498 (`jw10498-o004`, PI Murphy, 3rd G395H transit observed 2026-08-01, exclusive until 2027-08-01).
   - Mandatory nested-sampling remediation: Run fully converged multi-seed Pipeline A nested sampling (`nlive >= 300`, `dlogz <= 0.05`, zero early `maxcall=80000` cap, `>= 3` seeds) on L 98-59 d; withdraw the unconverged Pass-1 `-9.114` headline; explicitly disclose Pass-1's conditional `H2S` leave-one-out `lnB = +5.209` (`3.23 sigma`) and show quantitatively why C2 (full vs TLSE+GP null), C3 (V1-vs-V2 replication), converged Pipeline A, Pipeline B, and Round 4 clean-room criteria fail.

2. **Lead 2: TOI-1468 c (First Full 0.85-11.0 um 3-Instrument Spectrum & First MIRI/LRS Extraction Corrected for Overlapping Planet-b Eclipse):**
   - Usable visits (GO 3557): `jw03557-o007` (SOSS, obs 2024-12-01, rel 2025-12-02), `jw03557-o008` (G395H, obs 2024-07-14, rel 2025-07-16), `jw03557-o009` (MIRI/LRS P750L, obs 2024-08-30, rel 2025-09-05).
   - Mandatory prior-art credits: Haney (2026-12-29, `10.5281/zenodo.25768930`) for 0.85-5.15 um SOSS+G395H extraction and NRS1 `3.018 um` bad-column reporting (narrowing "universal" to "seen in all four G395H visits examined"); Holmberg+2026 (`2607.00950`) and prior MIRI/LRS literature for wavelength-dependent ramps; Binet+2026 (`2609.05264`) noting MIRI spectrum unpublished. Never claim "zero arXiv papers" on TOI-1468 (state "no arXiv paper presenting a JWST spectrum of planet c").

3. **Lead 3: TOI-700 d (First 0.85-2.52 um Transmission Spectrum of TOI-700 d Specifically):**
   - Usable visit (GO 6193): `jw06193-o001` (SOSS, obs 2025-03-28, rel 2026-04-01).
   - Mandatory narrowing: Claim ONLY the first transmission spectrum of **TOI-700 d specifically**, NEVER the first spectrum of any habitable-zone Earth-size planet. Explicitly cite Lim et al. (2026, `2608.17207`, TRAPPIST-1 f, 5 SOSS transits), Espinoza et al. (2025, `2509.05414`, TRAPPIST-1 e, 4 PRISM transits), Glidden et al. (2025, `2509.05407`, TRAPPIST-1 e), and Pass et al. (2026, AJ 172, 175, `2604.05235`, white-light photometry and 5-bin light curves only).

4. **Positive Control (WASP-39 b) & Opacity Forensics:**
   - Visits (ERS 1366): `jw01366-o001` (SOSS, obs 2022-07-26, rel 2022-07-27) and `jw01366-o003` (G395H, obs 2022-07-30, rel 2022-07-31).
   - Explicitly disclose Pass-1 Round 2 G395H-only H2O gate failure (`3.22 sigma` Pipeline A, `0.00 sigma` Pipeline B) prior to adding SOSS `jw01366-o001`, and cite exact Alderson+2023 (Nature 614, 664: CO2 `28.5 sigma`, H2O `21.5 sigma`), Feinstein+2023 (Nature 614, 670), and Carter+2024 (`2407.13893`). Correct WASP-39 b Gaia DR3 ID to `3643098875168270592` (with erratum for Pass-1 Round 0 typo `3643098501207512576`).
   - Verify absolute HITRAN 296 K line-strength ratios from archived live HITRAN line sums (`data/opacities/hitran_reference_sums.json`), credit PLATON II (Zhang et al. 2020, `2004.09513`) for prior reporting of `Exo_Transmit` opacity generation errors, and resolve the 265-point `1.59198-2.07189 um` CH4 opacity gap (`data/opacities/opacities_hitran_verified_v3_ch4fixed.npz`) with quantitative sensitivity tests on TOI-700 d and TOI-1468 c.

---

## 2. Pre-Registered Statistical Decision Rules (C1-C5) & Separate Scoring

A planetary atmospheric molecule $X$ is declared **robustly detected (`OBSERVATIONAL_CALIBRATED`)** ONLY IF ALL five criteria hold:
- **C1 (Species Evidence):** $\ln B_X = \ln Z(\mathrm{Full\ Atmo + TLSE + Offsets + GP}) - \ln Z(\mathrm{No\ }X\mathrm{\ + TLSE + Offsets + GP}) \ge 5.0$ in a fully converged retrieval.
- **C2 (Overall Atmosphere vs. Non-Planetary Null):** $\ln B_{\rm atmo\ vs\ null} = \ln Z(\mathrm{Full\ Atmo + TLSE + Offsets + GP}) - \ln Z(\mathrm{Flat + TLSE + Offsets + GP}) \ge 5.0$.
- **C3 (Multi-Epoch & Cross-Pipeline Replication):** Feature amplitude agrees within $2.0\sigma$ across independent visits (for L 98-59 d), does not vanish without Visit 1, and achieves $\ln B_X \ge 4.0$ across independent pipelines.
- **C4 (Blind Synthetic Null FPR Gate):** $\mathrm{FPR}(\ln B \ge 5.0) \le 0.05$ AND $\mathrm{FPR}(\ln B \ge 3.0) \le 0.15$ across both spectral ($N \ge 20$) and end-to-end light-curve ($N \ge 50$) blind null suites.
- **C5 (Positive Control Gate):** WASP-39 b SOSS+G395H achieves $\mathrm{CO_2} \ge 8.0\sigma$ ($\ln B_{\rm CO_2} \ge 32.0$) AND $\mathrm{H_2O} \ge 5.0\sigma$ ($\ln B_{\rm H_2O} \ge 12.5$) with baseline depth in `[20000, 22600]` ppm.

**Strict Separation of Calibrated Exclusions vs. Post-Unblinding Sensitivity Trials:**
- Genuine 95% confidence exclusions MUST come from calibrated `CLs < 0.05` simulations with explicit composition, pressure, mass, opacity coverage, tested grid, and simulation count (`n_sims >= 1000`).
- Single-trial or 4-trial injection-recovery thresholds (including post-unblinding supplements) MUST be reported in a separate sensitivity table without unsupported "95% confidence" wording.
- Both the `67.3%` (`35/52`) full requested light-curve grid recovery AND the `92.1%` (`35/38`) strong-signal recovery MUST be reported side by side alongside `0/94` (`0/24` spectral + `0/70` light-curve) null triggers.

**Strict Separation of Correctness / Completeness / Novelty:**
- `verifier/verify_lab03.py`, `FINAL_REPORT.md`, and `ROUND_4/CLEANROOM_AUDIT_REPORT.md` MUST report **Correctness**, **Completeness**, and **Novelty** as three separate dimensions (never conflating them into one undifferentiated score).
