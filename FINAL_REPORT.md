# Independent Multi-Pipeline JWST Transmission Spectroscopy Audit of L 98-59 d, TOI-1468 c, and TOI-700 d

- **Project Slug:** `jwst-transmission-l98-59d-toi1468c-toi700d`
- **Architecture:** Four-Stage, Three-Pipeline Independent Verification Study (Pipelines A, B, and C)
- **Outcome Classification:** **`CALIBRATED_NULL_VERIFIED`**
- **Round 4 Clean-Room Audit Verdict:** **`PASS_WITH_CAVEATS`** (Pipeline C, zero shared code, byte-identical scientific payload under `-B` and `-B -O`)
- **Round 4 Clean-Room Payload SHA-256:** `d9a058174b4115843f88af703710ca84630f1ade3144402ec520b1893d119058`
- **Release Verifier (`verifier/verify_lab03.py`):** Hash-pinned in `CUSTODY_RECEIPT.json` and `SHA256SUMS` (initial Round 0 seal `e05243e98a0ad4756c8129f2f998c9eda056cb54f8a9aa21864fea328f29ace9`; post-Round-2 CH4-gap CLs amendment `6660bc3fdc0c9408d76dca04e9f314a7fd021b4235065706f28e2a3656d8e97f`; public `v1.0.0` release seal bound in `CUSTODY_RECEIPT.json`; `47/47` intact and `46/47` adversarially resealed mutations killed in Round 4)
- **Separate Audit Dimension Scores (Round 4 Clean-Room Pipeline C):**
  - **Correctness:** `8.4 / 10`
  - **Completeness:** `8.5 / 10`
  - **Novelty:** `7.0 / 10`
- **Archive Footprint:** `< 30 MB` shipped in this repository (`5,807,165,760` bytes of raw STScI MAST Level-3 FITS and `227,756,889` bytes of extracted `.npz` cubes declared with exact SHA-256 digests and refetch commands in `UNSHIPPED_INPUTS.json`; all opacity tables, per-visit spectra, retrievals, controls, audits, and figures shipped directly)

---

## Executive Summary & Canonical Verified Claims Block

We executed a four-stage, three-pipeline independent observational and statistical audit of **10 public STScI MAST JWST Level-3 time-series observations (TSOs)** (9 usable visits + 1 excluded archive-corrupted visit) across **NIRISS/SOSS**, **NIRSpec/G395H**, and **MIRI/LRS P750L** targeting three narrowed target-specific planetary transmission spectroscopy studies (**L 98-59 d**, **TOI-1468 c**, and **TOI-700 d**) alongside the **WASP-39 b** (ERS 1366) benchmark control. Three independent software pipelines operated with architectural separation: **Pipeline A** (common-mode light-curve reduction and converged multi-seed nested sampling), **Pipeline B** (independent per-visit light-curve reduction, Laplace/importance Bayesian retrieval, and 20,000-simulation `CLs` exclusions), and **Pipeline C** (zero-shared-code clean-room spectral extraction, forward-model grid verification, and regression audit in Round 4).

<!-- VERIFIED_CLAIMS_BEGIN -->
- Outcome: CALIBRATED_NULL_VERIFIED
- WASP-39 b SOSS+G395H: CO2 19.07 sigma, H2O 6.65 sigma, baseline 20965.6 ppm
- WASP-39 b published G395H (Alderson+2023): CO2 28.5 sigma, H2O 21.5 sigma
- WASP-39 b Pass-1 Round 2 G395H-only H2O gate FAILED: 3.22 sigma (A), 0.00 sigma (B)
- L 98-59 d Pass-1 conditional H2S leave-one-out lnB = +5.209 (3.23 sigma); unconverged joint lnB = -9.114 WITHDRAWN
- L 98-59 d converged Pipeline A H2S leave-one-out lnB = -0.986
- L 98-59 d joint: A lnB = -0.540; B lnB = -0.875; R4 lnB = -1.274
- TOI-1468 c joint: A lnB = +0.328; B lnB = -0.802; R4 lnB = -0.205
- TOI-700 d joint: A lnB = +0.869; B lnB = -0.130; R4 lnB = +0.012
- TOI-1468 c MIRI eclipse deblending median shift: +15.98 ppm
- TOI-700 d clear 1 percent CH4 mu 4.34: CLs 0.0383 (v2 excluded), 0.0740 (v3_ch4fixed NOT excluded); highest tested excluded point mu 3.24 CLs 0.0309 (excluded)
- Blind recovery: full requested grid 35/52, strong signal 35/38, null triggers 0/94
<!-- VERIFIED_CLAIMS_END -->

*Mandatory qualifiers on the canonical claims block:*
1. On **TOI-700 d** (`1.58 M_E` mass-radius estimate, clear, 1% CH4 + 0.1% H2O diluted by N2), `mu = 3.24` (`CLs = 0.0309`) is the **highest tested excluded point** in Pipeline B `v3_ch4fixed` (not a continuously measured boundary; the next tested point `mu = 3.82` is borderline at `CLs = 0.0507 +- 0.0033`, both added after initial `v3` results). The loss of the `mu = 4.34` exclusion (`0.0383 -> 0.0740`) is specifically Pipeline B's `20,000`-simulation full-nuisance `CLs` finding; Round 4's independent fixed-nuisance conditional test confirmed weaker discrimination after CH4 repair without replicating the `0.05` crossing.
2. The blind recovery counts (`35/52` full requested light-curve grid = `67.3%`, `35/38` strong combined = `92.1%`, `0/94` combined nulls across `0/24` spectral + `0/70` light-curve trials) reconcile the earlier production blind suites (`v2` opacities for spectral; Pipeline B per-bin limb darkening, C1+C2 only, no SOSS, no TOI-700 d LC suite for light curves).
3. **Scientific meaning of `CALIBRATED_NULL_VERIFIED`:** The data support a cautious non-detection of planetary atmospheric features on all three lead targets under physical BT-Settl stellar contamination (TLSE), free inter-instrument offsets, and Matern-3/2 correlated noise. They do **not** establish that any of the three planets is airless.

### Headline Contributions (Narrowed & Strictly Verified)

1. **L 98-59 d (3-Visit Multi-Epoch Audit with Converged Multi-Seed Nested Sampling):** Combining **3 usable visits** (`jw01224-o001` G395H V1, `0.3303 h` first-contact pre-transit baseline; `jw04098-o002` G395H V2, `1.8414 h` = `5.58x` longer pre-transit baseline; `jw01201-o311` NIRISS/SOSS V1; with `jw04098-o001` excluded due to `88.5x` retained-channel / `137.5x` full-order archive `x1dints` flux collapse) **does not repeat or support** a `>= 3 sigma` sulfur (H2S/SO2) feature. The unconverged Pass-1 Pipeline A headline (`lnB = -9.114`) is withdrawn, and Pass-1's conditional `H2S` leave-one-out `lnB = +5.209` (`3.23 sigma`, with single-visit removals `+1.357` and `+0.621`) is explicitly disclosed alongside its C2 and C3 failures. With exact analytical offset marginalization plus uncapped 3-seed nested sampling (`nlive = 500`, `dlogz = 0.04`, `slices = 6`, `~340,000` calls/model), tight seed convergence (`spread = 0.529`, full `lnZ` agreeing within `0.183` across seeds) yields consensus `lnB = -0.540 +- 0.276`, `H2S lnB = -0.986`, and `SO2 lnB = -0.935`, corroborated by Pipeline B (`lnB = -0.875`, `H2S = +0.189`, `SO2 = +0.348`) and Round 4 clean-room (`lnB = -1.274`, `H2S = -0.995`, `SO2 = -1.077`). Neither visit alone supports sulfur at `3 sigma`, visit amplitudes are mutually consistent (with a `-58.7 +- 9.0 ppm` B / `~100 ppm` A visit offset), and high-`mu` (`>= 28` formal `CLs = 0.168`, `>= 24` in 4,000-sim scan) secondary atmospheres and ground-based high-resolution H2S hints (Cheverall+2026, up to `3.9 sigma`) remain unexcluded. Prior and ongoing work is explicitly cited: Zhou et al. (2022, `2212.09526`, HST/WFC3 spectra finding no clear H2-dominated atmosphere), Gressier+2024 (`2408.15855`), Banerjee+2024 (`2408.15707`), Cadieux et al. (2025, `2507.09343`; note that their printed SOSS transit time `2459941.79320` falls outside the `jw01201-o311` window `2459942.23073-2459942.37186` and requires a `+0.5` day MJD/BJD correction to match epoch `212.00`), Benneke et al. (in prep.), and JWST GO 10498 (`jw10498-o004`, PI Murphy, observed `2026-08-01`, exclusive until `2027-08-01`).
2. **TOI-1468 c (First Full `0.85-11.0 um` 3-Instrument Spectrum & First Published Transmission Spectrum Corrected for the Overlapping Eclipse of Planet b):** Extending Haney (2026-12-29, Zenodo `10.5281/zenodo.25768930`, which came first for `0.85-5.15 um` SOSS+G395H and reported the NRS1 bad column) to the first **MIRI/LRS `5-11 um` transmission spectrum** (`jw03557-o009`, extracted through `11.6 um`, fitted `<= 11.0 um`; R4 broad test through `11.83 um`) and **first published transmission spectrum of TOI-1468 c corrected for the overlapping eclipse of planet b** (`24.80 min` measured overlap in R4; R4 deblended-minus-omitted median delta `+15.98 ppm`, inverse-variance mean `+79.53 ppm`, max abs red-tail excursion `644.92 ppm`; Pipeline B fixed-time white-light depth moving `2827 -> 2942 ppm` with free eclipse `181.5 +- 33.8 ppm`) yields **no detection across all 9 species** (`A = +0.328`, `B = -0.802`, `R4 = -0.205`). Neither Haney's tentative CH4 hint nor mid-IR DMS/DMDS is supported (`CH4`: `-0.018` A, `-0.066` B, `-0.229` R4; `DMS`: `-0.342` A, `-0.136` B, `-0.781` R4). **Prior eclipse context and Skydex precedent:** Published JWST 15 um eclipse photometry of TOI-1468 b by **Meier Valdes et al. (2025, A&A 698, A68, `2503.19772`)** (`311 +- 31 ppm`, dayside brightness temperature `1024 +- 78 K`, independently reanalyzed by **Connors et al. 2025, `2507.02052`**) implies a blackbody depth of `~151 ppm` at `6.80 um` (within `0.9 sigma` of Pipeline B's `181.5 +- 33.8 ppm` fit, compared with `101.6 ppm` at an `873 K` dayside ceiling). Independently, Brian Jordan's Skydex entry `jwst-free-time-eclipses-toi849b-toi1075b` (2026-12-29, `rocky_free_time_limits.csv`) already tabulated a MIRI/LRS eclipse fit of TOI-1468 b (inferred visit `jw03557-o009`: `-151.06 +- 115.49 ppm`, not detected, `3 sigma` upper limit `328.02 ppm`), representing a `2.8 sigma` tension with Pipeline B's free eclipse fit (treating quoted errors as independent on likely the same visit) without extracting or correcting planet c's transmission spectrum.
3. **TOI-700 d (First `0.85-2.52 um` Transmission Spectrum of TOI-700 d Specifically & CH4 Opacity-Gap Quantification):** Narrowed strictly to **TOI-700 d specifically** (explicitly citing prior habitable-zone Earth-size JWST spectra of TRAPPIST-1 f in Lim+2026 `2608.17207` and TRAPPIST-1 e in Espinoza+2025 `2509.05414` and Glidden+2025 `2509.05407`, plus Pass+2026 `2604.05235` white-light/5-bin photometry and the Skydex `lp-890-9-c-jwst-prism` 2026-12-08 pipeline white-light fit of `542.8 +- 31.2 ppm` on `jw06193-o001`, which differs by `3.2` to `3.6 sigma` from our `662.5 +- 12.6` and `667.9 +- 23.3 ppm` fits without presenting a spectrum), no atmosphere reaches `lnB = 5.0` (`A = +0.869`, `B = -0.130`, `R4 = +0.012`). Repairing the `265` fully-zero CH4 wavelength rows (`1.59198-2.07189 um`) in our `8`-pressure (`<= 1e6 Pa`) by `15`-temperature `Exo_Transmit` subset (`11` rows fully zero across the full upstream pressure table including `1e7-1e8 Pa`) with live HITRAN Voigt cross-sections (`opacities_hitran_verified_v3_ch4fixed.npz`) revealed a **genuine empirical sensitivity**: in Pipeline B's `20,000`-simulation `CLs` audit, the missing `v2` CH4 opacity had caused an artificial ~30 ppm dip near `1.6-1.7 um`, falsely excluding `mu = 4.34` (`CLs = 0.0383`); under `v3_ch4fixed`, `mu = 4.34` rises robustly to **`CLs = 0.0740 +- 0.0042` (NOT excluded)**, leaving `mu = 3.24` (`CLs = 0.0309`) as the highest tested excluded point (`mu = 3.82` borderline at `0.0507 +- 0.0033`).

---

## 1. Strongest-Rival Comparison Table (Embedded Summary)

Full annotated table with search gaps and errata is maintained in `RIVAL_TABLE.md` (synchronized verbatim with this report).

| Target / Claim (Exact IDs) | Public MAST Visits (Observed / Released UTC) | Strongest Competing Prior Art | Narrowed Novel Delta | Verdict |
|---|---|---|---|---|
| **L 98-59 d** (`TIC 307210830`, `Gaia DR3 5271055243163629056`, `TOI-175.02`) | `jw01201-o311` (2022-12-28 / 2024-03-08), `jw01224-o001` (2023-06-25 / 2024-06-25), `jw04098-o002` (2024-03-12 / 2024-03-13); `jw04098-o001` excluded (2023-12-28 / 2023-12-29) | Zhou+2022 (`2212.09526`, HST/WFC3), Gressier+2024 (`2408.15855`), Banerjee+2024 (`2408.15707`), Cheverall+2026 (`2603.02209`, up to `3.9 sigma`), Cadieux+2025 (`2507.09343`, +0.5 d SOSS epoch note), Benneke et al. (in prep.), GO 10498 (`jw10498-o004`) | First public 3-visit repeatability audit + converged 3-seed nested sampling + `20,000`-sim sulfur `CLs` (`mu <= 18` excluded, `mu = 28` allowed); does not repeat or support `>= 3 sigma` sulfur | `CALIBRATED_NULL_VERIFIED` |
| **TOI-1468 c** (`TIC 243185500`, `Gaia DR3 2785466581298775680`) | `jw03557-o007` (2024-12-01 / 2025-12-02), `jw03557-o008` (2024-07-14 / 2025-07-16), `jw03557-o009` (2024-08-30 / 2025-09-05) | Haney (2026-12-29, Zenodo `10.5281/zenodo.25768930`, first for `0.85-5.15 um` + NRS1 bad col), Binet+2026 (`2609.05264`), Holmberg+2026 (`2607.00950`, known MIRI ramps); planet-b eclipse literature: Meier Valdes+2025 (`2503.19772`, A&A 698, A68, `1024 +- 78 K`), Connors+2025 (`2507.02052`), Brian Jordan Skydex `jwst-free-time-eclipses-toi849b-toi1075b` (2026-12-29, `-151.06 +- 115.49 ppm` MIRI/LRS fit); `sourestdeeds/firefly` jump survey (2026-12-24, no spectrum) | First `0.85-11.0 um` 3-instrument spectrum, first MIRI/LRS transmission extraction, first published transmission spectrum of TOI-1468 c corrected for the overlapping eclipse of planet b, first 3-pipeline opacity-based 9-species retrieval + `v3_ch4fixed` `CLs` | `CALIBRATED_NULL_VERIFIED` |
| **TOI-700 d** (`TIC 150428135`, `Gaia DR3 5284517766615850752`) | `jw06193-o001` (2025-03-28 / 2026-04-01) | Pass+2026 (AJ 172, 175, `2604.05235`, photometry/5-bin LCs only); Skydex `lp-890-9-c-jwst-prism` (2026-12-08, `542.8 +- 31.2 ppm` WL photometry, no spectrum); prior HZ Earth-size spectra: Lim+2026 (`2608.17207`, TRAPPIST-1 f), Espinoza+2025 (`2509.05414`) & Glidden+2025 (`2509.05407`, TRAPPIST-1 e) | First `0.85-2.52 um` transmission spectrum of **TOI-700 d specifically** + CH4-gap-repaired `CLs` quantification (`mu=4.34` `0.0383 -> 0.0740`; `mu=3.24` highest tested excluded) | `CALIBRATED_NULL_VERIFIED` |
| **WASP-39 b** (`TIC 181949561`, `Gaia DR3 3643098875168270592`) | `jw01366-o001` (2022-07-26 / 2022-07-27), `jw01366-o003` (2022-07-30 / 2022-07-31) | Alderson+2023 (Nature 614, 664, `doi:10.1038/s41586-022-05591-3`: CO2 `28.5 sigma`, H2O `21.5 sigma`, SO2 `~4.8 sigma`), Feinstein+2023 (Nature 614, 670, `doi:10.1038/s41586-022-05674-1`), Carter+2024 (`2407.13893`, uniform ERS synthesis) | Positive control benchmark only (no novelty claimed; Pass-1 Round 0 Gaia DR3 erratum fixed from `3643098501207512576`) | C5 passed in A; B H2O failed (disclosed) |
| **Opacity Forensics (`Exo_Transmit` CO2/O3/CH4)** | Live HITRAN 296 K LBL API (SHA-256 & summed intensities archived in `hitran_reference_sums.json`) | PLATON II (Zhang et al. 2020, `2004.09513`, previously reported `Exo_Transmit` opacity-generation errors for HITRAN-sourced species, a group that includes O3; CO2 came from CDSD-4000, and CH4 was replaced with Rey+2017) | Exact HITRAN band ratios (`0.2584`/`0.2877` CO2, `10.0826`/`9.6794` O3), Voigt CH4 gap repair (`265 -> 0` fully-zero rows in our `<= 1e6 Pa` 8x15 subset; `11` rows zero across full upstream table), and quantitative `CLs` impact on TOI-700 d | Independently verified by R4 |

---

## 2. Three-Pipeline Quantitative Concordance (Rounds 1-4)

### 2.1 Broadband / Spectral Median Depths & Transit Timing Offsets Across Three Independent Reductions

Note that estimators differ by design and are labeled explicitly: Pipeline A reports white-light fits (`WL`), Pipeline B reports fixed-geometry white-light depths (with separate spectral medians in `ROUND_1/pipelineB_spectra.json`), and Round 4 (Pipeline C) reports medians over spectral bins with median per-bin errors (not uncertainty on the visit median).

| Visit & Mode | Target | Pipeline A WL Depth / `dt0` | Pipeline B Fixed WL Depth / `dt0` | Round 4 Bin Median Depth / Med Err / `dt0` |
|---|---|---|---|---|
| `jw01366-o001` SOSS O1 | WASP-39 b | `21006 +- 39 ppm` / `-21.41 min` | `21109 +- 49 ppm` / `-21.41 min` | `20958.3 +- 76.3 ppm` / `-21.42 min` |
| `jw01366-o003` G395H | WASP-39 b | `21015 / 21180 ppm` / `-19.86 min` | `21334 / 21505 ppm` / `-21.16 min` | `20969.4 +- 195.5 ppm` / `-19.83 min` |
| `jw01201-o311` SOSS O1 | L 98-59 d | `2386 +- 335 ppm` (spec med `1997`) / `-2.21 min` | `2072 +- 19 ppm` / `-2.21 min` | `1967.8 +- 38.6 ppm` / `-2.21 min` |
| `jw04098-o001` SOSS O1 | L 98-59 d | **EXCLUDED** (`137.48x` full-order drop) | **EXCLUDED** (`0.3-12%` flux retention) | **EXCLUDED** (`0.01130x` = `88.5x` retained-ch drop) |
| `jw01224-o001` G395H V1 | L 98-59 d | spec med `1949.9 ppm` / `+0.60 min` | `2025 / 2019 ppm` / `+0.60 min` | `1953.5 +- 43.7 ppm` / `+0.57 min` |
| `jw04098-o002` G395H V2 | L 98-59 d | spec med `1831.5 ppm` / `-0.72 min` | `1955 / 1969 ppm` / `-0.75 min` | `1923.7 +- 42.1 ppm` / `-0.73 min` |
| `jw03557-o007` SOSS O1 | TOI-1468 c | `3048 +- 63 ppm` / `-9.37 min` | `3081 +- 31 ppm` / `-9.37 min` | `3150.8 +- 59.7 ppm` / `-9.36 min` |
| `jw03557-o008` G395H | TOI-1468 c | `3033 / 3003 ppm` / `-8.34 min` | `3067 / 3042 ppm` / `-8.24 min` | `3071.9 +- 48.0 ppm` / `-8.31 min` |
| `jw03557-o009` MIRI/LRS | TOI-1468 c | `3019 +- 153 ppm` / `-7.19 min` | `2942 +- 34 ppm` (fixed-t free ecl; `2904` spec med; `2827` no ecl) / `-7.74 min` | `2856.0 +- 166.2 ppm` / `-7.80 min` |
| `jw06193-o001` SOSS O1 | TOI-700 d | `667.9 +- 23.3 ppm` / `+0.44 min` | `662.5 +- 12.6 ppm` (fixed; `664.7 +- 15.1` free) / `-0.62 min` | `646.5 +- 36.5 ppm` / `-0.52 min` |

### 2.2 Converged Bayesian Evidence (`lnB`: Full Atmosphere vs. BT-Settl TLSE + Bounded GP + Offsets)

All primary retrievals use `opacities_hitran_verified_v3_ch4fixed.npz` (`v2` sensitivity shown alongside).

| Target | Pipeline A Converged | Pipeline B Converged | Round 4 Clean-Room (Pipeline C) | Verdict |
|---|---:|---:|---:|---|
| **L 98-59 d (3-Visit Joint)** | **`-0.540 +- 0.276`** (3 seeds, `nlive=500`, `dlogz=0.04`, `spread=0.529`; `H2S = -0.986`, `SO2 = -0.935`) | **`-0.875`** (`H2S = +0.189`, `SO2 = +0.348`, `H2S+SO2 = +0.488`) | **`-1.274`** (max family `-0.720` H2O; `H2S = -0.995`, `SO2 = -1.077`) | **Calibrated Null** |
| **L 98-59 d (V1 / V2 G395H)** | `-0.966` / `-1.348` (`H2S`: `-0.173` / `+0.106`; `SO2`: `+0.376` / `-0.208`) | `-0.24` / `-0.59` (V1+V2 joint `-0.37`, `H2S+SO2 = +0.760`) | Detector-centred V1-vs-V2 Pearson `r = +0.316` (`+0.313` global centring, 56 bins) | **Consistent, non-significant** |
| **TOI-1468 c (`0.85-11.0 um`)** | **`+0.328`** (`CH4 = -0.018`, `CO2 = +0.028`, `H2O = +1.046`, `DMS = -0.342`, `DMDS = -0.507`) | **`-0.802`** at `4.1 M_E` (`-0.549` at `6.64 M_E`; `-0.789` with `v2`; `CH4 = -0.066`, `DMS = -0.136`) | **`-0.205`** (max family `+0.327` H2O; `CH4 = -0.229`, `DMS = -0.781`) | **Calibrated Null** |
| **TOI-700 d (`0.85-2.52 um`)** | **`+0.869`** `v3` (`+0.795` `v2`; `CH4 = -0.006`, max `NH3 = +1.242`; `GP vs white = +0.036`) | **`-0.130`** `v3` (`-0.125` `v2`; `CH4 = -0.119`; `GP vs white = +3.347`) | **`+0.012`** `v3` (`+0.012` `v2`; max family `+0.166`; `GP vs white = +25.583`) | **Calibrated Null** |
| **WASP-39 b (SOSS+G395H)** | **`+194.367`** (`CO2 = +181.894` / `19.07 sigma`, `H2O = +22.095` / `6.65 sigma`, base `20965.6 ppm`) | **`+61.994`** (`CO2 = +44.893` / `9.5 sigma`, `H2O = +2.889` / `2.4 sigma` FAIL, SOSS `chi2=291/32`) | Local `CO2 = 11.21 sigma`, `H2O = 13.86 sigma`; global `+9.494` uniform / `+9.426` patchy | **C5 passed in A; B H2O caveat** |

### 2.3 Full Disclosure of Pass-1 L 98-59 d Unconverged `H2S` Result & Converged Resolution

In the initial run (Pass 1), Pipeline A ran L 98-59 d in 21 dimensions (numerically sampling 4 uniform `[-350, +350]` ppm detector offsets plus `r_ref_scale`) with `nlive = 120`, `dlogz = 0.25`, and a hard `maxcall = 80,000` truncation. That under-sampled run produced an unreliable joint `lnB(Full vs TLSE+GP) = -9.114` (`-558.655` vs `-549.541`) alongside an undisclosed leave-one-out **`H2S lnB = +5.209`** (`-558.655` vs `-563.864`, equivalent `3.23 sigma`, crossing pre-registered C1 = `5.0`) and physically impossible `-10.46` / `-10.24` species penalties (far exceeding the `~ -1.3` theoretical Occam penalty for a `[-11, -0.5]` log-VMR prior). Even inside that initial run, the conditional `H2S` result failed C2 (`Full vs TLSE+GP = -9.114 < 5.0`), failed single-visit replication (Visit 1 and Visit 2 H2S removals `+1.357` and `+0.621`), and had zero support in Pipeline B (`+0.125`).

In the revised converged analysis, analytically marginalizing the per-detector Gaussian offsets inside the block covariance matrix (`K_g' = K_g + sigma_off^2 1 1^T`) and running uncapped 3-seed nested sampling (`nlive = 500`, `dlogz = 0.04`, `slices = 6`, `~340,000` calls/model, `hit_maxcall = false`) eliminated both artifacts:
- Seed 42: `lnZ_full = -552.294`, `lnZ_null = -551.845` -> `lnB = -0.449`, `H2S LOO = -0.583`, `SO2 LOO = -1.507`
- Seed 137: `lnZ_full = -552.344`, `lnZ_null = -551.494` -> `lnB = -0.850`, `H2S LOO = -1.203`, `SO2 LOO = -0.606`
- Seed 2718: `lnZ_full = -552.477`, `lnZ_null = -552.156` -> `lnB = -0.321`, `H2S LOO = -1.172`, `SO2 LOO = -0.691`
Across all 18 seed-species LOO entries, the penalties span `-1.507` to `-0.166` (with `NH3` in seed 42 at `-0.166`), and the six species means span `-0.997` to `-0.714` (all negative), matching prior-volume expectations and independently confirming the non-detection.

---

## 3. Strict Separation: Calibrated `CLs` Exclusions vs. Blind Recovery Rates vs. Exploratory Sensitivity Trials

All 51 calibrated `CLs` rows (`20,000` simulations per hypothesis in Pipeline B, mirrored identically in `ROUND_3/exclusions_vs_sensitivity_ledger.json`) are strictly separated from single-trial/4-trial sensitivity thresholds.

### 3.1 Calibrated `CLs < 0.05` Atmospheric Exclusions (Pipeline B, `20,000` Simulations/Row, `v3_ch4fixed` vs `v2`)

| Target & Mass | Composition & Cloud Top (`P_cloud`) | `mu` | Opacity Table | `CLs` | 95% Excluded? | Notes / Post-First-Result Flag |
|---|---|---:|---|---:|---|---|
| **TOI-700 d** (`1.58 M_E` est.) | Clear (`10 bar`), `1% CH4 + 0.1% H2O` (N2 dil.) | `4.34` | `v2` (CH4 gap) | `0.0383 +- 0.0029` | Yes (artifact) | Artificial `v2` 1.6-1.7 um dip |
| **TOI-700 d** (`1.58 M_E` est.) | Clear (`10 bar`), `1% CH4 + 0.1% H2O` (N2 dil.) | `4.34` | **`v3_ch4fixed`** | **`0.0740 +- 0.0042`** | **No** | Pipeline B finding (`0.070-0.076` across checks; `13.3%` power) |
| **TOI-700 d** (`1.58 M_E` est.) | Clear (`10 bar`), `1% CH4 + 0.1% H2O` (N2 dil.) | **`3.24`** | **`v3_ch4fixed`** | **`0.0309`** | **Yes** | Highest tested excluded point (added after initial v3) |
| **TOI-700 d** (`1.58 M_E` est.) | Clear (`10 bar`), `1% CH4 + 0.1% H2O` (N2 dil.) | `3.82` | `v3_ch4fixed` | `0.0507 +- 0.0033` | No (borderline) | Added after initial v3 results |
| **TOI-700 d** (`2.4 M_E`) | Clear (`10 bar`), `1% CH4 + 0.1% H2O` (N2 dil.) | `2.72` | `v2` / `v3_ch4fixed` | `0.0312` / `0.0574` | Yes / **No** | `mu = 2.47` is `0.0521` in 20k ledger (`0.0327` in 4k scan) |
| **TOI-700 d** (`1.58 M_E` est.) | CH4-only solar, `0.1 bar` / `0.06 bar` cloud | `2.32` | `v3_ch4fixed` | `0.0393` / `0.0611` | Yes / No | Clear solar `H2O+CH4+NH3` NOT excluded (`0.0763`); 100x solar `0.2524` |
| **TOI-1468 c** (`4.1 M_E`) | Clear, `1% CH4 + 0.1% H2O` (N2 dil.) | `15.2` / `21.8` | `v3_ch4fixed` | `0.0223` / `0.0952` | Yes / No | Unchanged from `v2` (`0.0103` / `0.0612`) |
| **TOI-1468 c** (`6.64 M_E`) | Clear, `1% CH4 + 0.1% H2O` (N2 dil.) | `8.6` / `11.6` | `v3_ch4fixed` | `0.0152` / `0.0611` | Yes / No | `mu = 11.6` lost under v3 (`0.0339 -> 0.0611`); `8.6` added post-v3 |
| **TOI-1468 c** (`4.1` / `6.64 M_E`) | Solar, `1 mbar` / `3 mbar` cloud | `2.34` | `v3_ch4fixed` | `0.0052` / `0.0182` | Yes / Yes | `0.1 mbar` (`4.1 M_E`, `0.0645`) and `1 mbar` (`6.64 M_E`, `0.0720`) allowed |
| **TOI-1468 c** (`4.1` / `6.64 M_E`) | 100x solar, `0.1 mbar` / `1 mbar` cloud | `4.42` | `v3_ch4fixed` | `0.0142` / `0.0186` | Yes / Yes | `0.01 mbar` (`0.1434`) and `0.1 mbar` (`0.1459`) allowed |
| **TOI-1468 c** (`4.1` / `6.64 M_E`) | **Cloudy (`1 mbar`), `DMS 1e-4` in H2/He** | `2.32` | `v3_ch4fixed` + NIST | **`0.0004` / `0.0002`** | **Yes / Yes** | H2-rich air only; room-temp NIST DMS cross-sections |
| **L 98-59 d** (`G395H V1+V2`) | Solar `H2O+CH4`, `1e-5 bar` / `1e-6 bar` | `2.34` | `v3_ch4fixed` | `0.0395` / `0.2119` | Yes / No | All 10 clear single-gas H2/He (`1e-7`, `1e-3`) excluded (`<= 0.0171`) |
| **L 98-59 d** (`G395H V1+V2`) | **Clear `1% H2S + 1% SO2`** | `12` / `18` / `28` | `v3_ch4fixed` | **`0.0001` / `0.0054` / `0.1680`** | **Yes / Yes / No** | 4k scan excludes `mu = 21` (`0.032`), allows `mu = 24` (`0.078`) |

### 3.2 Reconciled Blind Injection-Recovery Rates (Production Chains, Audited Trial-by-Trial)

Every trial in `ROUND_3/blind_injection_audit.json` (40 spectral trials, `v2` opacities) and `ROUND_3/pipelineB_endtoend_lc_injection_audit.json` (179 blind main cubes + 53 post-unblinding supplement cubes strictly segregated under `phase = "post_unblinding_supplement"`, reconciled from raw `lnZ` JSONL logs with max discrepancy `0.000474`) was independently recomputed:

| Blind Calibration Suite | Null Triggers (`lnB >= 5` and `>= 3`) | Full-Grid Recovery (`lnB >= 5`) | Strong-Signal Recovery (`lnB >= 5`) | All Positives (`lnB >= 5`) | Wrong Species Named |
|---|---:|---:|---:|---:|---:|
| **Spectral Blind Audit (Pipeline A, `v2`)** | `0/24` (max `+0.141`, 1-sided 95% `< 11.7%`) | `11/16` (`68.8%`) | `10/12` (`83.3%`) | `11/16` (`68.8%`) | n/a |
| **End-to-End LC Audit (Pipeline B, C1+C2)** | `0/70` (max `+0.562`, 1-sided 95% `< 4.19%`) | **`35/52` (`67.3%`)** | `25/26` (`96.2%`) | `58/107` (`54.2%`, `46` named) | `0` |
| **Descriptive Pooled Summary** | **`0/94`** (`FPR = 0.0000`, illustrative `< 3.14%`) | **`35/52` (`67.3%`)** LC grid | **`35/38` (`92.1%`)** | `69/123` (`56.1%`) | `0` |

### 3.3 Exploratory Post-Unblinding & Single-Trial Sensitivity Thresholds (NOT 95% `CLs` Exclusions)

These single-trial / 3-trial / 4-trial light-curve thresholds (from `ROUND_3/exclusions_vs_sensitivity_ledger.json`) are reported strictly as **exploratory sensitivity diagnostics** (uncertain by at least 1 dex; SOSS not injected; reused empirical visit residuals):
- **TOI-1468 c (`G395H+MIRI`, `4.1 M_E`, H2/He):** Clear CH4 single real-visit trial `1e-3` (shifted-noise 3/3 `1e-4`); clear CO2 single real-visit trial `1e-6` vs **shifted-noise 3/3 `1e-2`** (one strong `1e-3` CO2 trial missed when BIC selected a quadratic NRS2 baseline); clear DMS `1e-6` detected / `1e-5` named; cloudy (`1 mbar`) DMS `1e-4` detected / `1e-3` named (corroborated separately by Pipeline B `CLs = 0.0004` for H2-rich air).
- **L 98-59 d (`G395H V1+V2`, clear H2S+SO2):** Shifted-noise recovery `4/4` up to `mu = 12` (4/4 alone yields only a `47.3%` 1-sided 95% binomial lower bound; corroborated separately by Pipeline B `CLs = 0.0001`), `2/4` at `mu = 18`, `0/4` at `mu = 28` and `32`.
- **MIRI Eclipse Injection Bias (85 Injected Cubes, distinct from real-data fits):** Ignoring planet b's eclipse produces a weighted mean depth bias of `-44.80 +- 3.46 ppm`, reduced to `-10.98 +- 3.61 ppm` with bounded midpoint deblending and `-13.88 +- 4.77 ppm` with free per-bin eclipse depth (whereas on 20 no-eclipse control cubes, bounded deblending adds `+25.19 +- 7.16 ppm`).
- **L 98-59 d Limb-Darkening Covariance Fix:** Using noisy per-bin limb-darkening derivatives attenuated L 98-59 d sulfur shape amplitude by `13%` (`0.87 +- 0.02`); replacing them with detector-mean derivatives restores `0.98 +- 0.01`, moves the real-cube `lnB` from `-0.817` to `-0.436` (null survives), and was adopted into Pipeline B (`-0.875` vs `-1.01`).

---

## 4. Controls, Opacity Forensics & Adversarial Mutation Certification

### 4.1 Positive Control (`WASP-39 b`) Timeline & Explicit Negative Controls

- **Round 2 Gate Failure & Amendment History:** The original Round 0 positive-control gate required WASP-39 b G395H-only (`jw01366-o003`) to recover `H2O >= 5 sigma`. The initial Round 2 run failed that gate (`3.22 sigma` in Pipeline A; `0.00 sigma` in Pipeline B, `+0.148` lnB in revised B G395H-only) before SOSS (`jw01366-o001`) was added in Round 3.
- **Combined SOSS+G395H Performance:** Pipeline A (`v3_ch4fixed`, `nlive=300`, `dlogz=0.05`, baseline `20965.6 ppm`) passes C5 decisively at **`CO2 = 19.07 sigma` (`lnB = +181.894`)** and **`H2O = 6.65 sigma` (`lnB = +22.095`)**. Pipeline B passes CO2 (`9.5 sigma`, dropping to `5.3 sigma` under a wide GP) but **still fails the combined H2O gate (`2.4 sigma`, `lnB = +2.889`)** with poor SOSS residuals (`chi2 = 291/32`). Round 4 passes fixed-window local GLS (`CO2 = 11.21 sigma`, `H2O = 13.86 sigma`) with global `+9.494` uniform / `+9.426` patchy. Compared with published G395H significances in Alderson et al. (2023, Nature 614, 664, `doi:10.1038/s41586-022-05591-3`: `CO2 = 28.5 sigma`, `H2O = 21.5 sigma`, `SO2 ~ 4.8 sigma`) and Feinstein et al. (2023, Nature 614, 670, `doi:10.1038/s41586-022-05674-1`), our conservative GP+TLSE pipelines discount real signals substantially, an essential calibration caveat when interpreting lead nulls.
- **Five Explicit Negative Controls (`v3_ch4fixed`, `ROUND_3/controls_validation.json`):** `neg_flat_white` (`-0.973`), `neg_pure_tlse_starspot` (`-1.906`), `neg_detector_offset_step` (`-1.423`), `neg_red_noise_gp` (`+0.439`), and `neg_phase_scrambled` (`-1.810`): **5/5 PASS**, all `triggered_detection = false`.

### 4.2 Verified Opacity & Instrumental Forensics (Properly Credited)

1. **`Exo_Transmit` CO2, O3 & CH4 Quantification (Crediting PLATON II 2020):** PLATON II (Zhang et al. 2020, `2004.09513`) previously reported opacity-generation errors in tables inherited from `Exo_Transmit` for HITRAN-sourced species, a group that includes O3 (CO2 was sourced from CDSD-4000, and PLATON II replaced CH4 with Rey et al. 2017). Integrating against official live HITRAN 296 K summed intensities (`data/opacities/hitran_reference_sums.json`, independently verified by Round 4) confirms exact 1 bar / 300 K ratios: `Exo_Transmit / HITRAN = 0.2584` (CO2 `2250-2400 cm^-1`), `0.2877` (CO2 `3550-3750 cm^-1`), `10.0826` (O3 `980-1080 cm^-1`), and `9.6794` (O3 `2050-2140 cm^-1`); ExoMolOP `v2/v3` CO2 gives `0.5569` / `0.5409` at 1 bar (`0.9646` / `0.9602` at 10 bar due to transmission-equivalent binning). In our `8`-pressure (`<= 1e6 Pa`) by `15`-temperature subset of upstream `opacCH4.dat`, `265` consecutive rows (`1.59198-2.07189 um`) are fully zero at every pressure up to `1e6 Pa` (at `1e7` and `1e8 Pa` in the complete upstream table some rows are populated, leaving `11` rows from `1.5920` to `1.6079 um` fully zero across all upstream pressures). Repairing those `265` rows via Voigt synthesis (`50,156` HITRAN lines; transmission-equivalent gap holds `0.517` of the HITRAN sum; `1.94x` full-sum scaling gives `CLs = 0.0733`) eliminates all fully-zero rows (`265 -> 0`; `712` individual zero cells remain across `169` partially affected rows, including `119/120` at `2.0740 um` and `115/120` at `2.0760 um`).
2. **`jw04098-o001` Archive `x1dints` Flux Collapse:** Confirmed across all three pipelines (`137.48x` full-order median drop in A; `0.3-12%` flux retention in B; `0.01130x` = `88.5x` on retained channels in R4) under `CAL_VER=3.0.0`, `jwst_1584.pmap`, `SUBSTRIP96` (related to known SUBSTRIP96 extraction defects `spacetelescope/jwst` #8780 and #9070).
3. **NRS1 Bad Channel near `3.018 um` (Crediting Haney 2026-12-29):** Seen in all four G395H visits examined (`3.01832`, `3.01807`, `3.01903`, `3.01846 um`; error ratios `2.8e7-9.0e7` vs neighbors; cleanly masked; extends Haney's reporting on `jw03557-o008` and GO 4711 without claiming universality beyond the 4 visits examined).
4. **MIRI/LRS Chromatic Ramp Confirmation (Crediting Holmberg+2026 `2607.00950`):** Confirms established wavelength-dependent MIRI/LRS ramp behavior (~1,500 ppm amplitude here: `2082.63-3668.91 ppm` in naive white-light common-mode division vs `2721.27-3027.16 ppm` with per-bin exponential ramps + eclipse deblending).
5. **Statistical False-Positive / False-Negative Traps:** Known methodological effects quantified here: unconstrained GP swallowing WASP-39 b CO2 (`lnB = -4.63` in pre-bounding ablation noted in `DEAD_ENDS.md`), omitting detector offsets on TOI-1468 c (`+4.64` atmo / `+5.19` TLSE white-noise artifact), and omitting BT-Settl TLSE on L 98-59 d (`+6.80` white-noise artifact).

### 4.3 Verifier Hardening, Transparent Post-R2 Amendment & Adversarial Mutation Kill Rates

The earlier under-hardened verifier (`10/29 = 34.48%` kill rate) was discarded and replaced in Round 0 with a pure-stdlib, relative-path, zero-`assert` verifier (`verifier/verify_lab03.py`, initial Round 0 seal `e05243e98a0ad4756c8129f2f998c9eda056cb54f8a9aa21864fea328f29ace9`). **After** observing Round 2 Pipeline B's empirical finding that repairing the CH4 gap moves TOI-700 d `mu = 4.34` from `CLs = 0.0383` to `0.0740` (and prior to Round 4), rather than altering the data, we transparently documented a single-case amendment (`6660bc3fdc0c9408d76dca04e9f314a7fd021b4235065706f28e2a3656d8e97f`) requiring `v2 mu=4.34` excluded (`< 0.05`), `v3 mu=4.34` not excluded (`>= 0.05`), and the new `v3` excluded point `mu=3.24` (`< 0.05`). This post-R2 check acts as a regression guard conditioned on that empirical result, not a prospective prediction. For the public `v1.0.0` release, the verifier was updated to adopt the narrowed `"highest tested excluded point"` canonical wording, support `UNSHIPPED_INPUTS.json` verification for bulk cubes omitted from the `< 100 MB` GitHub archive, and rely on cryptographic SHA-256 hash pinning (so clean `git archive` exports verify identically without depending on read-only filesystem bits).

- **Round 4 Independent Mutation Audit (Pipeline C, `python3 -I -B -O`):** **`47/47` (`100.0%`) KILLED** with intact receipt and **`46/47` (`97.87%`) KILLED** even when an attacker adversarially reseals `CUSTODY_RECEIPT.json` and Round 4's `payload_sha256` (only editing the verifier's own identity + resealing survives without an external receipt hash, mitigated by publishing `--expect-receipt-sha256` externally).
- **35-Case Dual-Mode Mutation Self-Test (`ROUND_3/mutation_self_test.py`):** Executed on an isolated temporary replica under `python3 -I -B -O`, logged in `ROUND_3/mutation_kill_receipt.json`.

---

## 5. Separate Dimension Assessment (Correctness / Completeness / Novelty) & Caveats

| Dimension | Round 4 Clean-Room Score (Pipeline C) | Summary Basis & Key Caveats |
|---|---:|---|
| **Correctness** | **`8.4 / 10`** | All three independent pipelines converge on the lead nulls (`L 98-59 d`: `-0.540` / `-0.875` / `-1.274`; `TOI-1468 c`: `+0.328` / `-0.802` / `-0.205`; `TOI-700 d`: `+0.869` / `-0.130` / `+0.012`), Pass-1's unconverged `-9.114` / `H2S +5.209` is fully disclosed and resolved, and CH4-gap repair honestly retracts TOI-700 d's `mu = 4.34` exclusion in Pipeline B. Caveats: Pipeline B fails the combined WASP-39 b H2O gate (`2.4 sigma`), R4 did not replicate Pipeline B's `0.05` `CLs` crossing under fixed nuisances, and `verify_lab03.py` was amended post-Round-2. |
| **Completeness** | **`8.5 / 10`** | All 9 usable visits + excluded `jw04098-o001`, live HITRAN sums + Voigt CH4 gap fix, 51 `20,000`-sim `CLs` rows, 5 negative controls, reconciled 40 spectral + 179 blind LC + 53 post-unblinding trials, 4 publication figures + `figure_data.json`, and 47-case Round 4 mutation audit are sealed in `CUSTODY_RECEIPT.json`. Caveats: raw FITS (`5.81 GB`) and extracted `.npz` cubes (`227.8 MB`) are omitted from the GitHub archive and declared with exact SHA-256 digests and MAST URLs in `UNSHIPPED_INPUTS.json`, blind LC suites calibrate the Pass-1 chain (C1+C2, no SOSS, no TOI-700 d LC suite), and Stage-3 `x1dints` inputs are shared across pipelines. |
| **Novelty** | **`7.0 / 10`** | Three narrowed target-specific contributions hold: (A) public 3-visit L 98-59 d repeatability & converged audit, (B) first `0.85-11.0 um` TOI-1468 c spectrum + first MIRI/LRS transmission extraction + first published transmission spectrum of TOI-1468 c corrected for the overlapping eclipse of planet b, and (C) first `0.85-2.52 um` spectrum of TOI-700 d specifically + measured `Exo_Transmit` CH4-gap `CLs` impact. Priority is provisional given prior-art search gaps (ADS, incomplete VizieR cone scans) and narrowed by Haney (2026-12-29), Meier Valdes+2025, Connors+2025, Brian Jordan's Skydex MIRI/LRS eclipse fit, Zhou+2022, Cadieux+2025 / Benneke in prep. / GO 10498, Pass+2026, Skydex TOI-700 d photometry, TRAPPIST-1 e/f spectra, Holmberg+2026, and PLATON II (2020). |

---

## 6. Publication Figures, Custody Manifest & Reproducibility Commands

### Publication Figures (Machine-Readable Source in `figures/figure_data.json`)
- `figures/fig1_wasp39b_positive_control.png`: WASP-39 b ERS 1366 SOSS+G395H positive control (`CO2` `19.07 sigma`, `H2O` `6.65 sigma`, baseline `20965.6 ppm`, 1.4 & 1.9 um H2O bands labeled, Pass-1 post-R2 SOSS amendment).
- `figures/fig2_l98_59d_repeatability_and_tlse.png`: L 98-59 d unpublished SOSS V1 (`jw01201-o311`; `jw04098-o001` excluded: `88.5x` retained / `137.5x` full-order loss) and G395H V1-vs-V2 repeatability (`+101 ppm` display shift; converged 3-seed Pipeline A `lnB = -0.540`, `H2S = -0.986`, `SO2 = -0.935`).
- `figures/fig3_toi1468c_full_0p85_11um_and_miri_eclipse.png`: TOI-1468 c full `0.85-11.0 um` fitted spectrum (MIRI extracted `<= 11.6 um`) and MIRI/LRS chromatic ramp diagnostic (`2082.6-3668.9 ppm` direct vs `2721.3-3027.2 ppm` per-bin deblended).
- `figures/fig4_toi700d_and_blind_audit.png`: TOI-700 d `0.85-2.52 um` transmission spectrum (provisional target-specific first; highlighting repaired `1.59-2.07 um` CH4 gap) and grouped histogram of all 40 blind spectral trials (`24` nulls, `12` strong, `4` weaker/cloudy, bin edge aligned at `lnB = 5.0`) plus cross-target end-to-end LC summary (`0/70` nulls, `35/52 = 67.3%` full grid, `25/26` strong; no TOI-700 d LC injections).

### Exact Reproducibility & External-Anchor Verification Commands (From Repository Root)
```sh
shasum -a 256 -c SHA256SUMS
anchor="$(shasum -a 256 CUSTODY_RECEIPT.json | awk '{print $1}')"
python3 -I -B -O verifier/verify_lab03.py --expect-receipt-sha256 "$anchor"
python3 -I -B -OO verifier/verify_lab03.py --expect-receipt-sha256 "$anchor"
(cd ROUND_4 && shasum -a 256 -c freeze.sha256)
```
When verifying a downloaded release independently, obtain `anchor` from the external release publication record rather than computing it locally from the archive. Raw STScI MAST Level-3 FITS (`5,807,165,760` bytes across 10 visits) and extracted cubes (`227,756,889` bytes) can be independently refetched, hash-verified, and re-extracted via `scripts/extract_x1dints_cube.py` using the exact commands, `download_url`, `mast_uri`, and SHA-256 records in `UNSHIPPED_INPUTS.json`, `ROUND_0/parent_custody_manifest.json`, and `ROUND_0/parent_wasp39b_soss_custody.json`, and all shipped files are bound by SHA-256 and byte size in `CUSTODY_RECEIPT.json` and `SHA256SUMS`.
