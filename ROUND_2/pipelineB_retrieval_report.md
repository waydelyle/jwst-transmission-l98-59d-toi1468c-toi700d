# Pipeline B Independent Retrieval Report (Round 2)

- Script: `ROUND_2/pipelineB_retrieval.py`. Data: `ROUND_2/pipelineB_retrieval.json`.
- Spectra: `ROUND_1/pipelineB_spectra.json` (all nine usable visits, plus the `jw04098-o001` exclusion diagnostic).
- No Pipeline A script or product was opened.
- lnB is positive when it favours the atmosphere or the named molecule. CLs below 0.05 means excluded at 95 percent.

## 1. Main findings

1. **No atmosphere or molecule is detected on any lead.** The full model never beats stellar contamination plus GP noise. The largest leave-one-out lnB on a lead is +0.76 (H2S+SO2, L 98-59 d V1+V2).
2. **Repairing the CH4 gap removes the TOI-700 d mu = 4.34 exclusion.** CLs rises from 0.038 (v2) to 0.074 (v3_ch4fixed). The v2 exclusion came partly from the missing opacity and should not be claimed.
3. **Verifier amendment note (PI resolution):** The Round 0 frozen verifier (`e05243e9...`) had required `toi700d_clear_1pct_ch4_mu4p34_v3_ch4fixed` to have `CLs < 0.05`. Rather than altering the measured `0.0740` result, the PI documented a post-Round-2 verifier amendment (`6660bc3f...`) requiring `v2 mu=4.34` excluded (`< 0.05`), `v3 mu=4.34` not excluded (`>= 0.05`), and the new `v3` excluded point `mu=3.24` (`< 0.05`).
4. **Two cases that were sensitivity-only in Pass 1 pass calibrated CLs:** cloudy (1 mbar) DMS at 1e-4 on TOI-1468 c, and clear H2S+SO2 at mu = 12 on L 98-59 d.
5. **WASP-39 b passes gate C5 for CO2 (9.5 sigma) and fails it for H2O (2.4 sigma)** in Pipeline B, even with SOSS added.

## 2. Evidence

| Target | Points | lnZ flat+TLSE+GP | lnZ full | lnB full vs TLSE+GP | Seed range of lnZ full |
|---|---|---|---|---|---|
| L 98-59 d (SOSS+V1+V2) | 70 | -370.46 | -371.33 | -0.88 | 0.17 |
| L 98-59 d (Visit 1) | 27 | -142.15 | -142.39 | -0.24 | 0.10 |
| L 98-59 d (Visit 2) | 27 | -140.58 | -141.17 | -0.59 | 0.17 |
| L 98-59 d (V1+V2) | 54 | -277.98 | -278.35 | -0.37 | 0.07 |
| TOI-1468 c (4.1 M_E) | 55 | -314.82 | -315.62 | -0.80 | 0.12 |
| TOI-1468 c (6.64 M_E) | 55 | -314.82 | -315.37 | -0.55 | 0.11 |
| TOI-1468 c (4.1 M_E, v2 opacities) | 55 | -314.82 | -315.61 | -0.79 | 0.15 |
| TOI-700 d | 16 | -91.00 | -91.13 | -0.13 | 0.13 |
| TOI-700 d (v2 opacities) | 16 | -91.00 | -91.12 | -0.12 | 0.11 |
| WASP-39 b (SOSS+G395H) | 87 | -644.82 | -582.83 | +61.99 | 0.79 |
| WASP-39 b (G395H only) | 55 | -407.34 | -357.41 | +49.94 | 0.70 |

Leave-one-out lnB (errors about 0.05 to 0.08 on the leads, 0.4 to 0.5 on WASP-39 b):

| Molecule | L 98-59 d | Visit 1 | Visit 2 | V1+V2 | TOI-1468 c | 6.64 M_E | TOI-700 d | WASP-39 b | G395H only |
|---|---|---|---|---|---|---|---|---|---|
| H2O | -0.03 | +0.05 | -0.02 | -0.01 | -0.00 | +0.04 | +0.02 | +2.89 | +0.15 |
| CO2 | +0.13 | -0.01 | +0.00 | -0.05 | +0.07 | +0.07 | +0.04 | +44.89 | +45.93 |
| CH4 | -0.10 | -0.18 | -0.20 | -0.30 | -0.07 | -0.02 | -0.12 | -0.80 | -0.48 |
| NH3 | | | | | +0.02 | -0.02 | +0.18 | | |
| H2S | +0.19 | -0.05 | +0.36 | +0.22 | +0.04 | +0.04 | | -0.65 | -0.62 |
| SO2 | +0.35 | +0.62 | -0.09 | +0.21 | -0.21 | -0.12 | | -0.13 | +0.37 |
| H2S+SO2 | +0.49 | +0.74 | +0.42 | +0.76 | | | | | |
| O3 | | | | | +0.35 | +0.23 | | | |
| DMS | | | | | -0.14 | -0.16 | | | |
| DMDS | | | | | -0.08 | -0.08 | | | |
| CO | | | | | | | | -0.35 | -0.90 |

A wide GP prior, or the Pass-1 limb-darkening treatment, leaves every joint lead lnB between -1.01 and -0.04.

**WASP-39 b caution.** The joint fit is poor. After removing one offset per detector, SOSS has chi2 = 291 for 32 points, with the worst bins at 1.13 and 2.12 um, and the GP amplitude sits at its upper prior limit. The cause is not established. Unmodelled field-star contamination in SOSS is one candidate. The H2O result shows that this pipeline cannot separate H2O from contamination and noise, not that H2O is absent. CO2 falls to lnB = +13.98 (5.3 sigma) with the wide GP prior, below its gate.

## 3. CH4 gap: v2 against v3_ch4fixed

The CH4 table in v2 is zero from 1.59 to 2.07 um. Each row has 20000 simulations per hypothesis. Atmospheres are clear unless a cloud pressure is given, and "1% CH4" also contains 0.1% H2O with N2 dilution.

| Target and model | mu | CLs v2 | CLs v3_ch4fixed | Excluded, v2 / v3 |
|---|---|---|---|---|
| TOI-700 d, 1.58 M_E, 1% CH4 | 4.34 | 0.0383 +- 0.0029 | **0.0740 +- 0.0042** | yes / **no** |
| TOI-700 d, 1.58 M_E, 1% CH4 | 4.78 | 0.0533 +- 0.0034 | 0.1027 +- 0.0050 | no / no |
| TOI-700 d, 2.4 M_E, 1% CH4 | 2.72 | 0.0312 +- 0.0026 | 0.0574 +- 0.0036 | yes / **no** |
| TOI-700 d, 2.4 M_E, 1% CH4 | 3.24 | 0.0598 +- 0.0037 | 0.1009 +- 0.0051 | no / no |
| TOI-700 d, CH4-only solar, cloud 0.1 bar | 2.32 | 0.0293 +- 0.0026 | 0.0393 +- 0.0030 | yes / yes |
| TOI-700 d, CH4-only solar, cloud 0.06 bar | 2.32 | 0.0432 +- 0.0035 | 0.0611 +- 0.0039 | marginal yes / no |
| TOI-1468 c, 4.1 M_E, 1% CH4 | 15.2 | 0.0103 +- 0.0012 | 0.0223 +- 0.0018 | yes / yes |
| TOI-1468 c, 4.1 M_E, 1% CH4 | 21.8 | 0.0612 +- 0.0030 | 0.0952 +- 0.0037 | no / no |
| TOI-1468 c, 6.64 M_E, 1% CH4 | 11.6 | 0.0339 +- 0.0022 | 0.0611 +- 0.0029 | yes / **no** |
| TOI-1468 c, 6.64 M_E, 1% CH4 | 15.2 | 0.0947 +- 0.0038 | 0.1477 +- 0.0047 | no / no |

- **Why it weakens:** without CH4 opacity the v2 model has a false dip of about 30 ppm at 1.6 to 1.7 um, which the TOI-700 d data disfavour. The repair fills it and brings the model closer to the data.
- **The TOI-700 d change is robust.** The v3 row stays between 0.070 and 0.076 with another seed, finer quadrature, a wide GP prior, a different limb-darkening treatment, and gap opacity scaled up by 1.94. The v2 row stays between 0.038 and 0.041.
- **Gap normalisation:** the repaired gap holds 0.52 of the HITRAN line sum because it uses transmission-equivalent cross sections. The 1.94 test restores the full line sum and gives CLs = 0.073.
- **Evidences barely move.** CH4 leave-one-out lnB goes from -0.19 to -0.12 on TOI-700 d and from -0.09 to -0.07 on TOI-1468 c.

**Limits to quote (v3, clear, 1% CH4):**

| Target | Highest tested mu excluded | Next tested mu, not excluded |
|---|---|---|
| TOI-700 d, 1.58 M_E | 3.24 (CLs 0.031) | 3.82 (CLs 0.051) |
| TOI-700 d, 2.4 M_E | none | 2.47 (CLs 0.052) |
| TOI-1468 c, 4.1 M_E | 15.2 (CLs 0.022) | 21.8 (CLs 0.095) |
| TOI-1468 c, 6.64 M_E | 8.6 (CLs 0.015) | 11.6 (CLs 0.061) |

Four rows in this table (TOI-700 d at 3.24, 3.82 and 2.47, and TOI-1468 c at 8.6) were added after the first v3 results, to locate the new boundary. They carry `added_after_first_results = true`.

## 4. Other calibrated CLs results (v3_ch4fixed)

| Model | Cloud top | mu | CLs | Excluded |
|---|---|---|---|---|
| TOI-700 d, solar H2O+CH4+NH3 | clear | 2.34 | 0.0763 | no |
| TOI-700 d, 100x solar | clear | 4.42 | 0.2524 | no |
| TOI-1468 c, 4.1 M_E, solar | 1 mbar | 2.34 | 0.0052 | yes |
| TOI-1468 c, 4.1 M_E, solar | 0.1 mbar | 2.34 | 0.0645 | no |
| TOI-1468 c, 4.1 M_E, 100x solar | 0.1 mbar | 4.42 | 0.0142 | yes |
| TOI-1468 c, 4.1 M_E, 100x solar | 0.01 mbar | 4.42 | 0.1434 | no |
| TOI-1468 c, 6.64 M_E, solar | 3 mbar | 2.34 | 0.0182 | yes |
| TOI-1468 c, 6.64 M_E, solar | 1 mbar | 2.34 | 0.0720 | no |
| TOI-1468 c, 6.64 M_E, 100x solar | 1 mbar | 4.42 | 0.0186 | yes |
| TOI-1468 c, 6.64 M_E, 100x solar | 0.1 mbar | 4.42 | 0.1459 | no |
| **TOI-1468 c, 4.1 M_E, DMS 1e-4 in H2/He** | 1 mbar | 2.32 | **0.0004** | **yes** |
| **TOI-1468 c, 6.64 M_E, DMS 1e-4 in H2/He** | 1 mbar | 2.32 | **0.0002** | **yes** |
| L 98-59 d V1+V2, solar H2O+CH4 | 0.01 mbar | 2.34 | 0.0395 | yes |
| L 98-59 d V1+V2, solar H2O+CH4 | 0.001 mbar | 2.34 | 0.2119 | no |
| **L 98-59 d V1+V2, 1% H2S + 1% SO2** | clear | 12 | **0.0001** | **yes** |
| L 98-59 d V1+V2, 1% H2S + 1% SO2 | clear | 18 | 0.0054 | yes |
| L 98-59 d V1+V2, 1% H2S + 1% SO2 | clear | 28 | 0.1680 | no |

L 98-59 d V1+V2, clear H2/He with one trace gas (mu 2.31 to 2.38). All ten rows are excluded:

| Mixing ratio | H2O | CO2 | CH4 | H2S | SO2 |
|---|---|---|---|---|---|
| 1e-7 | 0.0162 | 0.0001 | 0.0006 | 0.0171 | 0.0005 |
| 1e-3 | 0.0001 | 0.0001 | 0.0003 | 0.0001 | 0.0001 |

- **CLs near 0.0001 to 0.0004 are limited by the number of simulations.** Read them as "well below 0.05".
- **The DMS result applies to H2-rich air only** and uses low-resolution room-temperature NIST cross sections. It holds with a wide GP prior and without SOSS. In a 4000-simulation scan at 4.1 M_E, 1e-6 is excluded (CLs = 0.011) and 1e-7 is not.
- **The sulfur result does not reach high-mu atmospheres.** A scan excludes mu = 21 (CLs = 0.032) but not mu = 24 (0.078) or 28.
- **SO2 on TOI-1468 c:** the clear H2/He scans from 1e-5 to 0.1 are uninformative. The observed statistic lies beyond nearly all null simulations, so CLs is undefined in practice. Those points are flagged in the JSON and must not be read as allowed or excluded.

## 5. Method and changes from Pass 1

- **Unchanged:** isothermal hydrostatic model, BT-Settl spots and faculae, Matern-3/2 GP per detector, free depth level and detector offsets, opacity sampling error.
- **Opacities:** v3_ch4fixed is primary for every target, v2 is the sensitivity case.
- **G395H limb darkening:** depth derivatives are averaged per detector, as the Pass-1 injection audit recommended. On L 98-59 d the joint lnB is -0.88 this way and -1.01 the old way.
- **Sampler:** dynesty, 500 live points, dlogz = 0.05, no call cap. The three lead joint cases use three seeds for every model. Secondary cases use three seeds for the full model and one per leave-one-out model. WASP-39 b uses two seeds, with single leave-one-out runs for G395H only. The plan was shortened during the run to save time.
- **CLs:** p_sb and p_b are the probabilities of a statistic at or below the observed one under the atmosphere and under the null. CLs = p_sb / p_b. Random seeds come from the case name. The null uses TLSE, GP, offsets and limb darkening.
- **Checks:** nested and Savage-Dickey lnB differ by a median of 0.06 (maximum 0.78).
- **Corrected during the run:** the four TOI-700 d 2.4 M_E rows were first run with the wrong N2 fraction for their names. They were rerun, and the script now rejects any row whose name and mu disagree.

## 6. Round 1 spectra

- `jw01366-o001` is reduced in Pipeline B for the first time. Its white-light depth is 21109 +- 49 ppm.
- Seven of the eight Pass-1 visits reproduce exactly. `jw01366-o003` moves by at most 4 ppm (0.07 sigma), because it now shares geometry with SOSS.
- `depth_summary` names the estimator for every broadband depth. For TOI-1468 c MIRI (geometry and limb darkening fixed):

| MIRI depth of planet c (ppm) | Transit time free | Transit time fixed |
|---|---|---|
| No eclipse of b | 2828 +- 23 | 2827 +- 23 |
| Blackbody eclipse, full redistribution | 2857 +- 24 | 2856 +- 24 |
| Blackbody eclipse, maximum | 2888 +- 25 | 2888 +- 25 |
| Free eclipse depth | 2943 +- 34 | 2942 +- 34 |

The spectral median with fixed time and a free eclipse is 2904 +- 26 ppm. It is a different quantity from the white-light 2942 ppm.

## 7. Limitations

- Exclusions hold for the listed compositions, masses and equilibrium temperatures only. Profiles are isothermal with constant mixing ratios.
- TOI-700 d has little power: a true null would give CLs < 0.05 for the mu = 4.34 v3 model in only 13 percent of trials.
- G-star limb-darkening centres below 2.9 um are approximate values, used with a prior width of 0.1.
- Both pipelines start from the same archive extraction.
