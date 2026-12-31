# Round 4 Independent Clean-Room Audit of the JWST Atmosphere Replay

**PASS_WITH_CAVEATS** | **CALIBRATED_NULL_VERIFIED** | Independent Pipeline C

None of the three leads clears the atmospheric evidence threshold. This conclusion survives a different extraction and a different model grid. It does not establish that any planet lacks an atmosphere. The most consequential change is the loss of Pipeline B's TOI-700 d exclusion at mu 4.34 when missing methane opacity is restored. These independent checks confirm sensitivity to opacity. They do not independently establish the location of that exclusion boundary.

Payload SHA-256 `d9a058174b4115843f88af703710ca84630f1ade3144402ec520b1893d119058`

| Dimension | Assessment |
|---|---|
| Correctness 8.4/10 | All three pipelines support the lead nulls. Specific exclusions depend on opacity, mass and nuisance models. The verifier was amended after seeing a result. |
| Completeness 8.5/10 | Nine usable visits, a documented exclusion, controls, and both injection records were checked. Raw FITS files were pruned. The light-curve tests have limited coverage and no SOSS injections. |
| Novelty 7.0/10 | The target-specific combination, eclipse treatment and measured opacity impact are useful. Prior extractions, atmospheric studies, instrumental work and opacity warnings narrow priority claims. |

## Isolation, freeze and reproducibility

Before examining earlier reductions, results, the verifier or reports, Pipeline C read only the ten cube archives, the five opacity and stellar archives, the HITRAN reference JSON and the supplied orbital priors. The specification identified the suspected channel, gap, exclusion and test points in advance. The implementation is independent. Input calibration, archive masks, reference tables and those hypotheses are shared.

Run `cleanroom_audit_pipelineC.py` in the supplied numerical environment with `-B` and again with `-B -O`. The first result is preserved in `replay_B.json`. It is byte-identical to `independent_science.json` from the second run, including the individual spectra. Both hash to `de27b68cb507a627326371824858957e65eab499bac8c210a5dd84d5be714bed`. The independent script hash is `7d0035baf522f49d7ac5fe98e4cb1960f860119bdc7c32a7289ff7d923752933`. Check all three with `(cd ROUND_4 && shasum -a 256 -c freeze.sha256)`. The release payload binds the frozen science digest, post-freeze checks and mutation cases. Its digest excludes the payload hash and verification metadata.

After freeze all ten SHA-256 digests were compared with the two custody manifests. All match. All arrays loaded without pickle, with compatible dimensions, ordered integration, time and wavelength axes, and retained-channel coverage checks. The ten pruned FITS entries total 5,807,165,760 bytes. Their provenance is recorded, though the raw FITS bytes were not independently rehashed or re-extracted at the detector level.

## Independent light curves

Pipeline C formed 0.04 um bins and 0.25 um MIRI bins, retaining at least three channels. Each channel was normalized and combined with fixed relative inverse-variance weights, outliers were screened, white-light time and duration were fitted, and each bin was regressed on a limb-darkened occultation and baseline. The occultation uses numerical integration over the planet disc, the supplied impact parameter and radius ratio, and a wavelength-dependent approximate linear limb law. Five-minute residual bins inflate the formal error when needed. The timing residual is relative to the nearest catalogue epoch in BJD. Errors below are median per-bin uncertainties, not the uncertainty in the visit median.

| Visit | Target and mode | Bins | Depth ppm | Error ppm | dt min |
|---|---|---:|---:|---:|---:|
| jw01201-o311 | L 98-59 d SOSS | 55 | 1967.77 | 38.55 | -2.21 |
| jw01224-o001 | L 98-59 d G395H V1 | 56 | 1953.51 | 43.65 | +0.57 |
| jw04098-o002 | L 98-59 d G395H V2 | 56 | 1923.65 | 42.14 | -0.73 |
| jw03557-o007 | TOI-1468 c SOSS | 55 | 3150.81 | 59.70 | -9.36 |
| jw03557-o008 | TOI-1468 c G395H | 56 | 3071.88 | 48.01 | -8.31 |
| jw03557-o009 | TOI-1468 c MIRI | 27 | 2856.03 | 166.19 | -7.80 |
| jw06193-o001 | TOI-700 d SOSS | 55 | 646.47 | 36.49 | -0.52 |
| jw01366-o001 | WASP-39 b SOSS | 55 | 20958.34 | 76.27 | -21.42 |
| jw01366-o003 | WASP-39 b G395H | 56 | 20969.36 | 195.50 | -19.83 |

All nine medians are within 2.1% of the verifier references. R4 includes SOSS orders 1 and 2 over approximately 0.65 to 2.80 um and MIRI bin centres from 5.41 to 11.83 um. A and B use narrower cuts. Detector edges, chromatic baseline systematics and limb darkening can affect the differences. The broad replay is a stress test.

The median order-one flux on retained channels for jw04098-o001 is 0.01130 times that of jw01201-o311. Different masks explain why this differs from the full-order ratio. The collapsed visit was excluded. The NRS1 channel at 3.01832, 3.01807, 3.01903 and 3.01846 um for L V1, L V2, TOI-1468 c and WASP-39 b respectively has median error 28 to 90 million times the local median. All four masks already exclude it. This extends the Haney channel observation without establishing a detector-level cause.

For TOI-1468 b a circular half-period secondary conjunction and catalogue duration place its midpoint 71.50 min ahead of c's predicted transit. The nominal overlap is **17.00 min**. Using c's measured centre and duration gives **24.80 min**, consistent with the reported approximately 24.6 min. Eclipse timing can change with eccentricity. A per-bin free eclipse coefficient, quadratic time trend and 8 and 40 minute exponentials give deblended minus omitted shifts of **+15.98 ppm median**, **+79.53 ppm inverse-variance mean** and **644.92 ppm maximum absolute**. The largest excursion is negative in the red tail. An unrestricted coefficient is sensitive to the ramp and noise. It is not a measured physical eclipse spectrum. B's white-light free fit moves 2827 to 2942 ppm with an eclipse of 181.5 +/- 33.8 ppm (within 0.9 sigma of the ~151 ppm blackbody depth implied at 6.80 um by Meier Valdes+2025's 1024 +/- 78 K dayside temperature, though above a 101.6 ppm 873 K ceiling). The 85 eclipse-injected curves give mean biases of -44.8 +/- 3.5 ppm omitted and -11.0 +/- 3.6 ppm bounded. These are distinct estimators. With no eclipse injected, B's bounded correction can itself bias the answer by about +25 ppm.

## Model comparison

The grid uses isothermal slant columns, equilibrium temperature, one tabulated opacity slice near 100 Pa, Rayleigh continuum and cloud truncation. Each lead has ten single species plus two mixture families, five molecular weights, three abundances and three cloud pressures. Likelihoods are averaged with equal discrete weights. At fixed atmosphere, visit-specific BT-Settl contamination templates and white or Matern-3/2 noise are integrated, projecting out a constant per detector or order using generalized least squares with the offset normalization retained. The GP grid spans 15 to 900 ppm and 0.07 to 0.8 um. The same nuisance grid enters the null. This is a finite-grid robustness check with additive stellar perturbations, approximate bin averaging, no CIA treatment and no inferred limb-darkening covariance. Family vs null is a different contrast from A and B's species leave-one-out factors. Numerical equality is not expected.

| Lead | A joint lnB | B joint lnB | R4 joint lnB | R4 largest family lnB |
|---|---:|---:|---:|---:|
| L 98-59 d | -0.540 | -0.875 | -1.274 | -0.720 H2O |
| TOI-1468 c | +0.328 | -0.802 | -0.205 | +0.327 H2O |
| TOI-700 d | +0.869 | -0.130 | +0.012 | +0.166 H2S+SO2 |

**L 98-59 d.** Pass 1's capped 120-live-point joint result -9.114 is withdrawn. Its conditional H2S removal gave +5.209 (3.23 sigma by the project's conversion), with reported visit removal values +1.357 and +0.621. It did not satisfy joint evidence or replication. Recomputing A's three 500-live-point, dlogz 0.04, uncapped differences gives -0.449, -0.850 and -0.321. The mean is -0.540 with sample scatter 0.276. A's H2S and SO2 means are -0.986 and -0.935. The V1/V2 H2S values are -0.173/+0.106 and SO2 +0.376/-0.208. B gives +0.189, +0.348 and +0.488 for H2S, SO2 and joint removal. Its two-visit joint sulfur removal gives +0.760. R4 gives -0.995, -1.077 and -1.237 for the corresponding families.

R4 V1 versus V2 centred Pearson r is +0.313 for 56 matched bins (global centring) and +0.316 after detector-wise centring. A reports +0.09 and approximately zero on two coarser detector sets. B reports V2 minus V1 of -58.7 +/- 9.0 ppm and residual chi-square 19.32 for 25 degrees of freedom after offsets. A finds V1 minus V2 near 100 ppm. The baseline before ingress is shorter for V1. Consistency after offsets does not identify sulfur. B's calibrated clear sulfur cases at mu 12, 18 and 28 give CLs 0.000053, 0.00543 and 0.168. High molecular weight and high-resolution claims remain open.

**TOI-1468 c.** At 4.1 Earth masses the v3 species results are as follows.

| Gas | A removal | B removal | R4 family |
|---|---:|---:|---:|
| CH4 | -0.018 | -0.066 | -0.229 |
| CO2 | +0.028 | +0.066 | -0.235 |
| H2O | +1.046 | -0.003 | +0.327 |
| NH3 | -0.299 | +0.020 | -0.462 |
| O3 | +0.547 | +0.350 | +0.131 |
| H2S | +0.013 | +0.044 | -0.069 |
| SO2 | -0.818 | -0.211 | -1.351 |
| DMS | -0.342 | -0.136 | -0.781 |
| DMDS | -0.507 | -0.085 | -0.349 |

R4 also tests CO (+0.321). B gives -0.549 joint at 6.64 Earth masses and -0.789 with v2 at 4.1. Neither supports Haney's methane hint. Detector offsets matter. Earlier white-noise fits omitting them showed +4.64 atmospheric and +5.19 stellar evidence. At 6.64 Earth masses B's clear 1% methane mu 11.6 changes from 0.0339 to 0.0611, with the added mu 8.6 case at 0.0152. At 4.1 Earth masses mu 15.2 remains below 0.05 and 21.8 above it. Room-temperature NIST sulfur organics are approximate. The cloudy DMS 1e-4 results of 0.000368 and 0.000224 apply to the specific hydrogen-rich 1 mbar models only.

**TOI-700 d.** Joint v2 to v3 lnB moves +0.795 to +0.869 in A, -0.125 to -0.130 in B, and +0.01243 to +0.01175 here. A's largest species value is +1.242 for NH3. B's methane removal moves -0.186 to -0.119. GP versus white lnB is +0.036 in A, +3.347 in B for the flat comparison and +25.583 in R4 with stellar marginalization. The broad SOSS edges, noise priors and extraction differ. A single visit cannot establish that correlated structure is planetary.

### Methane sensitivity and the amended rule

All 51 calibrated rows reconcile with the ledger, CLs matches the recorded tail probability ratios, and 29 rows are excluded. The 20,000 simulations per hypothesis are Pipeline B's. Their summaries were audited without rerunning that sampler. At 1.58 Earth masses with 1% methane and 0.1% water diluted by N2 in H2/He, B's mu 4.34 amplitude falls from 68.19 to 51.86 ppm after repair. The v2 dip near 1.6 to 1.7 um artificially increased discrimination. CLs moves **0.0383 +/- 0.0029 to 0.0740 +/- 0.0042**. The v3 exclusion is lost. Power under the null is only 13.34%. B's alternate seeds, quadrature, GP, limb treatment and 1.94 scaling remain near 0.070 to 0.076.

The highest tested excluded v3 point is mu 3.24 (0.0309). Mu 3.82 is marginal (0.0507 +/- 0.0033). These two points, the 2.4 Earth mass mu 2.47 point and TOI-1468 c mu 8.6 were added after the first results. The release canonical block now accurately labels mu 3.24 as the highest tested excluded point rather than a continuously measured boundary. Clear solar gives 0.0763. At 2.4 Earth masses mu 2.72 moves 0.0312 to 0.0574 and mu 2.47 gives 0.0521 versus 0.0327 in a smaller exploratory scan.

The blind R4 test evaluates a Gaussian lower-tail ratio Phi(z - s)/Phi(z) for a unit-normalized projected template, observed projection z and expected signal norm s. Noise and stellar parameters are fixed at the null fit. For a 1 bar mixture of 0.5% CH4, 1% water and 0.1% CO2, mu 4.34 gives 0.0281 to 0.0335 and mu 3.24 gives 0.00342 to 0.00497. At 0.1 bar the corresponding results are 0.0831 to 0.0838 and 0.0193 to 0.0201. Other frozen methane fractions even change the direction. These are conditional sensitivities.

After freeze, `postfreeze_checks.py` used B's reported fractions, mu and 10 bar cloud pressure on the R4 spectrum. At mu 4.34 the expected norm declines 2.45 to 2.11 and conditional CLs rises 0.00323 to 0.00372. At mu 3.24 it rises 0.000103 to 0.000178. Restricting to 0.85 to 2.45 um gives 0.00336 to 0.00421 and 0.000110 to 0.000212. Fixed nuisance parameters, approximate opacity and the different spectrum give tighter conditional limits. **The R4 calculation does not replicate the 0.05 crossing.** Attribute that result specifically to B and retain its calibrated non-exclusion.

DEAD_ENDS records an original verifier digest `e05243e98a0ad4756c8129f2f998c9eda056cb54f8a9aa21864fea328f29ace9` and an original requirement that v3 mu 4.34 be excluded. The post-R2 rule now requires v2 exclusion, v3 non-exclusion and the added v3 mu 3.24 exclusion. The post-R2 verifier digest `6660bc3fdc0c9408d76dca04e9f314a7fd021b4235065706f28e2a3656d8e97f` and subsequent `v1.0.0` release seal are recorded in `CUSTODY_RECEIPT.json`. The earlier Round 0 bytes were unavailable for a source diff. Preserving the observation was appropriate. The revised check is a regression test conditioned on that result and cannot validate it prospectively.

## Positive and negative controls

WASP-39 b is a benchmark. The historical G395H-only water gate failed at 3.22 sigma in A and 0.00 in B. The new B G395H-only water removal gives lnB +0.148. Adding SOSS changed the test. A's combined baseline is 20965.6 ppm with global lnB +194.367 and CO2/H2O removals +181.894/+22.095 (19.07/6.65 sigma). B's combined global value is +61.994 with removals +44.893/+2.889 (9.5/2.4 sigma). B fails the combined water gate. Its SOSS chi-square is 291 for 32 points and its CO2 drops to 5.3 sigma under a wider GP. The supplied Alderson comparison is 28.5 and 21.5 sigma in G395H. These differences limit quantitative sensitivity claims.

R4 local CO2 at 3.93 to 4.72 um and water at 1.12 to 1.72 um give 11.21 and 13.86 sigma with slope, intercept and diagonal per-bin GLS covariance. These are fixed-window contrasts. They cannot restore B's failed global water test. Uniform and patchy global lnB are +9.494 and +9.426. The latter scales template amplitudes by 0.35, 0.65 or 0.85 to approximate cloudy coverage. The difference gives no useful preference.

All five Round 3 negatives remain below threshold. The lnB values for flat white, starspot, detector step, red GP and scrambled phase are -0.973, -1.906, -1.423, +0.439 and -1.810. Recounting archived trial rows at lnB 5 gives: the v2 spectral audit has 0/24 null triggers, 11/16 positive recoveries and 10/12 strong recoveries; the light-curve audit has 0/70 null triggers, **35/52 full requested (67.3%)**, 25/26 strong and 58/107 blind positives. Pooled strong recovery is **35/38 (92.1%)**. Pooled null triggers are **0/94**, also zero at 3. The illustrative independent-binomial upper 95% bound is 3.14%. Reused residuals limit that interpretation.

Light-curve logs are reconciled earlier trials, with C1 and C2 only, no C3 replication gate and no SOSS injections. Recorded lnZ differences agree with tabulated lnB to 0.00011. Two real passthroughs and 53 post-unblinding trials stay outside blind positive rates. Of 107 blind positives, 46 received species names with zero recorded wrong names. The exploratory shifted-noise three-of-three CO2 threshold is 1e-2 versus 1e-6 in a single real-visit trial. The methane values are 1e-4 and 1e-3 respectively. Four-of-four sulfur recoveries at mu 12 and single cloudy DMS recoveries cannot establish 95% sensitivity by themselves. Keep the independent simulation ledger separate.

## Opacity checks

Cross sections in cm2 were integrated over increasing wavenumber by trapezoids at 300 K. Ratios below use the archived HITRAN 296 K sums. The 1 and 10 bar areas in the science file reproduce the reference integrals to rounding. V2 and v3 agree in these bands.

| Band, inverse cm | Exo_Transmit 1 bar | v2 1 bar | v3 1 bar | v3 10 bar |
|---|---:|---:|---:|---:|
| CO2 2250 to 2400 | 0.25845 | 0.55695 | 0.55695 | 0.96456 |
| CO2 3550 to 3750 | 0.28765 | 0.54092 | 0.54092 | 0.96015 |
| O3 980 to 1080 | 10.08263 | 0.99828 | 0.99828 | 1.00800 |
| O3 2050 to 2140 | 9.67936 | 0.95835 | 0.95835 | 1.00084 |

The repaired CO2 table still falls well below the line sums at 1 bar. Transmission binning and physical conditions matter. Raw line lists were not re-downloaded. The CH4 gap occupies 265 fully zero rows from 1.591977 through 2.071885 um in our 8-pressure (up to 1e6 Pa) by 15-temperature Exo_Transmit and v2 subsets (11 rows from 1.5920 to 1.6079 um are fully zero across the complete upstream table). V3 has zero fully missing rows, with 712 zero cells in 169 partially affected rows. At 2.073954 and 2.076025 um, 119 and 115 of 120 cells remain zero. Round 1 reports a 1 bar repaired gap integral of 7.398e-20 against 1.432e-19, ratio 0.5166. Row repair alone does not guarantee absolute normalization.

## Regression and custody tests

Run `python3 -I -B -O mutation_audit.py` for the paired tests. The suite builds an isolated copy, fills the two temporary reports with the verifier's own claims block, and generates a temporary inventory including the ten pruned records. The pre-test fixture uses explicitly synthetic counts to avoid a circular dependency. The baseline returned zero before mutation. The restored baseline also returned zero. The final payload uses measured counts. Use `--verify-final` for a separate baseline with the delivered audit files. No live verifier or release documents were edited.

**47/47 (100%) intact and 46/47 (97.87%) resealed**. Both exceed 95%. Each kill required a nonzero exit and parsed failure. The ledger stores per-case hashes, exit status and diagnostic codes. Cases 1 through 29 exercise the original scenarios, including all lead fabrications, both control species and factors, injection rows and rates, custody, cube bytes, opacity, CLs, prose, deletions, verdict, priors and verifier identity. Additional cases test privacy, escaped dash hygiene, recovery counts, historical suppression, v3 substitution, both amended CLs points, ledger disagreement, R4 inconsistencies, scores, citations, priority, figure removal, opacity summaries and B arithmetic. No bare assertions or forbidden Unicode characters were written as fixtures.

Only the changed verifier docstring in a separately constructed disposable replica survived resealing. Recomputing a local receipt also changes which verifier it trusts. Publish a trusted receipt digest independently and check it with `--expect-receipt-sha256`. A changed receipt without that external comparison can pass. This test measures regression coverage, not independent proof of all numerical claims. The verifier also flags a historical zero water value if it shares a final-report line with the combined WASP-39 b label. Separate historical and current results. Keep the large individual MIRI residual separate from the median in release prose.

## Scope of priority and publication

The supplied rivalry and dead-end records disclose prior-art search gaps including ADS, limited catalogue coverage, rate limits and incomplete early code searches. Treat priority as provisional.

- L 98-59 d has earlier HST/WFC3 spectra (Zhou+2022), single-visit sulfur work by Gressier and Banerjee, a high-resolution Cheverall hint, Cadieux timing work, Benneke in preparation and GO 10498 follow-up. Limit the contribution to the public three-visit comparison and calibrated tests. Note that Cadieux+2025's quoted 2459941.79320 BJD epoch falls outside jw01201-o311's 2459942.23073 to 2459942.37186 window and requires a +0.5 day adjustment to match epoch 212.00.
- Haney already extracted the near-IR data and reported the NRS1 defect. Meier Valdes+2025 and Connors+2025 published 15 um TOI-1468 b eclipses, and Brian Jordan's Skydex entry already tabulated a MIRI/LRS eclipse fit for planet b. The TOI-1468 c contribution is the joint extension to MIRI with transmission-spectrum overlap correction and opacity-based analysis. Holmberg established chromatic ramps and Binet discussed MIRI availability. No DMS, DMDS or methane identification follows.
- Pass already analysed TOI-700 d photometry and broad bins, and Skydex `lp-890-9-c-jwst-prism` reported pipeline white-light photometry. Limit any new spectrum claim to this target. TRAPPIST-1 e and f already have relevant spectra from Espinoza, Glidden and Lim. PLATON II predates the opacity warnings. The added value here lies in quantifying band integrals and how a methane repair changes a particular inferred exclusion.
