# Periods after independent stellar calibration

**(92554) has a repeatable 3.5254 h brightness signal, with spin multiplicity unresolved. (197072) favors 8.4955 h over 1.049 h after independent calibration. Its aperture and support dependence warrant a provisional designation.** Neither is established here as a first published rotation period.

[Seven light curves](figures/seven.pdf) · [Original fits](tables/native.csv) · [Corrected fits](tables/rerun.csv) · [Per-epoch flags and corrections](tables/quality.csv) · [Omitted nights](tables/rerun_omit.csv) · [Reference log](tables/references.csv)

## Sample and estimator

The [annual period search](../paper_revision_20261115/period_analysis/annual_20261218/) and [v6 trials](../paper_v6_validation/trials.py) fix eligibility. The sample requires at least 40 points after the historic per-night selection. No new Gaia veto was applied. The parent matched rows, file stems, asteroid identities, L2 object IDs, FITS centroids and UTC midpoints are checked in [prep](prep.py) and [collect](collect.py). All 52,271 object/exposure rows are unique. Fold the saved emission times, retaining the original light-time convention and physical night labels. The 456 measurements for the seven include every originally selected epoch. [Field-night rows](tables/field_night.csv) reproduce all 11 cross-field groups. No step assumes equal asteroid brightness in different exposures.

[period.py](period.py) profiles two Fourier harmonics and free nightly means, using the pinned 0.2–24 cycles/day grid with eight samples per 1/T and local refinement. A uses the historic weights including the 0.03 mag floor. B replaces only the independent variance with (1.018954 σformal)² + .013533² + .008898². C adds .056452² within field-night blocks. D1/D2 instead fit free field-night means with A/B weights. Physical nights remain the resampling units. E adds the frozen spatial correction under A weights. F uses the same corrected data with [star-only residual covariance](tables/noise.csv), without the old field variance. For E/F the same additive W8 shift is applied to the adjacent-aperture shape checks. [Separate full searches](tables/diagnostic.csv) also use the original diameter 6 and 10 measurements with their own errors, independent PSFs with and without a fitted constant, and local stellar corrections substituting the global map where unsupported. These additional series use a 0.03 mag floor. CV columns inherited from v6 store standardized quantities under whitening.

Acceptance requires an interior peak, largest phase gap <.2, amplitude >3 residual rms, adjacent coefficient discrepancy ≤.2, local predictive error ≤.6 times null with ≥90% night coverage, null BIC improvement >25 and runner-up gap ≥10. Full-grid omission recovery requires ≥90% within .25/T of f, 2f or f/2. The half-period and daily competitors must each cost >10 BIC units. Early rejects have missing downstream tests in the population run. All seven have full tests. Direct whitened least squares was compared with the accelerated profiles at candidate and omission frequencies. Compare gaps only within an estimator. Sigma is local from the joint frequency/coefficients Jacobian, inflated when reduced chi-square exceeds one. The profiled unknown-scale contrast N log(χ²alt/χ²best) is reported separately. The four-harmonic search near twice the period is independently optimized. Its BIC penalty includes four extra coefficients. The alternating-cycle test flips whole-night residual signs around an even-only fit at fixed half frequency, exactly up to 14 nights. It does not account for the peak search.

## Population comparison

[Identity transitions](tables/transitions.csv) · [Support cuts](tables/cohort.csv) · [Baseline replay](tables/reproduced.csv) · [Peak alternatives](tables/rerun_peaks.csv)

| Fixed sample of 855 | Selected | Reference within 1% of P or 2P | Daily alias | Other disagreement | No adopted reference |
|---|---:|---:|---:|---:|---:|
| A | 86 | 79 | 2 | 0 | 5 |
| C | 109 | 100 | 3 | 0 | 6 |
| E | 89 | 82 | 2 | 0 | 5 |
| F | 117 | 106 | 3 | 2 | 6 |

A and C exactly reproduce prior selection identities. A and F share 82 objects, all within .3/T of the same peak. F retains all 26 C additions and none of the three C losses (9035, 37033, 104179). It also loses 1758. Among F selections, 1822 changes harmonic relative to A, 3543 and 197072 move to other frequency families. The three daily cases are 1514, 1557 and 5483. The other two reference disagreements are 3543 and 4607. F matches 13 directly and 93 at twice the measured period. This is an agreement convention, not an automatic spin assignment.

All points lie in the geometric map. A **stricter transfer check** requires every sampled night/readout combination along a track to have median comparison-star count ≥8 and relative support ≥10% of the frame median. It flags 2,965 measurements affecting 377 objects. Only 478 tracks have support throughout. A/C/E/F select 41/52/42/55 there with 37/48/39/50 reference matches. These conditional results and the full sensitivity run should remain separate. The complete F count is not a count of reliable new periods.

## (92554) 2000 OK38

[Competing folds and omission plots](figures/92554.pdf) · [Scale sensitivity](tables/scaled.csv) · [Photometric alternatives](tables/diagnostic_peaks.csv)

44 measurements, 10 nights, three fields and 23.023 days. Each night used one field. A gives 3.525453 h versus 7.049156 h with ΔBIC 9.026. The runner-up gate alone fails. B and C give 3.525406 h with 15.833. D1 matches A and D2 matches B. A field-constant shift lies in the free nightly intercept here. Point weights drive the selection change. Reducing A sigmas by 10% raises the gap to 11.14. Increasing B sigmas by 30% lowers it to 9.37. E gives 8.78. F still passes at 1.3 times its assumed errors (10.29).

F gives **3.525400 ± .000669 h**, amplitude .430 mag, phase gap .0756, next peak 7.049073 h, gap 17.39 and unknown-scale gap 11.22. The adjacent discrepancy is .061 and predictive error ratio .284. Nine of ten omitted-night searches retain the family, exactly the threshold. Omitting October 18 gives the 4.133114 h daily alias. Independent PSF fitting gives 3.52497 h, gap 19.22. Both neighboring apertures recover the short peak but their gaps are 9.53 and 4.67. The four-harmonic 7.050857 h candidate improves BIC by 6.95 under F, but the night-sign test gives p=.100, and E penalizes the double by 6.11. The second harmonic of the long seed is almost coincident with the short peak (projected overlap .999 under A). The data establish the repetition time more convincingly than alternating maxima.

**Decision:** retain the measured brightness period with a weight-sensitivity flag. Do not publish either 3.525 or 7.051 h as unique spin. Three separated sessions of at least 7.5–8 h with ≤5 min cadence, offset in local start time by about two hours where visibility permits, would compare successive extrema and break daily sampling symmetry.

## (197072) 2003 UJ167

[Competing folds and omission plots](figures/197072.pdf) · [Night and field tests](tables/subsets.csv) · [Window](tables/window.csv.gz) · [Wide scan](tables/wide.csv) · [Support sensitivity](tables/exclusions.csv)

73 measurements, 14 nights, six fields and 53.886 days. Positive short-minus-long favors the long solution. The next peak need not belong to the other family.

| Model | Best h | Runner-up h | Gap | Short minus long |
|---|---:|---:|---:|---:|
| A | 1.049060 | 1.072557 | 5.70 | −40.89 |
| B | 1.049058 | 1.072555 | 8.47 | −77.04 |
| D1 | 8.495607 | 4.247733 | 14.54 | +55.24 |
| D2 | 8.495625 | 4.248055 | 24.68 | +91.51 |
| C | 8.495760 | 4.248127 | 24.40 | +81.34 |
| E | 8.495645 | 4.247791 | 12.66 | +60.88 |
| F | 8.495531 | 4.248074 | 27.30 | +116.39 |

D has 18 intercepts, no singleton groups and rank 23 including frequency, versus 14 intercepts and rank 19. Four between-field levels no longer constrain long waves. E changes the answer even with A weights. On October 13 the map adds −.098 and +.024 mag to fields 1341 and 1474. On October 15 it adds −.0875 and +.0110. Nearby stars in 1341 are sparse. The 27 points from September 9, October 13, October 15 and November 1 prefer short by 79.84 under A, but favor long by 40.85 under F. The other 46 points favor long by 40.02 under A and 74.87 under F. October 21 alone supplies 12 points spanning 5.20 h in one field, with a fixed-frequency advantage of 23.25 under A and 44.06 under F for long. September 9 alone has four points and cannot discriminate. Field 1340 favors long by 54.60, field 1341 alone favors short by 6.29. Individual short sequences with insufficient rank remain in the table.

The frequency difference is 20.0527 cycles/day, near 20 sidereal cycles/day (20.0548). The raw sampling modulus at the difference is .026 and the long-to-short projected complex sinusoid overlap is .064 under F and .066 under D1. At 20 solar cycles/day the raw modulus is .009. The characteristic exposure-spacing frequency is 47.67 cycles/day. Coincidence with sidereal spacing alone is weak evidence. Strong daily sidelobes and field-correlated levels matter. Widening to .1–48 cycles/day preserves the A and F winners. The [H,G diagnostic](tables/HG.csv) uses saved light-times divided by 499.0048 s/au, predicted directions, the geocentric Sun vector and the distance triangle to estimate heliocentric range and phase. Subtracting 5 log₁₀(rΔ) and the standard H,G phase term with G=0, .15 or .4, then fitting one intercept, preserves the favored family for both new targets. W phase coefficients and aspect evolution are unknown.

F gives **8.495531 ± .003037 h**, amplitude .243 mag, gap in phase .0401, scaled peak contrast 26.72, neighboring aperture discrepancy .105, CV ratio .482 and 14/14 omissions. The four-harmonic 16.9915 h solution costs 12.64 BIC and the fixed-frequency sign test gives p=.063. The diameter-6 series still favors 1.04906 h with a failed shape check, whereas diameter 10, PSF, fixed-sky PSF and local series give 8.49953, 8.49852, 8.49799 and 8.49516 h. PSF gap is only 5.89. Keeping only well-populated channels per frame gives 60 points, 8.4953 h and gap 7.74 to 13.175 h. Requiring clean stamps gives 69 points and gap 29.42. Excluding the four unsupported local corrections gives 8.4955 h and gap 27.92.

**Decision:** prefer the ~8.496 h brightness family provisionally. The 4.248 h harmonic and 16.992 h spin alternative should be explicit. The short family is disfavored after correction, but a unique spin is not established. Acquire three or four 8–10 h sessions, with a single field per night, cadence 3–5 min and local-time starts shifted by 1.5–3 h over a week. Compare alternating cycles across at least 17 h of phase-connected coverage. No scheduling action was taken.

## Other five objects and images

[Paired profiles](figures/seven.png) · [Independent series](tables/diagnostic.csv) · [Omissions](tables/diagnostic_omit.csv) · [Historic PSF comparison](../paper_v6_validation/tables/sensitivity.csv)

| Object | F brightness h | Four-harmonic double h | Assessment |
|---|---:|---:|---|
| 80605 | 2.507258 ± .000159 | 5.014429 | Stable brightness cycle, 10/10 omissions and PSF agreement. |
| 104179 | 3.047112 ± .000255 | 6.094930 | Withhold. The 6.98349 h competitor is within 9.82 BIC. |
| 159781 | 4.748145 ± .001655 | 9.497929 | Preferred brightness family, with PSF sensitivity and a 5.921 h alternative. |
| 190434 | 2.552470 ± .000124 | 5.104956 | Strong brightness repetition, 14/14 omissions. Keep 2.857 h as an alias. |
| 194592 | 2.850964 ± .000241 | 5.701644 | Stable family, but the clean-stamp subset has a gap of only 8.93. |

For 104179, 24/3.0471 ≈ 2 × 24/6.9835 + 1. The two September nights contain 25 of 52 points. Removing September 3 switches F to 6.9845 h. Removing September 2 leaves 3.0470 h. In the historic 10-pixel analysis the asymmetry contrast changes from 14.93 to 4.30 on removing September 2. The current diameter-10 search itself prefers 6.9830 h by only 1.09. These are distinct effects.

For 159781, the historical PSF-on-aperture scale reduces the gap from 16.70 to 2.90. A fresh 18-pixel normalization on 55 neighboring stars per image gives median zero-point shift −.0017 mag. A free local constant gives a gap of 9.11 to 7.905 h. Fixing sky instead raises the gap to 21.41. Dropping October 29 flips the independent free-sky PSF to 7.903 h but leaves F at 4.7465 h. The same PSF errors are used for the sky perturbation. This implicates sensitivity to background and how PSFs are measured. It does not isolate a unique flaw in the older fit.

The 456 private 37-pixel stamps were reviewed in chronological montages. The three marked core pixels belong to 194592. Neighbors and residual outliers remain possible, especially near 190434 exposure 41592 and 197072 exposures 51135 (nearest neighbor), 47946 (PSF mismatch) and 50721 (bright star near stamp edge). No points were silently clipped. [Quality](tables/quality.csv) includes distance to another catalog source, fitted residual noise, support, correction errors and covariance group. These are screening diagnostics, not a complete artifact classification.

## Injection and literature checks

[Confusion with rejection](tables/confusion.csv) · [Amplitude and phase](tables/signals.csv) · [Code](inject.py)

At each target's exact times, 300 phases per short, long, harmonic and zero hypothesis were evaluated under A, C, F and a no-map-step control. The 9,600 estimator runs share 2,400 underlying draws. Rotate best-fitting two-harmonic templates at the fixed seeds, match the favored amplitude, add the negative of the stellar correction to simulate native levels and independent plus shared residual draws from the stellar model. Preserve measured adjacent-aperture differences with paired random signs. The harmonic control uses half the short period for 92554 and half the long period for 197072. The alternative shapes and residuals are conditional simulations. They do not give posterior probabilities.

* For 92554, F finds the injected short peak 300/300 times and accepts it 284/300 (95% Wilson 91.5–96.7%, first half 95.3%). The distinct long template wins 292/300 and passes 128/300. This cannot distinguish a perfectly symmetric double wave. Median recovered short amplitude ratio is 1.002 and absolute phase shift .0035 cycles.
* For 197072, a long signal under A with the field pattern gives four short winners (1.33%, interval .52–3.38%) and none pass. Without that deterministic step zero select that short peak. The converse short-to-long switch is zero under A and F. With F, 292/300 long injections recover the long peak, yet only 29/300 pass all gates (6.8–13.5%, first half 10%). The short case passes 9/300. The long amplitude ratio is 1.023 and median phase error .019 cycles. A field step can produce confusion but rarely reproduces this exact short winner under the assumed noise. Zero signals produced no accepted cases. The limited trials cannot establish survey false-positive rates.

The [frozen census](tables/locked.csv), [current queries](tables/references.csv), [targeted TESS lookup](tables/targeted.csv), [LCDB check](tables/lcdb.csv) and [publication search](tables/literature.csv) were compared on 2026-12-24. [JPL 92554](https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=92554&phys-par=true&alt-des=true) confirms 2000 OK38 = 1991 DR1. [JPL 197072](https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=197072&phys-par=true&alt-des=true) confirms 2003 UJ167 = 2000 AY194. Neither response supplied rotation. The [LCDB](https://www.minorplanet.info/PHP/lcdb.php) current file reported 2023-10-01 and 39,966,552 bytes. A full live transfer failed. The frozen archive passed its original SHA-256, ZIP integrity and 197,632 bytes of live range comparisons. Summary, detail, ambiguity and spin-axis tables had zero matches.

No entry was found in [DAMIT](https://damit.cuni.cz/projects/damit/exports), the complete or partial [2026 inversion tables](https://zenodo.org/records/22812438), [Vavilov et al. 2025](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/693/A66) by number or the 1,623 high-confidence [ZTF–TESS entries](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/168/181). No target-specific period, amplitude, quality or conflict could be attributed to these tables. Public searches including ADS-indexed material by number, designation and aliases did not identify a measurement. [Standalone ZTF SNAPShot1](https://doi.org/10.3847/1538-3881/acac7f) was unavailable at the queried VizieR location. MP3C timed out for both. The older search listed 92554 as unlisted and had not checked 197072. Repeat those two lookups and a direct bibliographic search before asserting novelty.
