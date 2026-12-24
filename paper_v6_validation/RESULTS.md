# SHARP first-year evidence for the revision


## Can measurements from adjacent fields be combined?

**Allow for a step when an asteroid changes field.** All 53,398 standard L2 catalogs on 168 nights were processed with deterministic sky sampling. The median absolute common shift between exposures within one night is 0.0087 mag (95% interval 0.0074–0.0099) in one field and 0.0578 mag (0.0469–0.0694) across fields. Among 1,405 supported cross-field exposure pairs the 90th percentile reaches 0.132 mag. The overlap sample emphasizes detector edges. A global zero-point adjustment need not remove this local effect.

At stellar Wref = 14.25, 16.25 and 18.25, same-field single-measurement repeatabilities are 0.013, 0.025 and 0.090 mag. Near the faint end two detections condition the estimate. For 13,021 held-out overlap pairs the difference width drops from 0.074 to 0.037 mag after subtracting an independently estimated local shift. The 0.85–1.10 color slice still has 0.099 mag raw difference width. Prefer local comparison stars in overlaps and test the [correlated model and injection results](tables/model.md) before interpreting low-amplitude signals. An arbitrary nightly mean cannot absorb an intra-night step.
## What the cadence permits

**The loss of long periods is visible even before extrapolating beyond the reference sample.** The frozen selector recovers 86 periodic light curves from 855 searches. Of 81 with adopted periods, 9 agree directly, 70 after doubling and 2 have daily offsets. Agreement is 79/81 conditional on selection versus 79/542 among all searched with references. For reference periods ≤6, 6–12, 12–24 and >24 h the corresponding counts are 38/161, 34/174, 7/88 and 0/119. Even the last bin allows about 3.1% at the upper Wilson 95% endpoint. Selection depends on existing catalog coverage. Of 86 selected, 15 have a conflicting secondary reference, 60 have an LCDB U entry and 26 lack one. This is not a homogeneous set of high-quality external periods.

The immutable join of 52,271 measurements has zero duplicate asteroid/exposure pairs. Median longest single-field and all-field spans are 12.02 and 45.93 days. Exactly the same 99 pass the one-field sampling cuts when grouping by actual centers. Of 1,167 selected object-nights, 707 have >3 visits. For 558 one-field cases the sequence identifies 488 with a second cycle (1,625 excess points) and leaves 70 unassigned (103). The 149 multi-field cases contribute another 737 excess points. All used exposures were standard. These are counts in nights with a given geometry, not unique causes for individual visits. No special targeting is required to explain the observed sampling. For 81 objects at least one night extends beyond two hours. The five examples have 44/54 nights above three visits, 37 in one field and 177 excess points.

**New restricted searches** separate lost eligibility from failed period selection. Both field rankings yield ten selected searches. The columns below count objects, not identified spins.

| Inputs | Eligible | Lost to sampling | Eligible but rejected | Pass | Pass with all data on same eligible set | Original 86 still passing |
|---|---:|---:|---:|---:|---:|---:|
| All |855|0|769|86|86|86|
| Longest qualifying field |99|756|89|10|17|9|
| Most points in a field |99|756|89|10|17|9|
| First three per night |265|590|248|17|34|16|

**New injection experiment.** On 30 paired schedules at 0.40 mag full amplitude, symmetric signals yield 11, 9, 2 and 0 accepted matches across the four period bands. Asymmetric signals yield 20, 4, 2 and 0. The 24–60 h bin has a Wilson 95% upper endpoint of 11.4% for each shape. This supports a strong sampling and selection effect at fixed amplitude and noise. The exercise cannot establish the intrinsic slow-rotator fraction.

## Which periods can be reported?

**Keep the 86 as the frozen analysis.** The new error model selects 109 of 855, retaining 83 and adding 26. Of 103 selected objects with a locked reference, 11 match directly, 89 after doubling and three show daily aliases. Six lack a reference. Four of the five original unreferenced objects remain selected. For 104179 the equal-order gap is 9.85, below the unchanged cutoff of 10. The shift in membership is a sensitivity result. Neither the added objects nor the unreferenced objects should be claimed as new rotations on that basis.

The original median reduced χ² is 1.59. Replacing fixed-scale equal-order gaps by N ln(χ²next/χ²best) at unchanged peaks leaves 20 below 10, including 18 agreements. This checks sensitivity without reranking the peaks. The two reference mismatches (1514 and 1557) have residuals from daily aliases of 0.00205 and 0.00249 cycles/day against 10.424665 and 5.678996 h. Do not present them as revisions to the reference rotations.

**Retain the five as photometric periods. None establishes a unique spin or priority claim.** Block tests for differences between half cycles give p ≥0.15. Twice the brightness period is conditional on a double-peaked light curve. The errors are local and omit competing peaks.

| Asteroid | Brightness period ± local error (h) | Conditional 2P (h) | Interpretation |
|---|---:|---:|---|
|80605|2.50726 ± 0.00015|5.01452|Repeatable modulation. Similar halves leave the harmonic unresolved.|
|104179|3.04715 ± 0.00028|6.09430|6.984 h wins without Sep 3. Scaled gap 7.53. Separately, dropping Sep 2 changes large-aperture scaled short-minus-long BIC from +6.66 to −1.27.|
|159781|4.74818 ± 0.00186|9.49636|Keep the 5.922 h alternative. Its gap falls from 16.70 to 2.90 in PSF photometry. Native scaled gap 7.67.|
|190434|2.55248 ± 0.00015|5.10496|Prefer this modulation over the 2.857 h alternative. No compelling alternating minima.|
|194592|2.85096 ± 0.00024|5.70192|The close harmonic competitor does not establish unequal halves.|

## How deep are these exposures?

**Use 18.87 mag only as a conditional blank-aperture estimate.** One random 30 s frame per physical night (168 of 53,398 frames, 0.315%), weighted by the number of adopted exposures that night, yields W5 = 18.87 (95% night bootstrap 18.72–18.98), IQR 18.29–19.15, 16th–84th 18.05–19.24. Equal nights instead give 18.74, a 0.12 mag change before rounding. Missing within-night variation is unmeasured. The 53,230 unsampled frames have no assigned limit. Do not replace the abstract, Table 2 or §4.2 annual limit with this number. The earlier 20.35 model and W = 19.21 for low-S/N detected asteroids measure different quantities.

Median blank count 5,331 after rounding, 166 frames ≥1,000, minimum 201. Median channel IQR 0.084 mag. The limit decreases with sky level (rank correlation −0.76) and FWHM (−0.30). Median half-count/full width ratio 1.001, 16 versus 8 px exclusion ratio 0.994, upper/lower wing ratio 1.023. Source shot noise costs 0.006 mag. Gaussian additions give median S/N 5.00, median flux bias −2.1%. This is an internal check using the same blanks. Stellar closure is +0.011 mag and median m30−m18 is −0.027 mag. The 18-pixel reference misses measurable light. No extrapolation to infinite aperture. Original weight planes, exact native sky processing and independent injection validation remain outstanding.

## Does pointing identify reflections with ordinary stellar profiles?

**Nine of 15 fully evaluable pointing-selected tracks pass both profile tests.** All 22 survive the original 3–63″/h membership and standard-supplement checks. Among the 15, six fail width, five of those also fail PSF, and zero additional tracks fail PSF. Seven lack a definitive joint profile classification. In normal sequence six would stop at width, six lack a width decision, one lacks a subsequent PSF decision and nine reach pointing. This conditional fraction does not estimate completeness. The example plot selects the largest linear held-out error among the nine, not a typical case.

For Sep 2, Sep 30 and Oct 1, five supplements predict the original three positions with pointing/linear radial RMS 1.210/8.756, 1.449/14.649 and 1.405/16.123 arcsec, respectively. The three examples can stay.

The v6 checkpoint of 29,770 standard control windows and 13,593 with ≥5 extras and ≥5 px span (1,916 objects, 75 nights) allowed nonstandard supplements. Requiring standard extras leaves 13,592 (1,915 objects, 74 nights). Of 20,549 historically linked windows, 9,666 meet the extra, span and time criteria (1,616 objects, 2,597 object-nights, 68 nights). None triggered the reverse signature. This does not mean two full-rank fits ran in each case. Among 207 windows of 196 objects on eight deliberately dense control sequences, 195 width votes and 190 PSF votes are determinate. No width, PSF or combined rejection in 190 jointly evaluable windows. Seventeen are unresolved. No survey-wide profile loss estimate follows.

## Evidence map

All inputs are from [d7024a70](https://github.com/xiaoyunao/SHARP/tree/d7024a706508d4466f99493f7df7bd0d84dfc636) or its corresponding read-only station archives. The [measurement definitions](methods.md) and [source audit](sources.md) describe provenance and limitations. No science cuts were changed to recover the checkpoints.

| Question | Input and calculation | Tables | Review figures |
|---|---|---|---|
| What repeats? | L2, Gaia, [matching](gaia.py), [pairs](pair_stars.py), [widths](precision.py) | [precision](tables/precision.csv), [selection](tables/parent.csv), [shifts](tables/offsets.csv), [trends](tables/systematics.csv), [validation](tables/holdout.csv) | [5b](tables/figures/fig5b.png), [offsets](tables/figures/offsets.png) |
| How deep? | L1 IMG/FLG and L2 [apertures](depth.py) | [ledger](tables/ledger.csv.gz), [by image](tables/apertures.csv), [limits](tables/depth.csv), [checks](tables/checks.csv) | [depth](tables/figures/depth.png) |
| Why extra visits? | [Annual points](../paper_revision_20261115/period_analysis/annual_20261218), [join](sample.py), [plans](schedules.py) | [cohorts](tables/cohorts.csv), [nights](tables/visits.csv), [five](tables/five.csv) | — |
| Which signals? | [selector](trials.py), [covariance](gls.py), [injections](inject.py) | [selection](tables/selection.csv), [fits](tables/fits.csv.gz), [simulations](tables/response.csv) | [response](tables/figures/cadence.png) |
| How robust? | [v4 diagnostic inputs](../paper_v4_offline), [seven fits](seven.py) | [seven](tables/seven.csv), [blind omissions](tables/omissions.csv), [apertures and PSF](tables/sensitivity.csv) | — |
| What does pointing add? | [crosswalk](../paper_v4_offline/track_crosswalk.csv), archived edges, [tests](ghosts.py) | [votes](tables/profiles.csv), [intersection](tables/intersection.csv), [controls](tables/control.csv), [positions](tables/positions.csv) | [held-out predictions](tables/figures/reflection.png) |

[Vector versions and PNGs](tables/figures) are generated together. In the reflection example (30 October), the three measurements appear as crosses relative to the middle position. Only other exposures train the models.
