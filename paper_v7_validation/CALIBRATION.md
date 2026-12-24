# Why repeat photometry changes between fields

**The strongest reproducible term is spatial variation in encircled energy.** The diameter-8 aperture loses a larger fraction of starlight toward the lower right of the detector. A single aperture correction per frame cannot remove this. A second, weaker large-aperture response remains. It is measurable but its optical origin is unresolved. There is no evidence that a single gain change, pixel-area term or global transparency adjustment accounts for the offset.

[Response maps](figures/response.pdf) · [Growth and seams](figures/growth.pdf) · [Pair metrics](tables/repeat.csv) · [Interventions](tables/interventions.csv)

![Independent maps in common millimagnitude units](figures/response.png)

## What repeats actually show

A positive difference means that the earlier measurement is fainter. Match identities once per comparison class within the [parent selection](../paper_v6_validation/tables/model.md). For 13 ≤ Wref ≤ 17.5, take the median signed difference across at least eight stars per pair, then the median and 90th percentile of absolute pair shifts. The global fix below is the same for every row.

| What changes | Pairs | Native median / p90 | Corrected median / p90 | Native / corrected star width |
|---|---:|---:|---:|---:|
| Neither | 2,181 | .0087 / .0318 | .0087 / .0318 | .0480 / .0479 |
| Night | 1,707 | .0131 / .0455 | .0124 / .0439 | .0635 / .0629 |
| Field | 1,405 | .0578 / .1320 | .0261 / .0726 | .0967 / .0594 |
| Both | 1,020 | .0607 / .1422 | .0264 / .0796 | .1079 / .0703 |

These benchmark rows include training stars. On 24,483 independent same-night cross-field stars, 474 pairs reach eight stars. The common shift falls from .0462 (95% crossed night/field interval .0330–.0651) to .0222 (.0153–.0350) mag. The signed median changes from −.0210 to −.0043 and the central width from .0974 to .0591. With the revised errors the normalized width is 1.012 with 1.57% beyond 3σ. Same-field same-night width is 1.000, but same-field across nights reaches 1.199. [Normalized checks](tables/validation.csv) therefore favor retaining nightly nuisance terms. Conditional [single-exposure scatter](tables/singles.csv) at 14.25, 16.25 and 18.25 mag goes from .0120, .0252 and .0897 to .0119, .0251 and .0897 mag. There is no appreciable loss of within-field precision.

On independent stars, withheld nights give .0632 → .0264 (197 pairs), withheld fields .0452 → .0346 (19), and September onward .0306 → .0250 (only six qualifying pairs). These overlap and should not be added. The solar-color proxy BP−RP 0.85–1.10 gives .0458 → .0209. With both errors below .04 mag and the Gaia variability proxy <.025 the shift falls from .0462 to .0211. A first endpoint within 3,000 pixels of center gives .0400 → .0191. The [signed quartiles](tables/trends.csv) in Δy are +.0591, −.0041, −.0614 and −.0781 before, −.0032, −.0024, −.0095 and +.0005 after. In Δx they are −.0694, −.0357, −.0116 and +.0339 before, −.0093, −.0136, +.0004 and +.0086 after.

## Timing, sample selection and local remedies

The old first/last rule drops A–B–A when a star returns to the initial field. [All 293 visits](tables/returns.csv) for 36 deliberately overlap-rich nights show 8,722 missed star-nights among 34,340 held-out multi-field star-nights before deduplication across nights. This is conditional on those sequences. Reversing the field order reverses the sign (correlation −.912). Linear interpolation of bracketing A frames to B leaves .0634 mag, versus .0630 for nearest cross-field visits. The half difference of split-star medians is typically .0028 mag. The effect is too large for finite comparison counts or a smooth transparency drift alone.

In [34 matched controls](tables/controls.csv), the same stars and one shared exposure give common shifts of .0083 within a field and .0550 across fields. The median mismatch in separation is 5.0 min, altitude 1.09°, seeing .12 arcsec and log sky .031. Cross-field residuals fall to .0268 with the map and .0093 locally. These controls constrain the combined scale of transparency, sampling and measurement error. They cannot partition pure atmospheric variance. Crowding, Moon separation, FWHM, time, color, brightness and air mass are stratified in [conditions](tables/conditions.csv), [strata](tables/strata.csv) and [trends](tables/trends.csv). The color cut admits only the redder part of a solar-color sample.

On 32 nearest-in-time pairs, 14,043 distinct common test stars with every aperture and local support give the following contrasts. Pair medians cannot be added algebraically. The identity ΔW8 = ΔW18 + Δ(W8 − W18) is tested **per star** before aggregation.

| Measurement or intervention | Median absolute shift (mag) |
|---|---:|
| Diameter 6, 8, 10, 18, 30 pixels | .1126, .0626, .0424, .0211, .0198 |
| Scalar independent zero point alone | .0639 |
| Remove the local small-aperture term alone | .0227 |
| Remove the local large-aperture term alone | .0494 |
| Remove both, from nearby training stars | .0085 |
| Fixed stellar map | .0269 |
| Predicted differential pixel-area term | .0003 |

The local estimator subtracts the separately measured median growth and W18−Wref from at most 32 training neighbors within 1,850 pixels, requiring eight. The local difference width is .0338, comparable in scale to the independently reproduced v6 benchmark of .0736 → .0368 for 13,021 stars using at least six other stars per pair. These samples differ. Local correction requires measured comparison stars on the same image. It cannot be extrapolated to a future exposure. Extreme raw pairs retain .0944 mag with the global map. Do not quote the central result as a worst-case bound.

![Aperture and boundary diagnostics](figures/growth.png)

## From readouts to calibrated counts

The [historical trace](../paper_v6_validation/sources.md), [white-light recipe](../paper_revision_20261115/inputs/white_light_calibration_coefficients.json) and the station backup smtpipeline_20261130 supply the configuration. SHA-256 prefixes for ccd9k.py, image.py, calib_flux.py, photometry/phot.py, config1.sex and default.conv are 23ef8a2279bc5ce, 94c0e8cb5816b87, d1c728ccbc962aa, 955d3060de929a4, 4a63ac6544582fe and 35e1ce03758b1fe, respectively. This later backup is a reconstruction aid. Actual archived L1 and L2 measurements decide closure. No per-exposure executable manifest establishes the exact deployment date of each revision. The subsequent migration and current camera processing are excluded.

The 9,216 × 9,232 mosaic has two banks of eight 1,152 × 4,616 channels. The raw 1,250 × 4,700 sections lose 27 prescan, 71 overscan and 84 parallel pixels. Overscan sides reverse after channel four in each bank. The bottom bank drops its final 84 rows, the top its initial 84. The historical trim places the sections without an added science-image flip. Use continuous FITS coordinates, boundaries at 1152k+0.5 and 4616.5. The old floor(x/1152) and y>4616 affect 17 of 24,483 same-night cross-field labels and do not enter the smooth fit. No binning or image resampling is used in the count replay.

[Raw replay](rawcheck.py) used six earlier/later pairs spanning positive, negative and near-zero shifts on both sides of September. The overscan-subtracted counts minus master bias divided by master flat recover the L1 grid with p95 below .001 ADU in 190 of 192 channel images. **An exception is channel 2 on October 10** in exposures 46739 and 46744. The master bias median there is ~465 ADU, flat median .634 and 22.47% of flat pixels are below .01. Roughly 99% of the channel is flagged. Restricting to unflagged pixels restores p95 below .0002 ADU in both. No period points occupy that channel that night. The [exception](tables/anomaly.csv) requires masking, not a gain correction. [Flat changes](tables/flat_test.csv) on five other dates have .0009–.0033 mag spatial width against the median master, much smaller than growth variations. Stable illumination errors remain possible. Dark current and nonlinearity cannot be isolated without darks and a calibrated exposure ladder. Gain enters variance in electrons per ADU, not a second rescaling of calibrated counts. The original variance includes source, read noise, sky and relative flat terms. Archived MAP_WEIGHT planes were unavailable.

Gaia EDR3 astrometry propagated from J2016 to observation epoch. Historical white-light matching used catalog RA/Dec, a 1 arcsec tolerance, and x = BP−RP−0.340674898. Wref = G + 0.1136777774 − 0.03971196x³ + 0.19464851x² − 0.11042587x − 0.03542586. The cuts were 0.5 < x < 2.5, shifted G between 12 and 19, observation counts above 3/1/1 and footprint bounds. Below 20 stars the loaded list was used. Bright matches below 15 were preferred, relaxed to 18 below 50, with 2.5σ clipping and the 18-pixel reference. The cubic training set remains unknown. The independent [anchor reconstruction](anchors.py) propagates sky positions to each epoch, matches within .8 arcsec, rejects duplicates, ambiguous neighbors, flagged and crowded detections and large centroid or proper-motion discrepancies, then checks projected footprints. Held-frame median p90 separation is .161 arcsec. Membership in historical zero-point fits cannot be certified. The new split zero points are independent experiments on the archived measurements.

For radius 4, W8 = CCDZP + APER08 − 2.5 log₁₀ F8 in raw ADU, with APER08 = median(m18 − m8). For stored Flux_Aper4, use 22.5 − 2.5 log₁₀ Flux and σW = 1.085736 σF/F. No extra exposure division or aperture term is warranted. Held-frame p95 closure is within .000003 mag, median error ratio unity. [Independent subpixel summation](tables/replay.csv) on 108,131 stamps, 53,504 stars and 690 images gives median discrepancies of .0017, .0022, .0022, .0038 and .0098 mag for diameters 6 through 30. The reconstructed raw growth is .1421 vs .1414 mag after undoing the catalog terms once. A separate empirical PSF anchored at 18 pixels differs from the large-aperture sum by .0015 mag. Stamp annuli and centroids differ from original LOCAL extraction.

## A reversible transfer test

Use only first-year unfiltered images with the same geometry. [Training](model.py) hashes Gaia IDs independently of brightness. Folds 0–1 fit the stars, 2 estimates period noise and 3–4 test. A per-image clipped cubic includes an intercept and color. The fixed model takes coefficient-wise medians on 200 full-rank images before September, excluding nights or field numbers divisible by five. The spatial term vanishes at the detector center. [Held maps](tables/detector.csv) cover all 256 cells, 461 distinct test images and 294,381 distinct stars. Median rank correlation between growth and local stellar FWHM is .695. The residual map spans −.0565 to +.0202 mag after correction. The median map uncertainty from resampling nights is .0026 mag, p95 .0045. This is uncertainty of the mean, far below the actual variation with conditions.

A WCS finite-difference area Jacobian predicts +2.5 log₁₀(area/1.334 arcsec²) for integrated stellar magnitudes after sky-flat division. Subtracting this alone leaves .0461 mag on the blind .0462 benchmark. Adding readout steps to the cubic gives .0225 versus .0222 without steps. Narrow [seam strips](tables/seams.csv) show millimagnitude-scale variations near the bank boundary. Small-aperture loss and a residual large-aperture term explain the transferable part better. A direct claim about focus, vignetting or amplifier electronics would exceed this test. At eight shared stars, the same-night cross-field exposure graph has 651 components among 1,943 nodes. Each component has a free offset and a pure translation can exchange a linear gradient with field and stellar means. The Gaia recipe and center convention anchor the fitted surface. The [graph](tables/components.csv) alone does not determine absolute illumination.

For a clean copy with x_win_px, y_win_px, flux_aper4, fluxerr_aper4, flag and optional flag_iso, flag_iso_num, run

~~~bash
python apply_map.py private/input.csv private/corrected-copy.csv
~~~

[apply_map.py](apply_map.py) retains every input column and refuses overwrites and repeated application. Use x ∈ [25,9191], y ∈ [25,9207] and pre-screen bad channels and suspect blends. Outside the bounds or with flags it returns missing corrected flux. Add C = −surface to W8, multiply flux by 10^(−0.4C), and reverse with the reciprocal. Independent magnitude variance is (1.00645 σformal)² + .013239². Add a common .027008² mag² within a field-night covariance block. Do not add the previous field variance or map uncertainty a second time. Preserve the native value for unsupported measurements. [Regression tests](protocol.py) check the signs and inverse.

This is a catalog-level intervention. It can be applied in one streaming pass to usable L2 rows. Both 855-object reruns required about 17 s together on the 20-CPU allocation after extraction. The full 53,398 L2 cost is dominated by reading compressed files. At the observed mixed L1/L2 rate a full image replay would take roughly 40 h. A new background, PSF or mask needs L1. Suspect master calibration needs raw data. For future observations, retest growth against independent stars before adopting any fixed map. A useful small experiment is two fields in A–B–A order at two focus states, a half-channel x dither, a bank-crossing y dither and repeat flats at two signal levels with bias frames. Hold exposure time and air mass similar. A changing growth pattern at fixed large-aperture response favors PSF loss. A persistent large-aperture discontinuity scaling with signal would justify an electronics test.
