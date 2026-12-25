# Pointing and image profiles in the first-year unidentified sample

[**Annual ABC results and proposed §5.4 text**](RESULTS.md) · [Counts](abc_counts.csv) · [Nightly results](nightly.csv) · [Overlap](overlap_audit.csv) · [Coverage](coverage.csv) · [Vote details](reasons.csv)

[Exposure accounting](population.csv) · [Parent and geometry by night](screening_input.csv) · [Private data dictionary](LEDGER.md) · [Input checksums](INPUTS.sha256)

**The denominator is 9,897 unidentified candidates on 168 nights.** The two profile tests are tallied only on the 2,897 candidates with measurable reverse displacement. These tracks have 8,725 member measurements, 8,703 unique detections and 4,877 distinct exposures. The larger graph below documents selection and checks for double counting. No known-object path enters A, B or C.

The counting unit is a maximal historical path on at least three distinct survey exposures. One edge connects two pairs. A long path contributes once. Branches sharing detections remain separate. The survey spans 2025-11-15 04:00 to 2026-11-15 04:00 UTC, excluding the upper end. The exposure ledger and all join keys retain the original directory date as well as the physical night.

## Geometry before the profile comparison

| Scope | Unique links | Reverse | Measurable without reversal | Unevaluable | Of reverse, meet the stronger condition |
|---|---:|---:|---:|---:|---:|
| All eligible | 129,041 | 4,572 | 119,655 | 4,814 | 44 |
| Unidentified before screening | 9,897 | 2,897 | 6,615 | 385 | 44 |

These are overlapping scopes. A positive displacement test is not a confirmed reflection. The 4,814 unavailable results comprise 4,442 with less than 5 px of displacement, 264 failing coordinate closure and 108 crossing field names. The nested breakdown is 185, 195 and 5. All 22 earlier strong examples are among the 44. Only 44 of the 2,897 meet the additional requirements for automatic pointing rejection. No prior decision was used to select the input.

The 2026 September 2 reference track, linkage 731, has five additional epochs, correlation −0.98483 and held-out rms of 1.210″ for pointing versus 8.756″ for linear motion. The three catalog votes were normal. One PSF vote was adverse. Both link decisions passed.

## Provenance

| Input | Git revision |
|---|---|
| [Annual release and archives](../paper_v9_gaia/REPRODUCE.md) | `fa9dbd1968d65a76ab026886d9e148ff460a0242` |
| [Frozen search](../paper_revision_20261115/frozen_methods/), nightly launcher and summary writer | `d2f0057bd4cdd4c7a3c6c2431f6449a72c327284` |
| [Image tests](https://github.com/xiaoyunao/SHARP/blob/7384e1a1/heliolincrr/unknown_morphology.py), [geometry](https://github.com/xiaoyunao/SHARP/blob/7384e1a1/heliolincrr/pointing_check.py) and [method](https://github.com/xiaoyunao/SHARP/blob/7384e1a1/targeted_observing/docs/POINTING_METHOD.md) | `7384e1a1e6be026943d5169a5caff9ecd8e39076` |
| Integration cross-check, unchanged decision functions | `e5e01cc40480888cd51b7a774be17e161b60c5ce` |

The numerical reference is the frozen source together with each night's actual masked catalogs, tracklets, graph and fit archive. The archive does not supply a Git ID per exposure. A separate 1″ precision sample is never used. The original 1.5″ Gaia removal acts on individual sources before pairing. The 1.5″ predicted-asteroid mask is a separate later test on the path.

## Reconstruction and denominators

* All 53,398 requested 30 s unfiltered exposures on 168 nights reconcile to source keys and midpoints. The historical masks included 53,227 of these exposures. The other 171 were rejected by the logged residual-count gate. They supply no detections. We used the archived masks unaltered. Supplementary detections are limited to eligible same-field exposures on the same physical night.
* We checked all 1,661,086 constituent pairs and rebuilt all 186,798 shared-endpoint edges and maximal chains. Frames join the first group whose fixed first center lies strictly within 0.5°. Source removal uses 2″ and a minimum repeat count of two after the edge filter. Consecutive pairs use the inclusive 3–63 arcsec/h window and |Δmag| ≤ 1. Successive speeds and directions agree within 5 arcsec/h and 10°. All pair indices matched frame order in the historical groups.
* 166 archive nights contributed 131,873 native paths. The primary and migration copies lacked the two other graphs. We reran only numerical steps in scratch. The 105 frames filed under 20260414 belong to 20260413 and give 48 paths. On 20260605 only two survey exposures were available, in distinct fields, yielding zero paths. On intact 20260404, 74 masks with 29,628 rows, 729 pairs, 123 edges, 117 paths and orbit decisions agree. Membership is exact and graph floats agree within 10⁻¹².
* Of 131,921 paths, 1,304 were wholly outside the survey selection and 1,576 depended on a mixture of eligible and ineligible frames. All 2,880 were set aside intact, including 623 candidate-stage paths. We did not create new tracks by clipping or reconnecting their eligible portions. No duplicated sequence or proper contiguous subpath remained. There are 129,041 eligible paths, 1,461 of them sharing at least one of 825 reused detections. The full graph covers 436,772 distinct detections and 41,370 frames. Of these paths, 118,680 touch a predicted asteroid at one or more detections. All members match predictions in 117,678 of those paths, though the matches need not refer to the same identity.
* Before the pointing test the 9,897 unidentified paths comprise 30,157 member visits to 29,509 distinct detections on **12,697 frames**. A total of 9,631 paths contain just three points. Of the 12,697 frames, 12,178 also contribute to a known-matched path. Counting frames by adding subtotals would overcount this overlap.
* The unidentified sample follows the historical summary writer. It requires a successful archived orbit fit and zero detected members matching the contemporaneous asteroid mask. The separate orbit-quality bit agrees for all successful eligible fits. There were 464 unsuccessful eligible fits. A fresh join to the preserved 1.5″ files corroborates every candidate decision. The April replay uses the surviving mask from that directory. This is an archive-relative definition. It cannot establish that an object was unknown to every catalog.
* The nightly summary was produced before any count cap, assignment, additional image filtering or human review. All 8,032 annual candidate-state rows on survey exposures match the 9,897 nested paths by night, original linkage ID and member keys. Four nights supply the additional 1,865 paths, with 82, 926, 532 and 325 respectively on 20251226, 20260528, 20260611 and 20260829. Each had over 200 entries before the annual mask. Earlier restricted lists are used only to check overlap. No classification is reopened.
* The pre-screen candidate median is 41 per night, with 12 zero nights, 26 nights above 100, empirical 90th and 95th percentiles of 113.2 and 145.45 (linear interpolation), and maximum 926. The distribution includes the two reconstructions. There is no total row. These are pre-screen candidates.
* [The independent known-object controls](../paper_v9_gaia/AUDIT.md) stay separate. Overlapping triples in that experiment do not enter the comparison as extra links.

## Decision rules

For each path the same-field search uses the middle detection, |Δmag| < 0.9 and one unflagged detection per extra frame. A 45 px radius wins only if it gives more distinct frames than 55 px. The tangent-plane and 2″ closure tests precede the 5 px displacement requirement. The full-precision test requires correlation ≤ −0.92 and rms of the summed centered vectors ≤ max(0.28 times the stellar rms, ε). ε is 2.5 px, raised to 4 px with at least five extra detections and correlation below −0.96. Both levels of geometric positive count toward R. The stricter decision additionally requires a five-minute span, five supplementary points, full ranks, both pointing residuals ≤ 2.5″, and linear residuals exceeding twice the corresponding pointing residuals and, on training data, 4″.

For the reverse subset both profile tests use only original detections, even following another adverse result. The catalog vote uses at least 20 stars, FWHM ratio > 1.5 and stellarity < 0.1. A flagged detection yields an adverse catalog vote but no usable PSF measurement. Invalid shapes and missing comparisons give unknown votes. Calibrated L1 data provide 51 × 51 stamps. Twenty training stars define the PSF, with at least three successful independent widths of median 0.85–1.15. Width > 1.3 and Δχ² ≥ 9 are both required. Each test separately needs ceil(2n/3) adverse votes to reject. If assigning all unavailable votes adversely could still reach that count, an undecided test remains open. Otherwise it passes. This preserves the pinned vote function. The early serial any-flag stop is recorded separately and never suppresses a second measurement. Either conclusive rejection suffices, while a pass requires two conclusive passes.

The optimized wrapper shares the same exposure table, decompresses gzip in memory and evaluates the cubic interpolation only at pixels used by the objective. Two end-to-end checks spanning both years matched the reference on 17 detections, including continuous outputs to 10⁻¹⁰ tolerance. A second reader for standard unscaled float32 science images decompresses through the last requested row and retains all earlier rows. Identical aperture stamps feed the same estimator. Eight frames with 42 detections agreed with the native function. Other image formats retain the original reader. See [reproduction commands](RUN.md).
