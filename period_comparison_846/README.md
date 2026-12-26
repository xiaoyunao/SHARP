# SHARP rotation comparison on the frozen Gaia-screened sample

[Scientific results](RESULTS.md) · [Diagnostic PDF](diagnostic.pdf) · [Inputs](input_hashes.sha256) · [Release checksums](SHA256SUMS)

## Reading the tables

- [model_results.csv](model_results.csv) contains 846 permanent numbers × three native models. Each selected exposure appears once per object and model. Each row summarizes a fit. The scientific counting unit is the asteroid.
- [five_targets.csv](five_targets.csv) contains 30 fits on two representations of the same 335 epochs. For each current fit, `A_` compares with A on the same series, `native_` with the same model on native data, and `draft_` with illustrated A. Shifts are current minus comparison, fractions divide by the comparison period, and `delta_T` is the absolute frequency difference times the full baseline. Peak labels check the same frequency, daily separation and factor of two in that order with tolerance 0.25/T. A flag can change without moving peaks.
- [paired_transitions.csv](paired_transitions.csv) has one native row per number. Changes are signed indicators relative to A. [recovery.csv](recovery.csv) counts each selection separately against the same population or reference bin. The adopted reference period defines the bin with upper edges included. The all row includes unadopted cases in the accepted count only. A match requires a fractional absolute difference ≤0.01 for P or 2P. All source fields are retained in model_results in the original priority order, starting with survey2026. MP3C is a coverage annotation. No network lookups were made.
- [candidates.csv](candidates.csv) excludes the native A selections and all five illustrated cases. It lists unadopted cases accepted in B or C or in a separate exploratory category. [field_checks.csv](field_checks.csv) covers new accepted or exploratory cases outside those two groups, including reference comparisons. It gives the share of centered fitted Fourier power between field means, maximum single-night share of that power, and span in weighted mean residuals across fields with at least three measurements. A warning marks either share ≥0.5 or a residual span ≥half the amplitude. These descriptive flags only affect candidate priority. There is no field fit or change to the common selection.
- The nine PDF pages use corrected measurements for the five and native measurements for the additions. The second fold displays the repeated F2 prediction at exactly twice the brightness period. The F4 markers summarize separate local fits. The gap markers are discrete minima from the stored fits, with a common horizontal scale. The F4 comparison does not enter the alias cut.
- Empty numeric cells mean inapplicable or unevaluated. A has no physical slope or absolute prediction. No omitted-night blind result is required after inexpensive failures outside the five. Frozen A sometimes provides only the main and rival solutions there. The diagnostic column records whether a blind search was available. A nonpositive minus-day frequency is skipped. Null, alias and rival gaps are positive when the main fit wins. In contrast, positive `delta_bic_odd_at_2P` favors asymmetry.

## Inputs and geometry

The source release is [fa9dbd19](https://github.com/xiaoyunao/SHARP/tree/fa9dbd1968d65a76ab026886d9e148ff460a0242/paper_v9_gaia). The private point export matches the station lineage hash. The sorted key digest covers an LF-terminated CSV with header number,eid,input_row, sorted lexicographically by those three integer columns. Input rows and exposure/source pairs are unique. Night IDs match the physical noon convention. All per-number counts match. There are no missing join keys or excluded epochs. The two aperture checks are available throughout. No production driver is executed.

Native W uses mag_aper4 and saved effective errors in magnitudes, verified against hypot(magerr_aper4, 0.03). Illustrated W is the original value. Illustrated mag_aper4 equals W plus the saved correction. Only the two neighboring native apertures receive that correction at read time. The 335 epochs never enter the population twice.

Saved emission MJD (TDB) is used unchanged, subtracting its per-object minimum. Distances were derived once for the exact keys. Propagate the supplied elements from 2026 March 1 TDB by Kepler's equation, rotate to the equatorial frame with obliquity 23.4392911 degrees, and use the built-in Earth minus Sun vector at UTC reception following parent.py. The observer is geocentric. Compare the emission-epoch asteroid vector with the asteroid minus observer vector to obtain solar phase. The law of cosines and the saved light time agree on every row (499.004784 s/au). Solar phases span 0.011 to 42.965 degrees. Distances are in au. The additive distance term is 5 log10(r Δ).

For x = tan(α/2) in radians the Bowell approximation uses φ1 = exp(−3.33 x^0.63) and φ2 = exp(−1.87 x^1.22). The phase term −2.5 log10[(1−G)φ1 + Gφ2] is zero at opposition and positive for the observed phases. H_W is a fitted survey intercept. The data do not establish an absolute V magnitude.

## Search and validation

A uses independent nightly levels. Native A solutions and checks come from the all-mode fits. The frozen search, trials and refit functions were called directly on both inputs of the five. Periods, alternatives, covariance errors, BIC gaps, aperture and conditional checks, family counts and selections were verified. Missing blind diagnostics were filled only where required. Four shortlisted additions also receive missing local A diagnostics for review without changing selection.

B subtracts distance and the G = 0.15 phase term. C profiles G from −0.25 to 1. Each fits a single level and sine and cosine terms at f and 2f. All phase arguments remain positive. The common frequency grid covers 0.2 to 24 cycles/day at spacing ≤1/(8T). B and C share weighted projections. C uses 51 slope nodes including 0.15 and local quadratic interpolation for peak proposals. At each refinement evaluation the projected phase derivative is solved in the bracket around the best node, including endpoints. The null also profiles G. The twelve strongest local peaks, boundaries, half, double and daily seeds from the top two peaks are refined over ±0.16/T with the frozen boundary handling. C includes the fitted B peak as a safeguard. Nested-fit assertions check the grid, fixed-frequency values, null and final minima.

G_lo and G_hi summarize nodes within one chi-square of the preferred peak using the stored grid and B/C finalists. These are coarse diagnostics. A width ≥0.5 marks weak identification. Peak switches exceed 0.3/T. Boundary values and weak profiles should not be interpreted as measured surface parameters. Local period uncertainties use the weighted Jacobian including the slope derivative in C and the frozen variance multiplier max(1, reduced chi-square). They exclude ambiguity between peaks.

BIC is chi-square plus k ln N. Null/periodic k is nights/nights+5 for A, 1/6 for B and 2/7 for C. The common rule requires an interior fit, null gap >25, rival gap ≥10 beyond 0.3/T, gap >10 for 2f and each positive daily alias locally refined within 0.15/T, phase gap <0.2, amplitude >3 unweighted residual RMS and adjacent-aperture relative coefficient-vector difference ≤0.2 at fixed frequency and fixed primary slope. Positive alias tests may extend outside the global search as in the frozen implementation. Very low-frequency ill-conditioned designs are excluded at condition number above 10^8. The separate near-double fit uses four harmonics. The frozen symmetry statistic at exactly f/2 divides the chi-square improvement from four extra odd coefficients by max(1, full chi-square divided by N minus the number of nonfrequency parameters), then subtracts 4 ln N. A value >10 flags potential asymmetry.

Each omitted-night conditional test uses training data, phase gap ≤0.5 and local refitting within 0.25/T. At least 90% of omissions must be valid interior fits. After a held-out mean, the pooled weighted RMS must be ≤0.60 of the nightly-constant baseline. The physical models also predict absolute magnitudes on these valid folds without a held-out adjustment (`absolute_ratio`). The stricter `blind_ratio` uses full independent training searches on every omitted night, with no frequency anchor or adjustment to the held-out data. Both use a training-only geometry null including a refitted C slope. Each ratio is the square root of the ratio of pooled weighted squared errors. Tables include counts improved and quartiles of the individual night ratios.

The blind searches refine the four strongest training peaks within 0.14/T, using the original grid. They run for the five and for inexpensive-cut survivors. Common acceptance requires ≥90% within 0.25/T of f, 2f or f/2. Exact-peak frequency and daily alias counts are separate. Predictive acceptance also requires blind_ratio <1 for B/C. Exploratory cases fail only the conditional test and improve blind prediction. A cannot predict an unseen nightly level. The blind file was closed before loading reference values. Its SHA-256 was `a94d43f5ad51da7307837008450e238cee44363db8b41681fa8929d4f60b4f13`.

## Reproduce privately

Run `python verify.py` in this directory for public checks without a search. In a full checkout it also checks the frozen ID and A tables. Run `python -m unittest -v test_release` in the full checkout for four additional table, geometry and benchmark checks with NumPy, SciPy and Astropy. The private procedure requires the exact release input and Git history. Use an empty scratch directory. REPO and POINTS must be absolute paths supplied in the environment. Keep the scratch files private.

```bash
set -eu
umask 077
: "${REPO:?}" "${POINTS:?}"
work=$(mktemp -d)
cd "$work"
cp "$REPO"/period_comparison_846/{*.py,prepare.sh,job.sh} .
bash prepare.sh
python -m py_compile *.py
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
sbatch --wait --output=run.log job.sh
sha256sum -c blind.sha256
python report.py
python diagnostic.py
python verify.py
```

Private outputs include cached geometry, model coefficients, fold results and the blind fit table. Check scientific counts for reproduction. Floating-point text and PDF metadata can vary. The input manifest omits filesystem sidecars. [verify.py](verify.py) checks the public release independently.

The station used Python 3.13.18, NumPy 2.5.4, pandas 3.1.0, SciPy 1.18.1, Astropy 8.0.2, PyArrow 26.0.1 and ReportLab 4.4.10 in the plotting scratch space. One CPU allocation at a time, four cores, single-threaded BLAS, 6 GiB enforced cgroup ceiling and no GPU. Five paired benchmarks took 3.03 s within the main pass. A pilot metadata error and two interrupted passes required sequential restarts. Missing night counts and object numbers were supplied before diagnostics, and the near-zero daily alias guard was restored. Each completed object was cached. The main pass saved 847 of 851 object/series records and the resumes saved one and three. Across four sequential invocations GNU time recorded 88.02 s of process wall time, 319.15 CPU seconds and maximum reported RSS 405,340 KiB (per-process high water, not pooled). Reporting and rendering took another 1.34 and 1.13 s. Queueing, review and transfer are excluded.
