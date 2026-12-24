# SHARP first-year calibration and period decisions

**Most of the repeatable field dependence comes from how much stellar light the 8-pixel diameter aperture encloses.** The response varies smoothly across the detector, especially at the lower right. A stellar map applied to existing L2 fluxes reduces typical same-night field changes from **0.0578 to 0.0261 mag**. With enough nearby stars a local correction reaches about **0.009 mag** on the dense control sample. The underlying optical cause of the remaining large-aperture gradient is unresolved.

**The supported 30 s point-source depth is W₅ ≈ 18.91 mag corrected, 18.94 native.** The analysis retains 620 probability-sampled exposures from 167 nights. **(92554) shows a 3.5254 h brightness cycle with ambiguous spin. (197072) favors 8.4955 h provisionally.** Neither merits a first-discovery claim on this evidence.

| Decision | Evidence | Recommended use |
|---|---|---|
| [Correct field changes](CALIBRATION.md) | [Maps](figures/response.png), [growth](figures/growth.png), [matched controls](tables/controls.csv), [transfer](tables/repeat.csv) | Apply the [offline map](apply_map.py) to clean copies. Prefer same-image comparison stars where supported. Maintain field-night covariance. |
| [Quote conditional depth](DEPTH.md) | [Recovery figure](figures/depth.png), [coverage](tables/depth_frames.csv), [quantiles](tables/limits.csv), [injections](tables/recovery.csv) | The 95% interval on the corrected median is 18.79–19.02. At predicted 5σ, forced S/N is 4.905 and blind matches occur in 51.2% of trials. |
| [92554](figures/92554.pdf) | [Alternative fits](tables/rerun_peaks.csv), [omissions](tables/rerun_omit.csv), [scale sensitivity](tables/scaled.csv) | Report 3.525400 ± .000669 h as photometric. The 7.050857 h double remains plausible. |
| [197072](figures/197072.pdf) | [Field tests](tables/subsets.csv), [support cuts](tables/exclusions.csv), [simulations](tables/confusion.csv) | Report 8.495531 ± .003037 h as a candidate. The independent stellar correction alone moves the peak away from 1.049 h. Limited spatial support weakens the claim. |

The errors above are conditional on a local peak. [All seven](figures/seven.png) are shown on identical native and corrected timestamps. [Period assessment](PERIODS.md) explains the distinction between measured repetition and spin. [Epoch data](tables/quality.csv) include the independent PSF check, uncertainty and support flags.

## What the counts mean

The [full comparison](tables/cohort.csv) starts from 855 objects. Historical selection gives 86, the previous covariance model 109, the stellar map with original weights 89, and the map with residual covariance 117. Of the last 117, 106 agree with the locked reference at P or 2P, three are daily aliases, two disagree otherwise, and six lack an adopted reference. **117 is a sensitivity result.** The stricter uniform-support population has 478 objects and 55 selections, of which 50 agree with a reference. The [identity table](tables/transitions.csv) retains both populations and all losses. There was no tuning to maximize the selected count.

## Remaining limitations, in priority order

1. The global response does not fully transfer to every field or channel. Extreme cross-field pairs and sparse corners need local standards. Retest in a controlled dither sequence before operational use. The October 10 channel-2 problem was confined to masked parts in the two checked images and contributed no period measurements on that channel that night.
2. The original varying weight planes and complete historical calibrator membership are unavailable. The injected data support a conditional forced depth. They do not measure archive-wide detection completeness or the exact historic blind error distribution.
3. Spin multiplicity and prior publication require independent follow-up. [LCDB](tables/lcdb.csv) and [TESS](tables/targeted.csv) were checked independently of failed bulk requests. Current MP3C and standalone ZTF coverage remain incomplete. See the [query log](tables/references.csv) and [literature search](tables/literature.csv).

[Rebuild and validation](README.md) · [Column definitions](tables/README.md) · [Product hashes](products.sha256)
