# SHARP §5.3 · Case 96

[Figure 8](candidate_case96.pdf) · [Verification](candidate_case96.json) · [Renderer](render_candidate.py)

### Replacement paragraph for §5.3

Figure 8 shows a moving-source candidate observed on 2026 October 13. In three 30 s exposures, the source moved 7.92 and 16.38 arcsec relative to its first position, spanning 61.26 min at a mean apparent rate of 16.0 arcsec per hour. Its white-light magnitude ranged from 18.73 to 18.81. The source passed the historical morphology screen and visual review. Its identity remains unresolved, and we do not count this single-night tracklet as a discovery.

### Caption

Three consecutive visits to the same field on 2026 October 13, ordered by time from left to right. Green reticles mark the measured positions of the candidate. Labels give the UTC exposure midpoints rounded to the nearest second and the white-light magnitudes. Each panel spans 181 native pixels (about 209 arcsec) per side and is centered on the second measured position. The same linear stretch relative to the local sky and noise is used throughout.

### Checks

Case 96, track 00001L5, linkage 223, field 1453. The annual measurements and historical review agree on the selected track. No per-frame PSF width ratios are asserted. A bright star is visible below and to the left, well away from the reticles. No conspicuous bad column crosses the target. The image alone cannot exclude every optical artifact.

| Frame | objID | UTC midpoint | W | Offset (arcsec) | Centroid offset (px) |
|---|---:|---|---:|---:|---:|
|0090|3249|12:31:59.8775|18.807|0|0.179|
|0112|3410|13:02:36.1345|18.732|7.920|0.212|
|0134|3253|13:33:15.6210|18.790|16.381|0.162|

Header midpoints agree to within 1 ms. The median maximum displacement of eight common field peaks relative to the first image is 0.42 pixel. The plate scale is 1.1544 arcsec per pixel. Display limits are the median minus 1.65 and plus 3.9 robust sky deviations. The JSON also retains the initial ZScale estimates. No interpolation, filtering, masking or pixel repair was applied.

### Reproduction

From the repository root on the authorized station, set L1 to the 20261013 calibrated directory. Requires Python 3, NumPy, Astropy and Matplotlib. Use a fresh output location.

```sh
python3 paper_v3_cutout/render_candidate.py --repo . --case 96 --check-only
python3 paper_v3_cutout/render_candidate.py --repo . --case 96 --l1 "$L1" --out /tmp/sharp-case96-reproduction/candidate_case96.pdf
```
