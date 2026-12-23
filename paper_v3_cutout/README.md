# SHARP §5.3 · Case 73

[Figure 8](fig08_candidate.pdf) · [Verification](fig08_candidate.json) · [Renderer](render_candidate.py)

**Suggested caption.** Three 30 s white-light exposures of the same field on 2026 September 10. Green reticles mark the measured locations of an unidentified moving source. The labels give UTC exposure midpoints rounded to the nearest second and measured white-light magnitudes. The source moved 21.27 arcsec in 60.55 min. Each panel spans 181 native pixels per side (about 209 arcsec) and is centered on the second measured position. The vertical feature to the right of the source is present in the calibrated frames.

## Verification

The historical review retained track 00001vy, linkage 1316. Its identity remains unresolved. Annual measurements at c75eb3c6 and review tables at 5c360a4d agree with the selected detections. The PSF values below are archived width_scale values from serial-morphology-psf-20261011, not catalog FWHM ratios.

| Frame | objID | UTC midpoint | W | Offset (arcsec) | PSF scale | Centroid offset (px) |
|---|---:|---|---:|---:|---:|---:|
|0299|17550|18:00:48.5220|18.380|0|1.159|0.239|
|0321|17338|18:31:06.7465|18.226|11.473|1.278|0.089|
|0343|16917|19:01:21.6135|18.256|21.272|1.181|0.059|

All three IMG headers agree with the tabulated times within 1 ms. Native plate scale is 1.154 arcsec/pixel. The panels use individual grayscale ZScale limits without interpolation, pixel repair or background replacement. The median maximum displacement from the first frame for three common stellar centroids is 0.36 pixel relative to the shared center. The target is visible in each frame with no obvious blend or isolated bad pixel at the marker. The nearest column with at least 20 excursions above 10 robust sky deviations in absolute value is 18.96 pixels away. These checks establish image quality and motion only.

## Reproduce

From the repository root on the authorized station, set L1 to the 20260910 calibrated directory. Requires Python 3, NumPy, Astropy and Matplotlib. Choose a fresh output path.

```sh
python3 paper_v3_cutout/render_candidate.py --repo . --case 73 --check-only
python3 paper_v3_cutout/render_candidate.py --repo . --case 73 --l1 "$L1" --out /tmp/sharp-case73-reproduction/fig08_candidate.pdf
```
