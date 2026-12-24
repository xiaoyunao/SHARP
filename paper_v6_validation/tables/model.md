# Stellar precision and period sensitivity

**Treat changes of field as a possible photometric step.** This snapshot covers 4,063 of 53,398 catalogs on 165 nights. It samples sky cells within each exposure. Native offsets are differences of matched stars at 13 ≤ Wref ≤ 17.5. Quoted intervals use night and field weights. The common shift is the absolute median difference per exposure pair, then summarized across pairs. It includes estimation noise.

| Endpoints | Stars | Nights | Pairs with ≥8 stars | Median shift [mag] (95% interval) | 90th percentile [mag] |
|---|---:|---:|---:|---:|---:|
|Same night and field|25,357|157|880|0.0066 (0.0056–0.0075)|0.0251|
|Night changes|11,653|160|369|0.0110 (0.0074–0.0179)|0.0382|
|Field changes|827|88|30|0.0792 (0.0440–0.1294)|0.1348|
|Both change|12,257|164|307|0.0542 (0.0283–0.0844)|0.1263|

Within one night and field, comparable-error pairs give the following conditional estimates. Requiring two usable detections limits the faint end. Parent fractions include quality, color and isolation effects.

| Wref bin center | Stellar single [mag] (95% interval) | Formal [mag] | Usable parent fraction |
|---|---:|---:|---:|
|14.25|0.0099 (0.0088–0.0113)|0.0050|42.2%|
|16.25|0.0219 (0.0201–0.0243)|0.0178|29.7%|
|18.25|0.0824 (0.0776–0.0868)|0.0955|19.4%|

For sensitivity tests at 13–18.5 mag, combine 0.987 times the native error, 0.0110 mag independent floor and 0.0070 mag per exposure in quadrature. Add 0.0768 mag as a shared random offset per field within a night, keeping a free nightly mean. The native standardized width on 3,838 held-out same-field pairs is 1.151, becoming 0.957. Subgroups and overlaps require separate checks. This is a sensitivity model, not a recalibration.

**The alternative model selects 118/855** including 83 of the original 86 and 35 additions. Counts by locked reference are 13 direct, 94 doubled, 3 daily, 1 other, 7 unknown. No reference was used in the fit. Selected counts alone do not validate the alternative weights.

Among the original 86, 0 shift by more than 0.25/T in frequency. Median local uncertainty changes from 0.00020 to 0.00016 h. 5 of the five still pass.

## Paired cadence experiment

Each entry counts accepted and matched periods per 30 real schedules with a common noise draw per schedule, changing the spin period, full amplitude or shape. The comparison tests one or two observed cycles per rotation. It cannot identify spin multiplicity. Errors and outcomes by trial are in [response.csv](response.csv) and [injections](injections.csv.gz).

| Amplitude [mag] | Shape | 2.1–6 h | 6–12 h | 12–24 h | 24–60 h |
|---|---|---:|---:|---:|---:|
|0.15|Symmetric|0|0|0|0|
|0.15|Asymmetric|4|1|0|0|
|0.40|Symmetric|11|10|3|0|
|0.40|Asymmetric|20|6|2|0|
|0.75|Symmetric|26|22|12|1|
|0.75|Asymmetric|27|17|3|1|

0/30 null trials pass. Schedules span median W 15.28–18.33, 5–21 nights, 2–9 fields and maximum intranight spans 1.40–5.20 h. The slow-period decline at fixed amplitude and noise supports a cadence and selection contribution. These simulations are conditional on the 30 schedules.
