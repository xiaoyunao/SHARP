# Stellar precision and period sensitivity

**Treat changes of field as a possible photometric step.** This snapshot covers 53,398 of 53,398 catalogs on 168 nights. It samples sky cells within each exposure. Native offsets are differences of matched stars at 13 ≤ Wref ≤ 17.5. Quoted intervals use night and field weights. The common shift is the absolute median difference per exposure pair, then summarized across pairs. It includes estimation noise.

| Endpoints | Stars | Nights | Pairs with ≥8 stars | Median shift [mag] (95% interval) | 90th percentile [mag] |
|---|---:|---:|---:|---:|---:|
|Same night and field|68,495|161|2,181|0.0087 (0.0074–0.0099)|0.0318|
|Night changes|66,189|166|1,707|0.0131 (0.0107–0.0167)|0.0455|
|Field changes|61,194|166|1,405|0.0578 (0.0469–0.0694)|0.1320|
|Both change|47,877|165|1,020|0.0607 (0.0429–0.0802)|0.1422|

Within one night and field, comparable-error pairs give the following conditional estimates. Requiring two usable detections limits the faint end. Parent fractions include quality, color and isolation effects.

| Wref bin center | Stellar single [mag] (95% interval) | Formal [mag] | Usable parent fraction |
|---|---:|---:|---:|
|14.25|0.0133 (0.0120–0.0146)|0.0051|49.1%|
|16.25|0.0250 (0.0226–0.0276)|0.0198|38.4%|
|18.25|0.0902 (0.0853–0.0957)|0.1079|30.6%|

For sensitivity tests at 13–18.5 mag, combine 1.019 times the native error, 0.0135 mag independent floor and 0.0089 mag per exposure in quadrature. Add 0.0565 mag as a shared random offset per field within a night, keeping a free nightly mean. The native standardized width on 5,971 held-out same-field pairs is 1.181, becoming 0.946. Subgroups and overlaps require separate checks. This is a sensitivity model, not a recalibration.

**The alternative model selects 109/855** including 83 of the original 86 and 26 additions. Counts by locked reference are 11 direct, 89 doubled, 3 daily, 0 other, 6 unknown. No reference was used in the fit. Selected counts alone do not validate the alternative weights.

Among the original 86, 0 shift by more than 0.25/T in frequency. Median local uncertainty changes from 0.00020 to 0.00016 h. 4 of the five still pass.

## Paired cadence experiment

Each entry counts accepted and matched periods per 30 real schedules with a common noise draw per schedule, changing the spin period, full amplitude or shape. The comparison tests one or two observed cycles per rotation. It cannot identify spin multiplicity. Errors and outcomes by trial are in [response.csv](response.csv) and [injections](injections.csv.gz).

| Amplitude [mag] | Shape | 2.1–6 h | 6–12 h | 12–24 h | 24–60 h |
|---|---|---:|---:|---:|---:|
|0.15|Symmetric|0|0|0|0|
|0.15|Asymmetric|4|1|0|0|
|0.40|Symmetric|11|9|2|0|
|0.40|Asymmetric|20|4|2|0|
|0.75|Symmetric|26|20|12|0|
|0.75|Asymmetric|27|15|3|1|

0/30 null trials pass. Schedules span median W 15.28–18.33, 5–21 nights, 2–9 fields and maximum intranight spans 1.40–5.20 h. The slow-period decline at fixed amplitude and noise supports a cadence and selection contribution. These simulations are conditional on the 30 schedules.
