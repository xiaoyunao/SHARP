# The five illustrated asteroids

- **80605 (2000 AP155)** retains its 2.5073 h brightness cycle in all six fits. On the corrected data B and C move the period by +0.22 and +0.39 seconds relative to A.
- **104179 (2000 EZ90)** stays near 3.047 h. Only B passes on both inputs. Keep it tentative. Corrected A misses the rival threshold (9.12) and A and C return the same family in 8/9 omissions. Native B recovers the family in 9/9 but the exact peak in 8/9.
- **159781 (2003 MZ7)** favors about 4.748 h in five fits. Corrected B switches to a daily alias at 5.92188 h, ahead of 4.7486 h by only 0.64 BIC. Its blind prediction error is 3.23 times the geometry null and only 3/7 folds return the family. Native B passes. Corrected C returns to 4.74814 h with G near the lower bound (−0.240). Retain the 4.748 h interpretation with a model sensitivity warning.
- **190434 (1999 XX78)** passes all six fits. The two corrected physical solutions differ from corrected A by less than 0.04 s at 2.5525 h.
- **194592 (2001 XH117)** passes all six fits near 2.851 h. Corrected B shifts by +0.47 s and C by +0.13 s.

**Three additional priority brightness periods** emerge for 92554, 5785 and 68351. The frozen compilation has no period for any of them. **Use B as the conservative survey default** if minimizing inconsistent accepted periods is the priority. It recovers 100/536 reference periods with zero observed disagreements among 100 accepted comparisons. C recovers four more in total, with two disagreements. The advantage of C over B is uncertain.

[Review the nine diagnostic pages](diagnostic.pdf) · [Five paired comparisons](five_targets.csv) · [Ranked additions](candidates.csv) · [Full results](model_results.csv) · [Checks and methods](README.md)

## How much do the five change?

Each entry gives the brightness period in hours and the common-cut verdict. The last column is the candidate four-harmonic period for corrected B. A failed fit supplies no adopted spin period.

| Number | Median run (h) | Corrected A | Corrected B | Corrected C | Native A / B / C (h) | Corrected B near 2P (h) |
|---|---:|---:|---:|---:|---|---:|
| 80605 | 1.68 | 2.507248 pass | 2.507308 pass | 2.507357 pass | 2.507259 / 2.507281 / 2.507351 all pass | 5.01452 |
| 104179 | 1.01 | 3.047133 fail | 3.047013 pass | 3.047088 fail | 3.047167 fail / 3.046993 pass / 3.047072 fail | 6.09428 |
| 159781 | 3.86 | 4.748262 pass | 5.921877 fail | 4.748143 pass | 4.748180 / 4.748573 / 4.748187 all pass | 11.86062 fail |
| 190434 | 2.42 | 2.552504 pass | 2.552494 pass | 2.552500 pass | 2.552497 / 2.552471 / 2.552481 all pass | 5.10501 |
| 194592 | 2.43 | 2.850966 pass | 2.851098 pass | 2.851003 pass | 2.850961 / 2.851084 / 2.851004 all pass | 5.70158 |

All except the corrected B fit for 159781 remain on their original frequency peaks. That exception depends on the combination of fixed slope and spatial correction. The corrected A and C candidate doubles for 159781 are 9.49796 and 9.49679 h. The corrected and native series share all 335 epochs. Their differences are correlated. They do not provide independent evidence. The modest shifts within a single peak are separate from changes in the reliability flag.

## Additions outside both the native 85 and the five

Ranking uses the worse of the two blind RMS ratios. The errors below are local one-sigma values in hours. The candidate spin column gives the B four-harmonic fit near twice the brightness period. No unique spin is established.

| Number and name | Points / nights | B cycle (h) | C cycle (h) | B candidate spin (h) | Rival ΔBIC, B / C | Blind ratio, B / C |
|---|---:|---:|---:|---:|---:|---:|
| 92554 2000 OK38 | 44 / 10 | 3.52578 ± 0.00053 | 3.52544 ± 0.00050 | 7.05162 ± 0.00118 | 17.33 / 15.86 | 0.315 / 0.265 |
| 5785 Fulton | 56 / 14 | 2.225085 ± 0.000074 | 2.225065 ± 0.000065 | 4.45029 ± 0.00017 | 15.46 / 13.64 | 0.346 / 0.314 |
| 68351 2001 MS4 | 43 / 11 | 2.55450 ± 0.00033 | 2.55448 ± 0.00038 | 5.10918 ± 0.00071 | 12.98 / 13.01 | 0.410 / 0.406 |

All three already had a similar A peak. A's rival gaps were 9.03, 3.62 and 4.15 respectively. The physical models separate these peaks more clearly. Every blind omission in both models returns the same peak and improves the absolute prediction over its null. The two frequencies differ by at most 0.015/T. Field means account for at most 8.3% of the fitted modulation variance, and the largest single night accounts for at most 26.1%. Repeated-field mean residuals span at most 0.102 mag. These are descriptive checks for concentration of the signal.

**Spin ambiguity.** All three priority objects and all five illustrated objects have negative fixed-frequency odd-harmonic evidence in all three models. The data do not demonstrate unequal successive halves. Even an isolated F2 minimum can represent the repetition of two similar hemispheres. In the full native sample only 591 in A, 147 and 67170 in B, and 1353 and 67170 in C pass the asymmetry threshold among accepted solutions. Those flags alone do not establish rotation periods.

**Lower priority.** Only C admits 21490 (3.03018 h). B's competitor at half the period lies within 8.88 BIC. C's 0.2125 mag inter-field residual span reaches half the 0.425 mag amplitude. Keep it separate. No two-model candidate agrees only at a harmonic. Nine other unadopted objects pass only the exploratory rule in at least one method. Both models identify 10457, 30846, 125459 and 147222. B alone identifies 12227, 20937 and 20987. C alone identifies 21462 and 128789. Their periods and failures are in [candidates.csv](candidates.csv). None contributes to the priority count.

**Reference coverage.** Among 310 without an adopted period, only 50 have empty retained period fields and an explicitly unlisted MP3C period. Four (2462, 2601, 9968, 24025) have an LCDB detail entry without an adopted value. The other 256 have incomplete coverage. All three priority cases and 21490 are in the 50. An empty compilation cannot establish publication priority. No external search was made.

## Recovery with one rule across the survey

The common cuts and the additional blind absolute-prediction criterion select identical B and C samples within each model. A has no prediction for an unseen nightly intercept. Recovery allows P or 2P within 1% of the adopted value.

| Method | Accepted / 846 | Added / lost vs A | With reference | Direct + doubled | Correct / 536 | Disagreements | ≤12 h / 331 | 12–24 h / 88 | >24 h / 117 |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| A, nightly constants | 85 | 0 / 0 | 81 | 9 + 71 | 80 | 1557 | 74 | 6 | 0 |
| B, fixed G | 108 | 38 / 15 | 100 | 22 + 78 | 100 | none | 88 | 12 | 0 |
| C, fitted G | 114 | 37 / 8 | 106 | 20 + 84 | 104 | 1197, 11368 | 90 | 14 | 0 |

Of the original 85, 69 pass both physical models, one passes B alone, eight pass C alone and seven pass neither. Among the 536 reference asteroids, B gains 34 correct recoveries and loses 14 relative to A. C gains 31 and loses seven. C recovers 13 that B misses, while B recovers nine that C misses (two-sided exact paired binomial p = 0.52). The corresponding descriptive probabilities against A are 0.0055 and 0.00012. These comparisons use one overlapping reference set.

Short observing runs account for most of the gain. For the 341 reference asteroids with median nightly span under 1.5 h, recoveries increase from 44 to 64 and 67. Median spans for correct gains / losses are 1.27 / 1.41 h for B and 1.22 / 1.50 h for C. The full sample median is 1.31 h. The physical constraint retains relative levels across short nights. No conservative method recovered an adopted period above 24 h. Exploratory B and C recover six and nine in that bin, but disagree on two of eight and three of twelve accepted comparisons there. Over all bins the exploratory disagreements are 6/16 and 6/21.

**Failure modes.** For 1197, C prefers 12.0523 h while the 8.0256 h rival doubles to near the 16.0558 h reference. The two peaks are separated by about one cycle per day. Field means account for 72.5% of the fitted modulation. For 11368, C prefers 3.2782 h while its 5.7671 h rival agrees with the reference. Both wrong solutions remain stable in the omissions. A's 1557 gives 3.2216 h against 5.6790 h. [Field checks](field_checks.csv) also flag 5288, 18865 and 45410 among B's new reference matches and 45410 among C's. No flags were used to change recovery counts.

The median blind RMS ratio is 0.393 for accepted B and 0.380 for accepted C. On the 98 objects passing both, all agree on the peak and the medians are 0.387 and 0.376. B improves 1,366/1,411 individual held-out nights and C improves 1,495/1,539. One accepted C solution (5805) reaches the upper G limit. Across all 846, C has 44 boundary solutions, 20 broad slope profiles and 69 peak switches within the sampled profile tolerance. A fitted G can absorb systematic photometric differences.

The conservative recommendation is based on matched reference outcomes and independent predictions. Zero observed disagreements in B does not imply perfect reliability. The compilation favors previously measured objects, and none of these fractions estimates accuracy on unknown periods. No per-object model union was used.

[Paired transitions](paired_transitions.csv) · [Recovery, failure IDs and denominators](recovery.csv) · [Candidate field checks](field_checks.csv)
