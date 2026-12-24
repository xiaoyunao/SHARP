# SHARP first-year photometry • v7 offline validation

[Decisions](RESULTS.md) · [Stellar response](CALIBRATION.md) · [Point-source depth](DEPTH.md) · [Period checks](PERIODS.md) · [Table guide](tables/README.md)

This directory contains analysis products only. The camera reduction, public catalogs, observing schedule and paper files are unchanged. The immutable interval is 2025-11-15 through 2026-11-14, assigned by local noon at Xinglong. The parent is [571ff4cd](https://github.com/xiaoyunao/SHARP/tree/571ff4cd07e56e81dfc16f18a2a654852a2bdeac/paper_v6_validation). The underlying annual selection is [d7024a70](https://github.com/xiaoyunao/SHARP/tree/d7024a706508d4466f99493f7df7bd0d84dfc636). Preserve the period code and census in the parent revision. The parent ledger includes 53,398 images over 168 nights. The 52,271 period measurements for 855 bodies include the original 86 selections. A new sensitivity run does not redefine that cohort.

## Public checks

From this directory run `bash check.sh` with Python 3.13, NumPy and pandas. It checks the file hashes, sampling, calibration splits, formulae, channel convention, depth coverage, source counts, full-search checkpoints, exclusions and application round trip. The archive is unnecessary. Use `python figures.py` with Matplotlib in a separate copy to reproduce all diagnostics. PDF creation dates and gzip timestamps can differ. Hashes cover the delivered data and figures, excluding the table guide and reports. The release command `python protocol.py --record` writes the manifest only after numerical checks pass.

## Station rebuild

Use an **empty scratch copy** of this directory on disk. Keep the two annual input trees read-only. The private parent products come from the [v6 rebuild](../paper_v6_validation/README.md) and include the full ledger, matched star pairs and immutable sample. The example below assumes V6 points at that completed station analysis, with its published tables in release. In a checkout use tables in place of release. Check the v6 parent first. A Slurm allocation must have separate cgroup enforcement. Check node availability, reservations and measured peak RSS before submitting jobs. Keep cache directories off tmpfs. All steps are offline.

~~~bash
export PATH="$HOME/Softwares/miniconda3/bin:$PATH"
export PYTHONPATH="$V6" ARCH=/processed1 P=/pipeline/xiaoyunao
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
(cd "$V6" && bash run.sh check release)
mkdir -p tables private/{gaia,cat,chips,anchors,deep,image,coeff}
ln -s "$V6/release" base
ln -s "$V6/../paper_revision_20261115" annual
ln -s "$V6/private/pairs.parquet" private/pairs.parquet
ln -s "$V6/private/sample.parquet" private/sample.parquet
python prep.py
python aba.py
mkdir -p extra/{tables,private}
ln -s "$PWD"/{*.py,base,submit.sh} extra/
ln -s "$PWD"/tables/jobs.csv extra/tables/
mkdir -p extra/private/{anchors,cat,chips,deep}
ln -s "$PWD"/private/{epochs.parquet,gaia} extra/private/
~~~

Submit the following in bounded allocations on smtgpu. Each line with submit.sh is a separate task under Slurm, with CPUs specified by SLURM_CPUS_PER_TASK. The wrapper uses systemd-run MemoryMax and CPUQuota. Reserve at least 1 GiB above each cap. The first three consumers may overlap. Run the raw and extra subsets when slots permit. Use the worker counts in the comments. The collector writes L2 before L1. After any interruption, verify the files, rerun the same commands to fill missing IDs and check every FAIL message. A cache is tied to its input revision and sampling seed.

~~~bash
CAP=25G bash submit.sh collect.py      # 7 CPUs
CAP=13G bash submit.sh anchors.py      # 5
CAP=8G bash submit.sh imagecheck.py    # 6
(cd extra && CAP=6G bash submit.sh aba.py fetch)   # 3
CAP=6G bash submit.sh rawcheck.py      # 2
CAP=6G bash submit.sh checkflat.py     # 2
CAP=5G bash submit.sh period.py        # 7
CAP=12G bash submit.sh reproduce.py   # 16
CAP=2G bash submit.sh refs.py          # 2, public sources
# Place the authorized 2023-10-01 LCDB zip in private/locked.zip.
CAP=2G bash submit.sh refresh.py       # 2, checks digest and TESS by number
# After the above tasks, in a fresh 20 CPU, 28 GiB allocation
systemd-run --user --scope -p MemoryMax=26G -p CPUQuota=2000% bash finish.sh
~~~

The expected primary counts are 1,520 catalog and image subsets, 836 independent sky tests (670 probability frames plus 168 original, two in common), and 266 extra L2-only catalogs. The final script freezes the star model once, runs validation, PSF and depth calculations in parallel, then remeasures the seven tracks and runs the population searches and 300 trials for each injected family. The simulation cache is blockwise. Use a fresh private/sim if the frozen model changes. The optional pilot.py exercises the period engine without modifying the full trial cache. The live lookup scripts access public services and can return different rows or time out. Cached data are never part of the public release. Keep old results with the exact URLs, status and hashes in the reference tables.

Station environment was Python 3.13 on Ubuntu 26.04.1, NumPy 2.5.4, pandas 3.1.0, SciPy 1.18.1, PyArrow 26.0.1, Astropy 8.0.2, Matplotlib 3.11.2, SEP 1.4.1, healpy 1.18.1, threadpoolctl 3.8.0, requests 2.34.2, BeautifulSoup and Source Extractor 2.28.2. Additional dependencies are those of the parent. The historical config and archive roots are read-only. The probability design uses seed 7509, job permutation 91, image positions 567 + exposure ID, sky tests 732100 + ID, depth resampling 7015, map bootstrap 44804, crossed residual bootstrap 5632, alternating-cycle signs 749 and simulation seeds beginning at 718. No generated trial or target is used for map selection.

## Validation notes

The station run used separate Slurm jobs for input collection, star matching and image testing and a 20-CPU final analysis. A clean copy passed `bash check.sh` without an archive link. The delivered validator uses the historical inverse empirical CDF for the equal-night quantile. A literal null label had been parsed as a missing CSV value during the first trial aggregation. Reaggregation from the same cached trials now uses zero and checks all 64 truth/estimator/stage totals. No simulated row was regenerated to improve the result. A separate support pass retains the geometric map scope and a more restrictive, post-hoc common cohort. See [scope code](sensitivity.py).
