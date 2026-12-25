# Station reproduction

Use the full Git history for the three pinned commits and the original station data. The scratch working directory and the frame ledger are private. Set `SHARP_REPO` to the full checkout, `H` to the historical linkage archive containing the directory nights, `ARCH` to the calibrated archive with its 2025 subfolder, `GAIA_DIR` to the complete historical RING catalog and `HL_PYTHON` to the historical heliolinc interpreter. Use the station base Python for the wrappers. The tested base versions were Python 3.13.18, Astropy 8.0.2 and SciPy 1.18.1. The heliolinc environment supplies poliastro and Astropy 5.3.4. The wrappers also require NumPy, pandas, PyArrow, healpy, libdeflate, Slurm, systemd user scopes, Bash and GNU time.

Check available memory, reservations, storage throughput and peak resident usage first. The job wrapper checks the cgroup ceiling on entry. The following is the sequential reproduction from an empty scratch directory. It never invokes the operational launcher.

```bash
set -euo pipefail
umask 077
export SHARP_REPO H ARCH GAIA_DIR HL_PYTHON
: "${SHARP_REPO:?}" "${H:?}" "${ARCH:?}" "${GAIA_DIR:?}" "${HL_PYTHON:?}"
bash "$SHARP_REPO/paper_v12_pointing/prepare.sh" "$SHARP_REPO"
station_job() {
  local cores=$1 memory=$2
  shift 2
  CAP="${memory}G" sbatch --wait --partition=smt --nodelist=smtgpu \
    --cpus-per-task="$cores" --mem="${memory}G" --time=48:00:00 \
    --output=private/%j.log job.sh "$@"
}
station_job 6 6 inventory.py
station_job 7 18 recover.py 20260404 20260414 20260605
station_job 1 4 equivalence.py
station_job 8 14 graph.py
station_job 14 22 geometry.py
station_job 2 6 precheck.py
station_job 1 4 test_census.py
station_job 2 6 profiles.py test
station_job 1 4 population.py
export STREAM_IMG=1
station_job 1 4 candidates.py build
station_job 6 15 candidates.py 6 0 1
station_job 4 10 complete.py
station_job 2 8 census.py
station_job 2 6 independent.py
python verify.py release
```

The graph and image calculations overlapped. Early frame caches contain some noncandidate detections. The final job list consists of the 2,897 reverse positives among 9,897 unidentified paths. The final join reads only the 8,703 unique original detections belonging to these positives. All tests on the same frame use identical stellar selections regardless of which other targets on that frame were measured.

For three nodes with a shared, private scratch directory, run the build once. Replace the single worker group with three simultaneous allocations of 6 CPUs and 15 GiB each, running `candidates.py 6 0 3`, `candidates.py 6 1 3` and `candidates.py 6 2 3`. They use disjoint shards. The frame queue contains no negative or unavailable cases. Completed measurements are shared across all paths that use a detection. The optional `MIRROR` is the root of the 2025 calibrated copy. The input lengths must match and the first, middle and last 2025 L1 and L2 files tested matched their archive checksums.

Use `complete.py` to check and resume any missing image in the reverse subset. With separate station-local and shared caches, set `VOTES` to the shared votes directory and run `station_job 6 15 consolidate.py` in place of complete.py and census.py. This checks the admitted keys, fills missing votes, runs the tally and verifies the public CSVs. An unexpected read error or unexplained failure code stops publication. The replay command deliberately refuses to reuse a previous output directory.

The portable verifier reads the public CSVs only. A fresh station replay should match all scientific counts. Absolute temporary names, gzip timestamps and filesystem metadata can change the provenance fingerprints.
