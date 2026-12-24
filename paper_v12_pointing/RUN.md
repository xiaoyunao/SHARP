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
station_job 4 10 complete.py
station_job 2 8 census.py
python verify.py release
```

The actual run overlapped graph checks and exposure work. To do this on station, use a shared private work directory. After inventory and the two profile regression frames, run `profiles.py 32 -1 1` with 55 GiB on the 2025 mirror node, and `profiles.py 5 0 3`, `profiles.py 5 1 3`, `profiles.py 4 2 3` on three separately allocated nodes with 12, 12 and 10 GiB ceilings. For 2025 the optional `MIRROR` points at the calibrated mirror root. Both file lengths must agree with the primary archive. The regression, test and tally paths always use the pinned code. On a single node omit `MIRROR` and use the sequential commands. The NFS image transfer dominates runtime.

An early exposure job may measure a superset of detections because frame caching starts from all native paths. Only the 436,772 admitted keys are read at the final join. After graph validation, `complete.py replay` adds the scratch night. `complete.py` checks or finishes any missing frame in the final population. If using multiple directories, consolidate the frame checkpoints under `private/votes` before the last two steps. A separate `VOTES` root can also be supplied to the tally. An unexpected read error or unexplained failure code stops publication. The replay command deliberately refuses to reuse a previous output directory.

The portable verifier reads the public CSVs only. A fresh station replay should match all scientific counts. Absolute temporary names, gzip timestamps and filesystem metadata can change the provenance fingerprints.
