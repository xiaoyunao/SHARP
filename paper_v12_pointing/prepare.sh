#!/bin/bash
# Run from a fresh, private scratch directory with a full checkout.
set -euo pipefail
umask 077
repo=$(cd "${1:?pass the path of a SHARP checkout}" && pwd)
test ! -e private
mkdir private
revision=fa9dbd1968d65a76ab026886d9e148ff460a0242
frozen=d2f0057bd4cdd4c7a3c6c2431f6449a72c327284
diagnostics=7384e1a1e6be026943d5169a5caff9ecd8e39076
cp "$repo"/paper_v12_pointing/{*.py,job.sh,INPUTS.sha256} .
git -C "$repo" archive "$diagnostics" heliolincrr/{pointing_check,unknown_morphology,catalog_quality,gaia_candidate_gate,mask_gaia}.py targeted_observing/{catalog_names,l1_image}.py targeted_observing/docs/POINTING_METHOD.md | tar -xf - -C private
git -C "$repo" show "$frozen":heliolincrr/run_single_night.sh > private/launcher
git -C "$repo" show "$frozen":heliolincrr/summarize_single_night.py > private/summary.py
a=paper_revision_20261115
git -C "$repo" archive "$revision" "$a/frozen_methods" | tar -xf - -C private
mv "private/$a/frozen_methods" private/frozen
cp private/frozen/run_linear_links_from_tracklets.py private/
git -C "$repo" show "$revision":"$a"/tables/exposure_ledger.csv.gz > exposure_ledger.csv.gz
git -C "$repo" show "$revision":"$a"/tables/annual_candidate_states.parquet > private/annual_candidate_states.parquet
git -C "$repo" show "$revision":paper_v6_validation/tables/profiles.csv > private/v6.csv
git -C "$repo" show "$revision":paper_v4_offline/stage_counts.csv > private/v4.csv
git -C "$repo" show "$revision":paper_v9_gaia/tables/archived_runs.csv > private/archived_runs.csv
sha256sum -c INPUTS.sha256
