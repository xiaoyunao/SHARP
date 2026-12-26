#!/bin/bash
# Run in empty private scratch, with this directory's scripts copied in.
set -eu
umask 077
: "${REPO:?}" "${POINTS:?}"
rev=fa9dbd1968d65a76ab026886d9e148ff460a0242
v=paper_v9_gaia
a=paper_revision_20261115/period_analysis
mkdir inputs
for src in "$v"/tables/{after_references.csv,after_fits.csv.gz} "$v"/plot/data/illustrated_{epochs,fits,periods}.csv "$a"/{period_core.py,annual_20261218/search.py,annual_20261218/census/refit.py} paper_v6_validation/{trials,sample}.py; do
 git -C "$REPO" show "$rev:$src" > "inputs/${src##*/}"
done
ln -s "$POINTS" inputs/after_points.parquet
