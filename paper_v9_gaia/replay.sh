#!/bin/bash
# Run in a fresh station work directory with the SHARP checkout available.
set -euo pipefail
repo=${1:?supply checkout root}
repo=$(cd "$repo" && pwd)
evidence=${2:?supply protected v9 evidence directory}
evidence=$(cd "$evidence" && pwd)
if [[ -e private || -e tables || -e inputs ]]; then echo "Use a fresh directory" >&2; exit 1; fi
umask 077
mkdir -p private/tiles tables inputs
cp "$repo"/paper_v9_gaia/{*.py,submit.sh} .
export P=/pipeline/xiaoyunao ARCH=/processed1
export A=$P/v2/runtime/pointing_annual_20261223
export OLD="$PWD/v6" SEVEN="$repo/paper_v7_validation"
export PYTHONPATH="$OLD" PATH=/home/smtpipeline/Softwares/miniconda3/bin:$PATH
mkdir -p v6/private
cp "$repo"/paper_v6_validation/{trials,sample}.py v6/
cp "$evidence"/extras/{window.csv.gz,model.json} v6/private/
cp "$evidence"/private/{ledger,skip,block}.csv private/
cp "$repo"/paper_v4_offline/{downstream,shape}.py private/
cp -r "$evidence"/private/original private/
ln -s "$repo"/paper_v6_validation/tables base
ln -s "$repo"/paper_v7_validation/tables seven
ln -s "$repo"/paper_revision_20261115 annual
cp annual/inputs/{annual_used_orbit_elements.csv.gz,paper_iers.all} inputs/
cp "$P"/known_asteroid/de432s.bsp inputs/
echo "363f32e14f5255359ac32c4d38080cf28ab55564a5e16696a75f63394b666e9b  inputs/de432s.bsp" | sha256sum -c -
cp annual/tables/exposure_ledger.csv.gz inputs/
cp "$repo"/paper_revision_20261015/inputs/fig01_sources.csv inputs/
cp "$repo"/paper_v4_offline/five_point_review.csv inputs/
cp -r annual/scripts inputs/
sha256sum -c <(head -3 "$repo/paper_v9_gaia/tables/inputs.sha256")
run_sharp_stage() {
    export CAP="$2"G
    local name=$3
    local gb=$2
    local cores=$1
    shift 3
    sbatch --wait -w smtgpu -c "$cores" --mem="$((gb + 1))G" -t 5:00:00 -o "$name.log" --wrap="bash submit.sh $*"
    grep -E 'Maximum resident|Exit status' "$name.log"
}
python -m py_compile *.py
run_sharp_stage 6 10 flags flags.py
run_sharp_stage 2 12 parent parent.py before
run_sharp_stage 14 12 control periods.py before
run_sharp_stage 12 30 archive archive.py
run_sharp_stage 10 15 distinct distinct.py
run_sharp_stage 2 13 global global_ids.py
run_sharp_stage 14 28 match match.py
run_sharp_stage 14 12 search periods.py after
run_sharp_stage 3 18 science science.py before after
run_sharp_stage 8 12 shift shifted.py
run_sharp_stage 8 12 offset match.py shifted
run_sharp_stage 2 8 verify checks.py
run_sharp_stage 6 20 known controls.py
run_sharp_stage 1 6 triplet triplet.py
run_sharp_stage 2 6 five compare.py
run_sharp_stage 1 5 inventory summarize.py
run_sharp_stage 2 12 release validate.py
run_sharp_stage 2 10 exposure health.py
cmp tables/inventory.csv "$repo"/paper_v9_gaia/tables/inventory.csv
