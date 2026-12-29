#!/usr/bin/env bash
# Isolated comparison only. Run from research/R after replay_24_28_grids.py.
set -euo pipefail
: "${BAP1_SOURCE_BINS:?Use the isolated original grid writer first}"
: "${BAP1_BINS:?Use the 194 fresh 02b tracks}"
: "${BAP1_WORK:=/data2/codex/work}"
: "${TMPDIR:=/data2/bap1-r/work/chromatin}"
export BAP1_WORK TMPDIR PATH="$BAP1_WORK/environments/mariner_env/bin:$PATH"
export RETICULATE_PYTHON="$BAP1_WORK/environments/astra/bin/python" RETICULATE_USE_MANAGED_VENV=no
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 UV_OFFLINE=1 PIP_NO_INDEX=1
project=$(pwd)
folder=verification/chromatin
proof="$project/$folder/restored_grids/${BAP1_GRID_RUN:-run1}"
target=$(mktemp -d "$TMPDIR/grid_check_XXXXXXXX")
echo "Checking 24aa, 24lm and 28r01b in $target"
mkdir -p "$target/R/$folder/fields"
cp --parents "$folder"/{compare_tables,compare_printed,check_24aa_ac,check_24lm,check_28r01b}.R "$target/R"
for link in shared 02_chromatin_signals 22_ubiquitin 24_scale 24_consumers 28_redteam; do
    ln -s "$project/$link" "$target/R/$link"
done
ln -s "$project/../reviews" "$target/reviews"
ln -s "$project/../manifests" "$target/manifests"
cd "$target/R"
for check in check_24aa_ac check_24lm check_28r01b; do
    date -u
    echo "Rscript $folder/$check.R"
    Rscript "$folder/$check.R"
done
cd "$folder"
sha256sum *.R > "$proof/compared_code.sha256"
cp --parents fields/*.tsv *.tsv "$proof"
sha256sum fields/*.tsv *.tsv > "$proof/new_reports.sha256"
cd "$project/$folder"
sha256sum --check "$proof/new_reports.sha256"
date -u

