#!/usr/bin/env bash
# verification/chromatin/connected_54b.sh
# Verification only. Run from research/R. Fresh copies of R code
# and documented prerequisites, without old results from either 54 study.
set -euo pipefail
: "${TMPDIR:=/data2/bap1-r/work/chromatin}"
: "${BAP1_WORK:=/data2/codex/work}"
export TMPDIR BAP1_WORK
export PATH="$BAP1_WORK/environments/mariner_env/bin:$PATH"
export RETICULATE_PYTHON="$BAP1_WORK/environments/astra/bin/python"
export RETICULATE_USE_MANAGED_VENV=no UV_OFFLINE=1 PIP_NO_INDEX=1 PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BAP1_WORKERS=2
project=$(pwd)
job=${BAP1_COMPARE_54:-connected1}
receipts="$project/verification/chromatin/54b_reference/$job"
mkdir "$receipts"
target=$(mktemp -d "$TMPDIR/controls_XXXXXXXX")
export XDG_CACHE_HOME="$target/cache"
mkdir -p "$target/R" "$target/reviews/strand_biology"
date -u
echo "Fresh destination $target"
df -h .
cp --parents \
    54_enzyme_controls/*.R 54_biochemical_review/*.R \
    54_biochemical_review/historical/*.R 54_biochemical_review/inputs/*.tsv \
    20_fragments/library_contrasts.R 45_acquisition/{genomic_intervals,trajectories}.R \
    53_sequence/{public_measurements,sequence_preferences,window_groups,word_grid}.R \
    56_direction/selected_sites.R 57_em/strand_model.R \
    62_mixture_critique/strand_arithmetic.R 68_nanopore/nano_inputs.R \
    69_strand_index/converted_words.R shared/{age_effects,dyad_counts,formats,geo_records,intervals,measurements,precision}.R \
    53_sequence/tables/{oxidation,methyltransferases,profiles}.rds \
    56_gabel/tables/{gabel_inputs,workbook_rates}.tsv \
    57_em/tables/{sides,sides_observed}.tsv.gz 57_em/tables/{sides_omissions,side_targets}.rds \
    57_em/figures/{figure_strands,figure_coefficients}.tsv \
    58_evoc/tables/{rates,rates_by_screen,rates_support}.tsv.gz 58_evoc/tables/rate_omissions.rds \
    29_reagents/tables/indexed_records.tsv "$target/R"
(
    cd ../reviews/strand_biology
    cp --parents get_endpoints.log pubmed_queries.tsv web_queries.tsv literature_selection.tsv \
       reading_files.tsv pubmed/{citations.tsv,translations.json} archive/*_{hits.tsv,search.json} \
       references{,_expanded}.log read_{xml,pmc}*.log "$target/reviews/strand_biology"
)
cd "$target/R"
find . ../reviews -type f -print0 | sort -z | xargs -0 sha256sum > "$receipts/inputs.sha256"
test ! -d 54_enzyme_controls/tables && test ! -d 54_biochemical_review/tables
echo "Rscript 54_biochemical_review/section_54b01_reference_material.R"
Rscript 54_biochemical_review/section_54b01_reference_material.R
# 54e expects these filenames beside the review metadata. Supply the
# independently identified lists above in their private paths.
cp 54_biochemical_review/tables/{endpoints,hairpin_files}.tsv ../reviews/strand_biology
for name in 54_enzyme_controls/section_54e*.R \
            54_biochemical_review/section_54b{0[2-9],1[01]}*.R \
            54_biochemical_review/historical/section_54b07h*.R
do
    date -u
    echo "Rscript $name"
    Rscript "$name"
done
# Compare every regenerated table. Use the same PNG and PDF decoder
# for both R plots. The PDF metadata timestamp varies across launches.
find 54_enzyme_controls/tables 54_biochemical_review/tables 54_biochemical_review/historical \
    54_biochemical_review/figures -type f ! -name '*.R' ! -name '*.pdf' -print0 \
    | sort -z | xargs -0 sha256sum > "$receipts/outputs.sha256"
find "$project"/54_enzyme_controls/tables "$project"/54_biochemical_review/{tables,historical,figures} \
    -type f ! -name '*.R' ! -name '*.pdf' -printf '%p\n' | sed "s|^$project/||" | sort > "$receipts/names.txt"
cut -c67- "$receipts/outputs.sha256" | diff - "$receipts/names.txt"
(cd "$project" && sha256sum -c "$receipts/outputs.sha256")
pdf=54_biochemical_review/figures/tet.pdf
pdftoppm -r 150 -singlefile "$pdf" "$target/new"
pdftoppm -r 150 -singlefile "$project/$pdf" "$target/saved"
cmp "$target/new.ppm" "$target/saved.ppm"
sha256sum "$target"/{new,saved}.ppm
wc -l "$receipts"/{inputs,outputs}.sha256
echo "Fresh 54b and 54e products match"
date -u
