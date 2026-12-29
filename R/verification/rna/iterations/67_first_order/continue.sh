#!/bin/bash
# From research/R. This is the exact verification replay on available
# inputs. Every scientific section also runs alone from research/R.
# For a repetition use a fresh SNP_REPLAY_NAME and matching check.
set -euo pipefail
project=$(pwd)
name=${SNP_REPLAY_NAME:-67_connected}
result="$project/verification/rna/iterations/$name"
private="/data2/bap1-r/work/rna"
scratch="$private/$name"
export TMPDIR="$private" PYTHONDONTWRITEBYTECODE=1 XDG_CACHE_HOME="$private/.cache"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export POLARS_MAX_THREADS=1 READR_NUM_THREADS=1 VROOM_THREADS=1 BAP1_WORKERS=2
export R_LIBS_USER="$private/library" R_LIBS_SITE=
export PATH="/data2/codex/work/environments/mariner_env/bin:$PATH"
graph=/home/ubuntu/miniconda3/envs/cleave/bin
set -x
cp 67_snp_blocks/section_67h3_donor_options.R "$scratch/R/67_snp_blocks/"
cd "$scratch/R"
sha256sum 67_snp_blocks/section_67h3_donor_options.R >> "$result/inputs.sha256"
Rscript 67_snp_blocks/section_67h3_donor_options.R
Rscript 67_snp_blocks/section_67o4_gap_coverage.R
date -u
Rscript 67_snp_blocks/section_67q4_measured_regions.R
date -u
Rscript 67_snp_blocks/section_67q5_identity_likelihood.R
date -u
Rscript 67_snp_blocks/section_67q6_comparable_references.R
date -u
Rscript 67_snp_blocks/section_67q7_close_pairs.R
date -u
Rscript 67_snp_blocks/section_67n_atac_indicators.R
date -u
Rscript 67_snp_blocks/section_67n2_atac_contrasts.R
date -u
Rscript 67_snp_blocks/section_67n3_atac_leave_out.R
date -u
Rscript 67_snp_blocks/section_67n4_atac_components.R
date -u
Rscript 67_snp_blocks/section_67n5_atac_distributions.R
date -u
Rscript 67_snp_blocks/section_67n6_peak_support.R
date -u
"$graph/Rscript" 67_snp_blocks/section_67n7_atac_figure.R
date -u
Rscript 67_snp_blocks/section_67o_verifier_sites.R
date -u
Rscript 67_snp_blocks/section_67o2_pileups.R
date -u
Rscript 67_snp_blocks/section_67o3_depth_strata.R
date -u
Rscript 67_snp_blocks/section_67p7_gap_carriers.R
date -u
Rscript 67_snp_blocks/section_67p8_gap_bins.R
date -u
Rscript 67_snp_blocks/section_67p9_region_choice.R
date -u
Rscript 67_snp_blocks/section_67p10_rna_boundaries.R
date -u
"$graph/Rscript" 67_snp_blocks/section_67p11_rna_figure.R
date -u
Rscript 67_snp_blocks/section_67s2_background_counts.R
date -u
Rscript 67_snp_blocks/section_67s3_source_profile.R
date -u
Rscript 67_snp_blocks/section_67r1_fragment_maps.R
date -u
Rscript 67_snp_blocks/section_67r1b_quality.R
date -u
Rscript 67_snp_blocks/section_67r2_mismatch_maps.R
date -u
Rscript 67_snp_blocks/section_67r3_haplotype_runs.R
date -u
Rscript 67_snp_blocks/section_67r3b_shared_support.R
date -u
Rscript 67_snp_blocks/section_67r4_quiet_maps.R
date -u
Rscript 67_snp_blocks/section_67r5_date_consistency.R
date -u
Rscript 67_snp_blocks/section_67r6_background.R
date -u
Rscript 67_snp_blocks/section_67r7_fragment_length.R
date -u
REDTEAM_QUALITY=best_quality Rscript 67_snp_blocks/section_67r4_quiet_maps.R
date -u
REDTEAM_MAP_FOLDER=67_snp_blocks/redteam/best_quality Rscript 67_snp_blocks/section_67r6_background.R
date -u
REDTEAM_MAP_FOLDER=67_snp_blocks/redteam/best_quality Rscript 67_snp_blocks/section_67r7_fragment_length.R
date -u
Rscript 67_snp_blocks/section_67r8_strain_map.R
date -u
Rscript 67_snp_blocks/section_67l5_ub_linkage.R
date -u
echo "Connected chromosome and RNA checks complete"
