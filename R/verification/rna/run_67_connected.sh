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
test ! -e "$result"
test ! -e "$scratch"
mkdir "$result" "$scratch"
mkdir -p "$scratch/R/67_snp_blocks"
export TMPDIR="$private" PYTHONDONTWRITEBYTECODE=1 XDG_CACHE_HOME="$private/.cache"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export POLARS_MAX_THREADS=1 READR_NUM_THREADS=1 VROOM_THREADS=1 BAP1_WORKERS=3
export R_LIBS_USER="$private/library" R_LIBS_SITE=
export PATH="/data2/codex/work/environments/mariner_env/bin:$PATH"
graph=/home/ubuntu/miniconda3/envs/cleave/bin
# Only this scratch directory contains links. All result files reside
# under research/R and there are no references back to scratch.
ln -s "$project/../reviews" "$scratch/reviews"
for chapter in shared 07_regional_counts 10_rna 11_workbooks 12_splicing 20_fragments 22_ubiquitin 25_ring1b 26_background 28_spike 63_chromatin_identity; do
  ln -s "$project/$chapter" "$scratch/R/$chapter"
done
cp 67_snp_blocks/*.R 67_snp_blocks/*.cpp "$scratch/R/67_snp_blocks/"
for folder in alleles_from_candidates alleles_from_summary earlier figures from_scores genome pileup redteam regional strain tables; do
  mkdir "$result/$folder"
  ln -s "$result/$folder" "$scratch/R/67_snp_blocks/$folder"
done
cd "$scratch/R"
sha256sum 67_snp_blocks/*.R 67_snp_blocks/*.cpp > "$result/inputs.sha256"
df -h "$result"
set -x
date -u
Rscript 67_snp_blocks/section_67a_reference_files.R
cp 67_snp_blocks/mgp_files.tsv "$result/mgp_files.tsv"
date -u
Rscript 67_snp_blocks/section_67b_libraries.R
date -u
Rscript 67_snp_blocks/section_67c_unmapped_reads.R
date -u
Rscript 67_snp_blocks/section_67e_retained_positions.R
date -u
Rscript 67_snp_blocks/section_67e2_pileup.R
date -u
Rscript 67_snp_blocks/section_67g2_retained_scores.R
date -u
Rscript 67_snp_blocks/section_67h_animals.R
date -u
Rscript 67_snp_blocks/section_67h2_thresholds.R
date -u
Rscript 67_snp_blocks/section_67h3_donor_options.R
date -u
Rscript 67_snp_blocks/section_67i_genotype_scan.R
date -u
Rscript 67_snp_blocks/section_67j_intervals.R
date -u
Rscript 67_snp_blocks/section_67j2_rna_enrichment.R
date -u
Rscript 67_snp_blocks/section_67j3_ub_peak_sets.R
date -u
Rscript 67_snp_blocks/section_67j5_peak_resampling.R
date -u
SNP_ANALYSIS=67_snp_blocks/earlier/all_union Rscript 67_snp_blocks/section_67i_genotype_scan.R
date -u
SNP_ANALYSIS=67_snp_blocks/earlier/all_union Rscript 67_snp_blocks/section_67j_intervals.R
date -u
SNP_ANALYSIS=67_snp_blocks/earlier/all_union Rscript 67_snp_blocks/section_67j2_rna_enrichment.R
date -u
SNP_ANALYSIS=67_snp_blocks/earlier/all_union Rscript 67_snp_blocks/section_67j3_ub_peak_sets.R
date -u
Rscript 67_snp_blocks/section_67p2_regional_calls.R
date -u
Rscript 67_snp_blocks/section_67o4_gap_coverage.R
date -u
Rscript 67_snp_blocks/section_67p3_animal_tables.R
date -u
Rscript 67_snp_blocks/section_67p4_call_agreement.R
date -u
Rscript 67_snp_blocks/section_67p5_atac_flanks.R
date -u
Rscript 67_snp_blocks/section_67j4_ub_libraries.R
date -u
Rscript 67_snp_blocks/section_67k_boundary_check.R
date -u
Rscript 67_snp_blocks/section_67k2_boundary_effect.R
date -u
Rscript 67_snp_blocks/section_67k3_carrier_controls.R
date -u
Rscript 67_snp_blocks/section_67k4_candidate_sites.R
date -u
Rscript 67_snp_blocks/section_67k5_rna_bounds.R
date -u
Rscript 67_snp_blocks/section_67k6_panel_alleles.R
date -u
Rscript 67_snp_blocks/section_67k7_recover_reads.R
date -u
Rscript 67_snp_blocks/section_67k8_allelic_balance.R
date -u
ASE_INPUT=67_snp_blocks/alleles_from_candidates Rscript 67_snp_blocks/section_67k8_allelic_balance.R
date -u
Rscript 67_snp_blocks/section_67k9_predict_rna.R
date -u
Rscript 67_snp_blocks/section_67k10_selection_effect.R
date -u
Rscript 67_snp_blocks/section_67k11_observation_units.R
date -u
Rscript 67_snp_blocks/section_67k12_mask_and_depth.R
date -u
Rscript 67_snp_blocks/section_67k13_span_bounds.R
date -u
"$graph/Rscript" 67_snp_blocks/section_67l_dosage_image.R
date -u
Rscript 67_snp_blocks/section_67l2_ring_break.R
date -u
Rscript 67_snp_blocks/section_67l3_focus_regions.R
date -u
Rscript 67_snp_blocks/section_67l4_gene_families.R
date -u
Rscript 67_snp_blocks/section_67l6_extent.R
date -u
Rscript 67_snp_blocks/section_67l7_carrier_cases.R
date -u
Rscript 67_snp_blocks/section_67m2_flanking_alleles.R
date -u
Rscript 67_snp_blocks/section_67m3_background.R
date -u
Rscript 67_snp_blocks/section_67m4_bap1_power.R
date -u
Rscript 67_snp_blocks/section_67m5_local_resolution.R
date -u
Rscript 67_snp_blocks/section_67q_genome_calls.R
date -u
Rscript 67_snp_blocks/section_67q2_genetic_distance.R
date -u
Rscript 67_snp_blocks/section_67q3_genome_scan.R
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
