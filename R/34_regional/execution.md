# 34 · What needs to run again?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/34_regional/execution.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Biological questions](README.md) · [Numerical evidence](../verification/contacts/34.md) · [Software and path settings](../documentation/execution.md)

Start at `research/R`. Each numbered script runs on its own after its inputs exist. The code blocks in this guide are examples of direct calls. They assume the saved input products are already available. Preserve those products if you want to compare a different decision side by side.

## Start with a saved result

The three figures and compressed or plain TSV files can be opened locally. A Mac with R, data.table, ggplot2, patchwork, a Cairo-capable PDF device and DejaVu Sans can rebuild the figures using the saved results. The test runs and visual checks here were on EC2. The figures use the same ten-significant-digit handoff as the original versions.

```sh
Rscript 34_regional/section_34y1_cg_figure.R
Rscript 34_regional/section_34y2_rna_figure.R
Rscript 34_regional/section_34y3_mark_figure.R
```

- [CG plotting values](tables/cg_plot_cells.tsv) and [matched intervals](tables/cg_plot_contrasts.tsv) recreate [the CG figure](figures/cg_axes.pdf). A different H2AK119ub or PC1 cut changes [34g](section_34g_cg_grid.R) and the dependent assignments. The matching groups in [34o1](section_34o1_chromatin_matching.R) use separately selected replicates. Decide whether to change those cuts too.
- [Term gains](tables/rna_plot_terms.tsv), [matched pairs](tables/rna_plot_paired.tsv), [averages](tables/rna_plot_means.tsv), [masked gains](tables/rna_plot_masking.tsv) and [omission ranges](tables/rna_plot_precision.tsv) supply the [RNA figure](figures/rna_axes.pdf).
- [H3K36me2 cells](tables/k36_plot_cells.tsv), [individual pairs](tables/k36_plot_paired.tsv), [trends](tables/k36_plot_means.tsv) and [matched-group interactions](tables/k36_plot_balance.tsv) supply the [context figure](figures/k36_context.pdf).

For interactive inspection the binary tables preserve exact values and row order. For example, open [the 25 kb cohort · EC2 preview](../index.html#file/34_regional/tables/axis25.rds), [the individual libraries · EC2 preview](../index.html#file/34_regional/tables/multi25.rds), [the RNA assignment records · EC2 preview](../index.html#file/34_regional/tables/rna_gene_map.rds) or [the joined context table · EC2 preview](../index.html#file/34_regional/tables/context25.rds) with `readRDS()`. For rank-sensitive work use these objects or the [17-digit export · EC2 preview](../index.html#file/34_regional/tables/axis25_exact.tsv.gz) with a round-trip decimal reader. Rereading ten-digit values and ranking again changes membership.

## Rebuild the 25 kb measurements

1. Recreate [01b](../01_measurements/section_01b_common_cpg.R), [02a](../02_chromatin_signals/section_02a_tracks.R), [02b](../02_chromatin_signals/section_02b_signal_grid.R), [03a and 03b](../03_regions/README.md) and [33a](../33_compartments/section_33a_joint_pc1.R). On EC2 set `BAP1_BINS` to the complete 02b output directory when reading 50 bp signals. These grids are much larger than the reduced 1 kb summaries.
2. Run [34d](section_34d_tile_means.R), [34e](section_34e_region_contrasts.R), [34f](section_34f_amount_and_share.R) and [34g](section_34g_cg_grid.R) in that order. These produce [library metadata](tables/multi25_metadata.tsv), [effects · EC2 preview](../index.html#file/34_regional/tables/multi25_effects.rds), [all clean bins · EC2 preview](../index.html#file/34_regional/tables/axis25.rds) and the [exact eligible coordinates · EC2 preview](../index.html#file/34_regional/tables/axis25_minimal.tsv.gz). Changing the ten-CpG requirement affects the denominator, masks, RNA normalization, group assignment and predictive analyses. Rerun affected consumers in [33](../33_compartments/README.md), [38](../38_gene_contacts/README.md), [45](../45_acquisition/README.md), [46](../46_ring_dna/README.md) and [60](../60_composition/README.md).
3. [34a](section_34a_fragments.R) can run independently after [11a](../11_workbooks/section_11a_releases.R). It needs 14 adult nuclear RNA BAMs, genomic lengths, featureCounts and the library table on EC2. [34a2](section_34a2_assignments.R) is a full separate assignment from the BAMs and their indexes. It is an audit, so the [featureCounts output · EC2 preview](../index.html#file/34_regional/tables/rna_bin_counts.tsv.gz) is the input to [34b](section_34b_normalize.R). **Run 34g before 34b** when regenerating the whole chapter. [34c](section_34c_rna_neighbors.R) then produces local and neighboring signals. Chapters 45 and 46 use the [native arithmetic · EC2 preview](../index.html#file/34_regional/tables/rna25_coverage.rds). The later RNA fits here use the [release-order arithmetic · EC2 preview](../index.html#file/34_regional/tables/rna25_coverage_ordered.rds).
4. The [old complete-case model](section_34h_prior_marks.R) requires the laboratory Biomodal summaries on EC2 and [66t3](../66_noncg/section_66t3_gene_marks.R). It has no role in selecting the 25 kb cohort. For the separate antibody sensitivities run [34i](section_34i_early_identity.R) after [02d–g](../02_chromatin_signals/README.md) and 34e. Run [34j1](section_34j1_recalibrated_heights.R) on EC2 after [24zc](../24_offsets/section_24zc_early_percentiles.R) and [37k1](../37_nuclear/section_37k1_measurement_windows.R), followed by [34j2](section_34j2_recalibrated_effects.R). Keep every label alternative separate.

```sh
Rscript 34_regional/section_34d_tile_means.R
Rscript 34_regional/section_34e_region_contrasts.R
Rscript 34_regional/section_34f_amount_and_share.R
Rscript 34_regional/section_34g_cg_grid.R
Rscript 34_regional/section_34b_normalize.R
Rscript 34_regional/section_34c_rna_neighbors.R
```

## Branches that can start from saved measurements

These models use R and data.table. Read [chromosome_models.R](chromosome_models.R) for the training-only centering, ridge penalty and the direct training-matrix check. The [error calculation](../32_promoters/prediction_error.R) uses the historical NumPy PCG64 engine and resamples complete chromosomes. Numerical ordering, the histogram learner and optimization routines use the installed NumPy, scikit-learn and SciPy through reticulate. For a different computer set `RETICULATE_PYTHON` before starting the session. The [formats reader](../shared/formats.R) documents the EC2 default.

| If you change | Recalculate |
| --- | --- |
| A covariate or model comparison | Start at [34k1](section_34k1_chromosome_prediction.R) with [axis25.rds · EC2 preview](../index.html#file/34_regional/tables/axis25.rds). [34k2](section_34k2_independent_libraries.R) needs [multi25.rds · EC2 preview](../index.html#file/34_regional/tables/multi25.rds). For [34k3](section_34k3_spatial_scale.R) and [34l3](section_34l3_other_chromosomes.R), use [33g3](../33_compartments/section_33g3_trans_profiles.R) for both trans panels. |
| An age or library assignment | Rebuild [34l1](section_34l1_two_ages.R), [34l2](section_34l2_age_prediction.R), [34l3](section_34l3_other_chromosomes.R), [34l4](section_34l4_trans_prediction.R), [34l5](section_34l5_exact_pc1_thresholds.R), [34m1](section_34m1_dna_labels.R) and [34m2](section_34m2_chromatin_labels.R) as affected. The exact boundary comparison uses [33a integer assignments · EC2 preview](../index.html#file/33_compartments/tables/exact_signs.tsv.gz). |
| Pilot site criteria | Run [34n1](section_34n1_pilot_sites.R) on EC2 from [01e](../01_measurements/section_01e_pilot_wgbs.R), [01b](../01_measurements/section_01b_common_cpg.R) and the eight regenerated [66d2](../66_noncg/section_66d2_pilot_sites.R) tracks per chromosome. [34n2](section_34n2_pilot_groups.R) needs just the [saved 25 kb measurements](../index.html#dir/34_regional/tables/pilot25) and 34f. Refresh 34o2, 34s4b, 34t2 and 34v1 and their consumers. |
| Matching covariates | [34o1](section_34o1_chromatin_matching.R) creates weights. [34o2](section_34o2_matched_effects.R) uses them to calculate each effect. The [RNA matching](section_34s4a_match_rna.R) uses the original [six splits · EC2 preview](../index.html#file/34_regional/tables/balance_fits.rds). |
| ATAC definition or padding | Rebuild [34p1](section_34p1_outside_accessible_sites.R) on EC2 from 01b, 02b, 03a and the consensus BED. [34p2](section_34p2_masked_comparisons.R) uses [stored measurements · EC2 preview](../index.html#file/34_regional/tables/atac_mask.rds). The full mask also feeds 34t1 and the downstream RNA and context models. |
| RNA annotation | [34q1](section_34q1_rna_populations.R) joins [10e](../10_rna/section_10e_exon_counts.R), [11](../11_workbooks/README.md) and [32g](../32_promoters/section_32g_promoter_context.R). [34q2](section_34q2_rna_features.R) also needs 34c and 03a. Rebuild [34r1](section_34r1_rna_design.R) before fitting any changed predictor set. |
| RNA predictors | [34r2a](section_34r2a_tree_forecasts.R) fits the two nonlinear panels and saves [all folds](../index.html#dir/34_regional/tables/tree). [34r2b](section_34r2b_tree_scores.R) assembles them. [34r3](section_34r3_rna_adjustment.R) and [34r4](section_34r4_rna_components.R) are independent of those fits. [34r5](section_34r5_annotation_sensitivity.R) contrasts the earlier annotation with the full design. |
| Within-gene controls or paired precision | [34s1](section_34s1_within_gene.R) uses [34q2 · EC2 preview](../index.html#file/34_regional/tables/rna25.rds), [RNA inputs](rna_inputs.R) and 03a. For precision run [34s2](section_34s2_paired_rna.R) and [34s3](section_34s3_rna_precision.R) from the same 14 RNA libraries. Their outputs retain [the moments · EC2 preview](../index.html#file/34_regional/tables/rna_precision_moments.rds) and [every sign combination](tables/rna_precision_relabel.tsv). |
| Matched and trans controls | Run [34s4a](section_34s4a_match_rna.R) followed by [34s4b](section_34s4b_rna_matched_effects.R) for the RNA extension. [34s5](section_34s5_trans_and_rna.R) uses [trans profiles · EC2 preview](../index.html#file/34_regional/tables/trans_axis_profile.rds) from 34l3 with local predictors and recomputes the DNA support. |

## H3K36me2 context

[34t1](section_34t1_non_cg_tracks.R) reads two BigWigs under `repos/new/noncg-combined` and the mm10 FASTA in `work/reference_data`. It needs the full 34p1 mask and uses [66l2](../66_noncg/section_66l2_combined_intervals.R) for the support comparison. Run this stage on EC2. [34t2](section_34t2_joint_mark_ranks.R) independently adds two profiles from [03b tiles](../index.html#dir/03_regions/tiles). Its per-library ranks feed both [34t3](section_34t3_two_histone_models.R) and [34t4](section_34t4_histone_precision.R). [34t5](section_34t5_donor_overlap.R) uses [02c](../02_chromatin_signals/section_02c_k36_identity.R), 03b, 34t2 and 34r1 to repeat the regional analysis under alternative H3K36 and batch choices. The separate gene-level comparison runs [34u1](section_34u1_gene_measurements.R) then [34u2](section_34u2_gene_interactions.R), from [03b · EC2 preview](../index.html#file/03_regions/panels/genes_body.rds), 34d and [66a–f](../66_noncg/README.md).

After [34v1](section_34v1_context_grid.R), the [joined table · EC2 preview](../index.html#file/34_regional/tables/context25.rds) is a starting point for the remaining studies. [34v2](section_34v2_histone_context.R) also reads the [34t2 grid](tables/joint_marks_grid.tsv). [34v3](section_34v3_event_prevalence.R) uses independently specified chromosome draws. [34v4](section_34v4_competing_interactions.R) reads [the RNA terms · EC2 preview](../index.html#file/34_regional/tables/rna_adjust_design.rds). Run [34w1](section_34w1_pc1_in_context.R) before [34w2](section_34w2_library_effects.R), using measurements from 34d and fixed groups from 34v2. [34x1](section_34x1_four_group_matching.R) tests feasibility and [34x2](section_34x2_balanced_interactions.R) calculates effects only where that test passed.

Keep [34u3](historical/section_34u3_gene_precision.R) and [34w3](historical/section_34w3_eligible_gst.R) outside the main run order. They are historical diagnostics. Their input populations are those of 34u2 and 34w2 respectively.
