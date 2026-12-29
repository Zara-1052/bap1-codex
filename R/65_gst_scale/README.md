# 65gs · What changes when the GST reference scale changes?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/65_gst_scale/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Follow a library from its mapped pairs to the log₂ difference between mutants and controls. A high local count and an increased fraction of all reads need not imply greater absolute binding per neuron. The [original audit](../../reviews/opus_audit/gst_scale/README.md) and [independent review](../../reviews/opus_audit/gst_scale/verify/README.md) ask how much of a change follows from the normalization.

## Three measurement routes

1. [65gs01](section_65gs01_bigwig_bins.R) reads the paired RPKM and percentile-normalized files for [30 libraries and two adult pools](../65_gst_runs/tables/normalization_files.tsv). It reuses [02b](../02_chromatin_signals/section_02b_signal_grid.R) where available. [The compressed dictionaries](../index.html#dir/65_gst_scale/grid) preserve each chromosome separately. [The inventory](tables/grid_inventory.tsv) records source and grid digests. With [these functions](signal_grid.R), inspect any track without loading a second chromosome.
2. [65gs02](section_65gs02_test_regions.R) matches [20,087 genes](tables/scale_genes.tsv) to the minimum-q run-5 5mCG row per symbol. The historical gene end is one base short of the last GTF base. Keep [the earlier gene correction](../65_methylation_panels/README.md) distinct from the one-base conversion of closed DiffBind intervals. Also follow the [three merged peak sets](tables/peak_unions.tsv) and original [window row IDs](tables/bed/win_all_id.sorted.bed).
3. [65gs03](section_65gs03_aligned_reads.R) counts qualifying alignments at MAPQ 30 in a [window matrix · EC2 preview](../index.html#file/65_gst_scale/tables/read_windows.rds), a [gene-body matrix · EC2 preview](../index.html#file/65_gst_scale/tables/read_genes.rds) and [whole unions](tables/read_sets.tsv). Both mates can contribute. Compare with [65ga08](../65_gst_runs/section_65ga08_region_counts.R), which counts a fragment overlap at a peak, but a fragment midpoint in a gene body.

[65gs02b](section_65gs02b_measurement_inputs.R) recovers the samples in the [independent review](../../reviews/opus_audit/gst_scale/verify/README.md). All 30 alignment files enter the window count. Only the 16 adult libraries enter [the gene-body recount](tables/aligned_read_inputs.tsv). The [gene-body signal check](tables/gene_track_inputs.tsv) needs both measurements for each adult library and two pooled BigWigs. The [two source directories contain identical pooled files](../verification/rna/65gs02b_pooled.tsv).

```r
source("65_gst_scale/signal_grid.R")
lib <- gst_libraries()
rpkm <- track_values(lib$track[1],"chr19","norm")
rescaled <- track_values(lib$track[1],"chr19","rnorm")
head(which(rescaled>=1))
i <- head(which(rescaled>=1))
data.frame(start0=(i-1)*50,rpkm=rpkm[i],rescaled=rescaled[i],ratio=rpkm[i]/rescaled[i])
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/37_65_gst_scale_README.log)

## Which samples set a library's 99th percentile?

[65gs04](section_65gs04_bin_membership.R) distinguishes [three different masks](tables/mask_summary.tsv). The 22a chromatin classes identify 26,925,460 readable autosomal bins. The manual exclusions remove 19,987 bins across the autosomes and X, including the bin containing the numeric BED end. A third exclusion tests whether the adult gains themselves help set the percentile. [65gs05](section_65gs05_track_scale.R) estimates the [observed divisor](tables/percentile_factors.tsv) as the median of RPKM divided by percentile signal in bins with rescaled height at least one. [65gs06](section_65gs06_empirical_percentiles.R) recomputes [each candidate grouping](tables/percentile_groupings.tsv) using the union of positive bins within that set of libraries. A bin can contribute a zero to one library while another library includes it in the population.

[65gs07](section_65gs07_exposures.R) relates the tracks to [library depths](tables/size_factors.tsv). The historical background subtracts the sum of regional assignments from all eligible fragments. [Counting each template only once](tables/background_depth.tsv) restores multiple assignments to the outside count. [65gs08](section_65gs08_fixed_windows.R) uses both versions with identical raw peak counts. These models concern the February specification. For the different full-peak August definition see [65gb01–05](../65_gst_runs/README.md). For early genotype effects see [65gy](../65_gst_young/README.md).

## Execution

Use mariner_env from `research/R` unless a script specifies another environment. Run [65ga01–08](../65_gst_runs/README.md) and [22a](../22_ubiquitin/README.md) before regenerating the complete set. Section 65gs01 uses the original EC2 BigWigs and accepts `BAP1_BINS` for the shared 02b grids. 65gs02 needs original run-5 tables and both manual masks. 65gs03 needs original BAMs. The remaining percentile comparisons can use the transferred dictionaries and tables. For 65gs08 use diffbind. `GST_WORKERS` controls simultaneous independent files or fits. See [the verification guide](../verification/rna/65_gst.md) for the comparison records.


## Peaks and gene bodies answer different questions

Start with [65gs18](section_65gs18_scale_figure.R) and [the comparison figure](figures/reference_scale.pdf). The left panel takes the median over genes after averaging within genotype. The right panel counts individual tested windows reaching FDR below 0.05. A minority of windows with large gains can coexist with a lower median at genes.

[65gs10](section_65gs10_peak_provenance.R) tests four proposed adult library sets independently with [paired observations](tables/diffbind_provenance.tsv) and [aligned ends](tables/read_provenance.tsv). July and September make the closest match. The February table provides no per-library counts, so membership in this specific analysis is inferred.

The [14-library DESeq2 recount](tables/deseq_summary.tsv) yields 7,375 gains and 1,318 losses using full library size. [65gs08b](section_65gs08b_model_disagreements.R) compares the labels with the February autosomal table. [The 351 differences · plain TSV](../reading/tables/65_gst_scale/tables/peak_disagreements.tsv) are shifts in whether a window reaches the threshold. None is a reversal between two significant calls. The laboratory and recounted values remain distinct. The [effective count denominator](tables/model_libraries.tsv) is geometrically centered for these fits.

- A denominator defined as the number outside all windows should subtract distinct fragments. The [background correction](tables/scale_switches.tsv) leaves every label unchanged despite a maximum q difference of 0.07764. The first calculation counts a molecule repeatedly if it hits more than one region. The same issue underlies the [independent aligned-end correction](../65_gst_young/tables/union_fragments.tsv) on August regions.
- For the [decimal-interface sensitivity](tables/study_factor_import.tsv), eight multipliers change by a last bit between the estimated factor and its original import. The maximum q difference reaches 0.05586 after local dispersion fitting. No estimated direction or call switches.

### What did the percentile rule do?

[65gs09a](section_65gs09a_native_integrals.R) recomputes the native BigWig arithmetic and the separate [chromosome 1 factor check](tables/bigwig_nf.tsv). [The pooled tracks contain gaps](tables/unreported_spans.tsv), which contribute zero to a complete-region mean. Whole bins and complete widths answer different measurement questions at interval edges. [65gs09b](section_65gs09b_normalization_sets.R) compares the [17 candidate cohort rows](tables/percentile_set_test.tsv), direct [whole-autosome ratios](tables/bigwig_offsets.tsv) and [window-mask alternatives](tables/p99_alternatives.tsv).

All 16 adult percentile tracks have the same p99 of about 9.58 over their joint mask. In the 14-library set two dates share the same biology but the p99 range reaches about 10.32. Using the 16-library mask, the imposed geometric log₂ offsets for July, September and April are −0.094, −0.133 and −0.686. Excluding gain windows reduces the magnitude. [The first independent exclusion](tables/x_peak_influence.tsv) left chrX peaks unmasked, changing the p99 for one July mutant when compared with the complete exclusion. Removing the bin touching a manual BED end is another choice, retained in the `half_open_manual` rows.

### Which samples and bases determine a gene median?

[65gs11a](section_65gs11a_pooled_tracks.R) fits [candidate library means on chromosome 19](tables/pooled_by_bin.tsv) and compares [native gene-body signals](tables/pooled_by_gene.tsv) independently. The eight adult tracks per genotype, including April, best match the provided pools. [65gs11b](section_65gs11b_gene_profiles.R) keeps the [complete original gene table · EC2 preview](../index.html#file/65_gst_scale/tables/genebody_per_gene.tsv.gz), [exact-width summaries](tables/exact_width_summary.tsv) and [per-gene contrasts · EC2 preview](../index.html#file/65_gst_scale/tables/gene_ratios.rds).

| Signal, median log₂ mutant/control | 14 primary adults | All 16 adults |
|---|---:|---:|
| Unique autosomal midpoint share | −0.094 | −0.111 |
| RPKM | −0.101 | −0.123 |
| Percentile track | −0.228 | −0.319 |

These are [restored-end estimates](tables/scale_gene_plot.tsv) using all touched bins for the two track rows. An observation must be positive in both genotype means. [Restoring the final gene base](tables/gene_boundary_changes.tsv) changes 174 gene-by-estimate signs across 32 comparisons without changing finite membership. The largest median shift is 0.000518 log₂ or less. Small aggregate movement does not guarantee the same value for an individual gene.

[65gs02b](section_65gs02b_measurement_inputs.R) recovers the samples in the [independent review](../../reviews/opus_audit/gst_scale/verify/README.md). All 30 alignment files enter the window count. Only the 16 adult libraries enter [the gene-body recount](tables/aligned_read_inputs.tsv). The [gene-body signal check](tables/gene_track_inputs.tsv) needs both measurements for each adult library and two pooled BigWigs. The [two source directories contain identical pooled files](../verification/rna/65gs02b_pooled.tsv).

```r
source("65_gst_scale/signal_grid.R")
x <- read_scale("gene_ratios.rds")
i <- match("Bap1",x$gene)
vapply(x$measurements,function(r) unname(r[i]),0)
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/37_65_gst_scale_README.log)

[65gs11c](section_65gs11c_gene_noise.R) compares [within- and between-genotype variation](tables/noise_ranges.tsv). [65gs11d](section_65gs11d_gene_relabeling.R) enumerates [3,024 assignments · plain TSV](../reading/tables/65_gst_scale/tables/gene_assignments.tsv) preserving the observed counts in each adult batch. The [two-sided fraction](tables/gene_stratified.tsv) is 0.08466 for equally weighted batch medians and 0.03968 after pooling all libraries. These are different estimands. Both are stable after restoring the endpoint. They do not establish an absolute drop in protein occupancy.

[65gs11e](section_65gs11e_neuronal_specificity.R) uses [70h neuronal symbols](../70_purkinje/section_70h_neuronal_sets.R). The [neuronal-minus-other median](tables/neuronal_contrast.tsv) changes sign across adult collections. A factor common to each genotype cancels between the two medians. Applying a separate divisor to each library before averaging can alter the contrast. [The direct test](tables/neuronal_scaling.tsv) changes July by about 0.00206 log₂ and September by 0.00058 before rounding, with negligible effect on the interpretation.

## Where did signal accumulate?

[65gs12](section_65gs12_chromatin_shares.R) assigns each unique q30 fragment midpoint to a [22a control class](../22_ubiquitin/bin_annotations.R). [Library shares](tables/class_shares_libraries.tsv) exclude unreadable bins. The [mutant contrasts](tables/class_shares_effects.tsv) are positive for active and flank classes in all three adult collections. The H3K27me3-only class does not share one direction across dates. The historical approximation subtracts a mean log₂ offset from the share effect. Applying the divisor library by library instead changes no reported class direction.

[65gs13](section_65gs13_heldout_fragments.R) selects 6,755 gain windows in September and tests them in separate collections. In a single library the normalization factor cancels from the ratio of its assignments in those windows to all its assignments. [The adult effects](tables/heldout_contrasts.tsv) are +1.45 in July and +1.64 in April, compared with +0.25 at P12 and +0.055 at P13. Requiring [distinct fragments](tables/heldout_changes.tsv) changes no contrast by 0.0003 log₂ or more. For nonsignificant windows, [aggregating before taking a ratio](tables/ns_aggregate_vs_median.tsv) and reporting the median per-window ratio can yield distinct answers.

[65gs14](section_65gs14_matched_windows.R) uses aligned read ends to make independent selections. Set A uses a Welch p below 0.001 and an absolute mean log₂ difference above 0.5. Set B uses the laboratory call. The later sets C and D use adjusted p below 0.05 and the top 6,755 positive effects. Comparison regions are sampled without replacement within [control abundance strata](tables/matched_strata.tsv). The code makes no nearest-neighbor pairing. [65gs15](section_65gs15_early_permutations.R) compares each set with the assigned controls and enumerates [all 1,512 joint early labelings · plain TSV](../reading/tables/65_gst_scale/tables/enrichment_combined.tsv). The [one-sided tail fractions](tables/young_perm.tsv) for the four matched early contrasts range from 0.0060 to 0.0212. The variants share windows and libraries. The positive shifts are small relative to the adult signal.

[65gs19](section_65gs19_fraction_checks.R) distinguishes a [0.201 log₂ excess](tables/age_fraction_contrast.tsv) in the age-related change of peak fractions from the 2.115-fold ratio of adult-higher call counts. These are different quantities. A measured reference shift cannot establish how many age calls came from biology or enrichment.

## What does the peak-weighted gene value mean?

[65gs16](section_65gs16_weighted_peaks.R) takes all peaks assigned to a symbol and weights them by their positive **log₂** concentration. This differs from both the gene-body coverage above and the linear weighting in [65p02](../65_methylation_panels/section_65p02_peak_assignment.R). Among 21,195 symbols with assigned peaks, 2,052 have a gain, 518 have only losses among changes and 18,625 have no significant peak. The [three quoted medians](tables/sec75_reconstruction.tsv), +0.224, −0.128 and −0.021, concern a restricted set of genes from the old section 59 table.

[65gs16b](section_65gs16b_zero_weights.R) restores the [arithmetic fallback](tables/source_fallback.tsv) omitted by the later verification. Sf3b4 and Kng1 have no positive concentration weight. Their original arithmetic means increase the [nonsignificant class](tables/class_medians.tsv) from 8,309 to 8,311, with no change to any of the three medians. The [alternate universe and weighting comparison](tables/alternative_weights.tsv) keeps these questions separate.

[65gs17](section_65gs17_uniform_shift.R) holds standard errors fixed and rebuilds BH families at 0.01 increments on the log₂ scale. The [model-specific shifts](tables/sec75_tipping.tsv) for gains to cease outnumbering losses range from −0.26 to −0.35. The [independent all-chromosome approximation](tables/lab_shift_grid.tsv) comes closest at −0.24. These offsets are larger in magnitude than the July and September percentile shifts. The April shift is larger still, but April did not contribute to the February call table. [At zero shift](tables/tipping_exclusions.tsv), recomputing BH alone can already change the calls because the full count-fit filters are absent.

## Recomputing only the affected stages

- For a different coverage rule, start with 65ga08 or 65gs03. Refit 65gs08 after changing any count or exposure in 65gs07. Revisit [the recount comparison](section_65gs08b_model_disagreements.R), 65gs12–13 and 65gs16–18.
- For a different percentile cohort or threshold, start at 65gs04–06, then 65gs07–09b. Regenerate the affected scale models and summaries. To repeat the native precision check, run 65gs09a on EC2 before 65gs09b.
- The supplied gene table, masks, widths and raw counts allow 65gs11b–d and 65gs18–19 to run after transfer. Run 65gs11a after 65gs09a. The other input-dependent sections need the laboratory files or EC2 software noted in each header. See [verification](../verification/rna/65_gst.md).

