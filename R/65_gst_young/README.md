# 65gy · Does the genotype difference emerge as the cerebellum matures?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/65_gst_young/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the library plot](figures/age_shares.pdf) and [65gy21](section_65gy21_library_figure.R). Each point at left is one pooled library. The right panel uses variation across replicate libraries. The April adult pair supplies no estimate of that variation on its own.

At the **6,418 adult gains** on autosomes, P13 mutants and controls have almost the same mean log₂ share of GST signal. In September adults the difference is +1.60. The same peaks were selected partly on those adults. An adult pair from a separate collection has a difference of +2.02, while P12 in that collection has +0.065. A library-wide change in enrichment could also alter these shares. This question leads to [the scale analysis](../65_gst_scale/README.md).

## What did the original tests compare?

Start with the [30 library identities and region definitions](../65_gst_runs/README.md). The [original investigation](../../reviews/opus_audit/gst_young/README.md) and [independent checks](../../reviews/opus_audit/gst_young/verify/README.md) were motivated by a broad claim of no change in young neurons. Three zeros or large call counts from different assays cannot alone test that claim.

| Collection | Replicates per genotype | Tested regions, all chromosomes | FDR below 0.05 |
|---|---:|---:|---:|
| P12 | 2 | 164,974 | 0 |
| P13 | 5 | 93,156 | 0 |
| July and September adults, August release | 7 | 36,804 | 8,248 |

[65gy01](section_65gy01_age_regions.R) retains the [actual releases](tables/archived_runs.tsv), assigns autosomal IDs, and constructs 237,715 [connected union regions · EC2 preview](../index.html#file/65_gst_young/tables/regions_union.rds). Trace any [source window · EC2 preview](../index.html#file/65_gst_young/tables/union_links.tsv.gz) before comparing claims. P13 and P12 use recentered windows with median width 401 bp. August uses full adult peaks with median width 1,547 bp and substantially higher counts per peak. [65gy20](section_65gy20_saved_objects.R) extracts the raw peak counts, recorded design, normalization, code paths and [sample identities](tables/object_libraries.tsv) from the two early fitted objects. [65gy20b](section_65gy20b_early_refit.R) fits those same count matrices using measured depth, recomputes the posterior Fold and recreates [the null results](tables/early_calls.tsv). This is a separate check from independent fragment counting below.

### Why the smallest value matters

[The first integer recovery](historical/section_65gy04b_minimum_count.R) assumed the smallest positive normalized value represented one fragment. For S4mut2, S6mut3 and S10mut5 the smallest is **two**. The [first offending count](historical/first_discrepancies.tsv) for S4mut2 was 6.5 under the old scale and is 13 on the corrected scale. Across those columns [110,410 diagnostic entries change](historical/minimum_counts.tsv). The original assertion halted this attempt before exporting a count matrix. All subsequent models used the checked integers. [The two printed tables agree with the reconstruction](../verification/rna/65gy04b.tsv).

## Hold the windows fixed

1. [65ga08](../65_gst_runs/section_65ga08_region_counts.R) counts positive-span pairs touching each region. Reuse those observations in [65gy03](section_65gy03_fixed_tests.R), with the exact [sample filters and models](count_models.R). A DESeq2 zero-only row is dropped. The two edgeR filters depend on different exposures. Read [all tested denominators](tables/summary_calls.tsv) before the [compact call grid](tables/calls_by_design.tsv).
2. A separate [paired-end count](section_65gy02_end_counts.R) uses aligned bases rather than the full insert. [65gy04](section_65gy04_count_agreement.R) checks the [library totals](tables/fc_totals.tsv), recoverable [scale factors](tables/lab_factors.tsv) and [per-library count agreement](tables/fc_comparison.tsv). The P90 S48 mutant alone contributes 220,824 more eligible autosomal templates here. See [S48 and the 17-call gap](../65_gst_runs/README.md#how-much-depends-on-s48).
3. [65gy07](section_65gy07_adult_run_term.R) asks how much of the adult result depends on handling date. With laboratory counts, adding date changes the total from 8,248 to 10,177. Of the former, [8,242 retain their sign and significance](tables/lab_counts_run_term.tsv). The independently counted autosomal comparison uses different denominators. [65gy12](section_65gy12_adult_heterogeneity.R) compares those sets, [individual dates](tables/run_term.tsv) and [dispersion estimates](tables/dispersion_by_design.tsv).
4. With P13 windows and the adult 7-versus-7 sample, the insert model yields 984 calls. [65gy08](section_65gy08_aligned_windows.R) yields [974 or 943](tables/p13win_calls.tsv) with paired-end counts depending on depth. P13 still yields zero. On the larger adult peaks [P13 yields zero again](tables/fc_adult_calls.tsv). P12 yields 45 losses there, even though its own original peak set had no calls.
5. [65gy06](section_65gy06_power.R) repeats the adult analysis with smaller samples. [Every replicate set](tables/power_subsets.tsv) remains identifiable. Of the 20 sampled 5-versus-5, 100 within-September 2-versus-2 and 20 mixed-collection 2-versus-2 sets, [none has zero calls](tables/power_summary.tsv). These are correlated subsets of the same adults. They cannot measure power in the early assay directly.

```r
source("65_gst_runs/input_tables.R")
source("65_gst_young/count_models.R")
adult <- age_fit("adult","adult14")
early <- age_fit("adult","P13_5v5")
head(adult$design)
example <- adult$table$rid[which.min(adult$table$padj)]
adult$table[adult$table$rid==example,]
early$table[early$table$rid==example,]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/38_65_gst_young_README.log)

## Compare the genotype effects directly

[65gy05](section_65gy05_interactions.R) models five collection-specific baselines and genotype differences, with [seven explicit contrasts](interaction_design.R). The [30-library fits](tables/interaction_adult.tsv) compare adult minus young. [65gy09](section_65gy09_aligned_interactions.R) independently models [aligned-end counts](tables/fc_interactions.tsv). Its 20-library coefficient is P13 minus September adult. Its 30-library contrast points the other way. The latter yields 4,599 or 4,338 calls, depending on normalization. Both age and sequencing date differ between those two groups. The [dispersion check](tables/fc_dispersion.tsv) uses all windows, then just the adult gains.

### Look for the effect at selected peaks

[65gy13](section_65gy13_selected_peaks.R) preserves the [five peak sets · EC2 preview](../index.html#file/65_gst_young/tables/adult_peak_sets.rds), including two selected using just September adults. [Log₂ shares · EC2 preview](../index.html#file/65_gst_young/tables/peak_shares.rds) divide assignments by total autosomal fragments or by assignments to adult peaks with FDR above 0.5. The second denominator can move too. Treat these as two biologically distinct comparisons. The [library functions](library_contrasts.R) expose each group, deletion and reassignment.

- [Aggregate changes](tables/effects_aggregate.tsv) carry both intervals. [Deleting chromosomes · plain TSV](../reading/tables/65_gst_young/tables/effects_omissions.tsv) estimates genomic variation at fixed libraries. Welch intervals and [within-date relabeling · plain TSV](../reading/tables/65_gst_young/tables/effects_relabels.tsv) use library replication. The April adult singleton has neither a Welch interval nor a relabeling test. [Direct differences of genotype effects](tables/interaction_aggregate.tsv) use Welch–Satterthwaite degrees of freedom.
- [65gy14](section_65gy14_peak_directions.R) estimates [per-peak slopes](tables/effects_slopes.tsv) over called or all regions. On called sites the slope relative to the adult difference is 0.041 at P13 and 0.111 at P12. [Direction agreement](tables/effects_signs.tsv) also uses a comparator reweighted to the [observed adult-control signal strata](tables/matched_peak_rates.tsv).
- [65gy15](section_65gy15_read_based_effects.R) repeats the aggregate comparisons using [aligned ends](tables/fc_effects.tsv). The [April adult minus P12 interaction](tables/samerun_aggregate.tsv) is +1.96 on the library scale and +1.17 on the peak-relative scale. Each interval excludes zero under both borrowed variance models. The uncertainty depends on applying variation from the larger cohorts to April.
- [65gy16](section_65gy16_unique_pairs.R) uses MAPQ 30 with duplicate endpoints collapsed. The [aggregate effects](tables/dedup_effects.tsv) and [equal-sized comparisons](tables/dedup_calls.tsv) still distinguish September adults from P13.

### Check for dilution and technical alternatives

[65gy17](section_65gy17_masked_reference.R) uses the [historical alignment mask](../04_reference/README.md), [760 sampled windows](tables/alignment_queries.tsv) and [actual peak widths](tables/mask_totals.tsv). All 546,988 sampled first mates avoid spans that are mostly N. The historical autosomal sequence has about 1.11 billion Ns. A background density per visible base therefore differs substantially from one per reference base.

[65gy18](section_65gy18_enrichment.R) estimates dilution of a peak-specific effect by a constant background. In [the original comparison](tables/background_bound.tsv), a P13 upper interval endpoint of +0.154 log₂ becomes +0.251 after subtracting background. The full-genome calculation includes masked bases. [65gy18b](section_65gy18b_corrected_background.R) restores the visible-base denominator for all three target sets. The [P13 upper endpoint](tables/measured_ratios.tsv) becomes +0.439 log₂ on the same insert counts. At the other end of the interval, subtracting background can exhaust estimated specific signal. The P12 lower endpoint for adult-loss regions [now has no finite log ratio](tables/corrected_bounds.tsv).

The [independent paired-end calculation](tables/bound_check.tsv) varies the background and the effective capture width. Across the visible-base variants, the P13 upper bound divided by an adult point estimate ranges from roughly 0.16 to 0.29. Using the measured log shares directly gives 0.076 to 0.10 in the three adult collections at those same peaks. Neither division gives a confidence interval on the ratio. P12 has wider uncertainty and changes appreciably with the denominator.

[65gy17b](section_65gy17b_shared_templates.R) found [10,413 repeated peak assignments](tables/union_fragments.tsv) across 30 aligned-end count sets, including 1,463 repeated gain assignments. The [separate corrections](tables/background_consequences.tsv) use distinct templates outside the peak union, then also inside the gain union. Neither changes the main interpretation.

[65gy10](section_65gy10_library_quality.R) shows [retention of the Bap1 core](tables/bap1_retention.tsv) compared with two 10 kb flanks. The independent [first-read check](tables/first_read_retention.tsv) places all seven early mutants between 0.105 and 0.250 of pooled control odds, compared with 0.818–1.18 in controls. [65gy11](section_65gy11_library_pca.R) tracks each selected region and library in [the PCA](tables/pca_scores.tsv). In P12, only four samples define the axes. [65gy11b](section_65gy11b_balanced_splits.R) enumerates all [six balanced assignments](tables/p12_pc_splits.tsv). Two attain the observed absolute PC1 correlation in each region set. The [P13 peak-count correlations](tables/pca_peak_totals.tsv) are descriptive, especially for PCs inspected after seeing the three large control peak counts.

### Keep the few positive early results visible

[65gy19](section_65gy19_pooled_early_calls.R) places the [48 pooled early calls](tables/young_pooled_calls.tsv) in context. Of these 47 are losses. Restricting to the 33 that touch an adult region, seven coincide with adult losses, compared with 1,749 of 36,346 other tested adult-overlapping regions. [Matching the count distribution](tables/young_pooled_background.tsv) changes the interpretation of TSS enrichment. Eleven of 48 calls cover a TSS, against about 5.3% across other tested regions but 19.5% after matching. The [nearest gene assignments](tables/nearest_candidates.tsv) use the [03a gene starts](../03_regions/section_03a_genes_and_peaks.R) and do not establish targets. This pooled search was exploratory.

## Execution

Use the plain command at the top of each section from `research/R` and the [software guide](../verification/rna/README.md#software). On EC2 run 65gy01 after 65ga01, then 65ga08 after 65ga02 and 65gy01. Run 65gy02 with featureCounts. The 65gy03 and 65gy04 analyses are independent after those inputs. Use R_env for 65gy03, 05–09, 16, 20 and 20b, and mariner_env for the other sections. `GST_AGE_SETS` can limit 65gy03 to one or several of `adult,p13,p12,union`, and `GST_WORKERS` sets the number of simultaneous 65gy06 fits. 65gy12 needs all four model tables and 65gy06. 65gy13 supplies the memberships for 14, 18 and 21. Run 65gy15, 17 and 17b before 18, then 18b. Run 65gy11b after 11. The read, object and genome inputs are EC2 dependencies. The [figure](section_65gy21_library_figure.R) and its [points](tables/library_points.tsv) and [intervals](tables/library_intervals.tsv) can be read independently after transfer. See [verification](../verification/rna/65_gst.md) for source versions, full model checks and remaining limits.

