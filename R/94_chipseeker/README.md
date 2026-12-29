> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/94_chipseeker/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.


# 94c · Where do the reported chromatin changes occur?

Start with [the category contrasts · EC2 preview](../index.html#file/94_chipseeker/tables/contrasts.tsv.gz) for adult ATAC at `lab_summit` with `tss=1000` and chromosomes 1–19 plus X. Promoters account for **24.1% of called gains**, 10.0% of called losses and 28.9% of peaks below threshold. Whether gains appear promoter-rich depends on the comparison. The [continuous effect](tables/fold_by_category.tsv) also asks a different question. Among all tested ATAC promoter peaks, the mean reported Fold is positive (+0.140) and about one in five have a negative Fold.

These are relative signal changes from the laboratory reports. The panels in the [original review](../../reviews/opus_audit/chipseeker/README.md) refer to 1D, 2D, 3C, S3D and S6D. Their artwork and plotting code were unavailable, so the precise workbook-to-panel link remains unresolved. A generation A file tests summit windows directly. Generation B attaches an annotation window to a full-peak test. The same window can be attached to several peaks. In the tables `invariant` denotes the below-threshold group.

## Which intervals and labels were compared?

1. [94c01](section_94c01_peak_releases.R) reads [seven workbooks, eight earlier reports and four adult text exports](tables/inputs_inventory.tsv). Compare each original row across the [Output, Significant, Upregulated and Downregulated sheets · EC2 preview](../index.html#file/94_chipseeker/tables/sheet_membership.tsv.gz). The [direction table](tables/concentration_signs.tsv) tests signed Fold separately from direct subtraction of group concentrations.
2. [94c02](section_94c02_summit_assignments.R) distinguishes a summit center outside the peak from a window merely extending beyond its edges. Of 75,658 ATAC rows, 3,896 centers lie outside, 4,330 widths differ from 401 bp and 3,732 meet both criteria, giving [4,494 flags](tables/summit_problems.tsv). Of five [adult H3K27ac peaks absent from the workbook](tables/omitted_rows.tsv), three have missing summit coordinates and two on unplaced contigs have recorded summits.
3. [94c03](section_94c03_peak_intervals.R) preserves the center, repairs flagged windows with the full-peak midpoint, uses all midpoints, or retains the full interval. A midpoint replacement is a sensitivity. It cannot locate an unrecorded read-depth maximum. Follow the same zero-based row across [36 combinations](tables/region_sets.tsv), each assigned its own annotation ID. [Eight clipped intervals](tables/clipped_intervals.tsv) came from two chrM rows.
4. [94c04](section_94c04_annotate.R) submits the original mm10 coordinates to ChIPseeker separately for each release and geometry, at ±1 kb and ±3 kb. [94c05](section_94c05_feature_labels.R) links every returned record to its unique submission ID. **Every returned workbook label agrees at ±1 kb**, including the numbered exon and intron strings. Two mitochondrial summit rows received no reannotation. Across all shapes and windows [36 requests](tables/omitted_annotations.tsv) were absent, none on the primary chromosomes. See [agreement](tables/reproduction.tsv) and [the 158 tested combinations](tables/specifications.tsv).
5. [94c06](section_94c06_category_shares.R) counts intervals separately within gains, losses and the remaining tests. [Nine detailed categories · EC2 preview](../index.html#file/94_chipseeker/tables/fractions_fine.tsv.gz) map to [four larger groups · plain TSV](../reading/tables/94_chipseeker/tables/fractions_coarse.tsv). Wilson limits treat peaks as individual observations. [94c07](section_94c07_feature_contrasts.R) distinguishes the share of losses at promoters from the frequency of loss among promoters. Its log odds add 0.5 to each cell. [Genomic intervals · EC2 preview](../index.html#file/94_chipseeker/tables/contrast_omissions.tsv.gz) delete chromosomes, then use 1.96 times the jackknife standard error. The [earlier P12 H2AK119ub file](tables/unsupported.tsv) has six gains and no loss test passing threshold, so loss fractions are undefined.

## Does the interpretation depend on the chosen comparison?

- [94c08](section_94c08_continuous_effects.R) compares the whole distribution of signed Fold with the shares among declared calls. The earlier verification narrative equated Fold to `Conc_mut − Conc_ctrl`. In the seven workbooks 1,541 signs differ, all below threshold. The [effect comparison](tables/concentration_comparison.tsv) shows why the reported Fold must be preserved.
- [94c09](section_94c09_width_adjustment.R) fits a [chromosome-clustered model](clustered_logit.R). H2AK119ub losses include promoters more often than peaks below threshold. At the repaired summit, their [width-adjusted odds ratio](tables/width_adjusted.tsv) is 0.96 with a 95% interval of 0.88–1.04. Width could itself characterize a class of peaks, so this is a conditional comparison. The distal model excludes downstream bases from the positive category. The broad descriptive distal category combines them.
- [94c10](section_94c10_other_annotation.R) uses GENCODE vM25 without ChIPseeker priority. A region may have both a gene overlap and a nearby TSS. The [15 release-specific comparisons](tables/gencode_vM25_check.tsv) use every reported summit in the primary chromosome set.
- [94c11](section_94c11_feature_distances.R) compares the distribution of four categories between peak classes. Adult H3K27me3 losses differ less from the below-threshold distribution than at P12 ([total variation](tables/tv_distance.tsv) 0.092 versus 0.206). Adult losses retain a 9.2-point intron excess. [94c12](section_94c12_cross_age.R) contrasts [individual shares across ages](tables/h3k27me3_cross_age.tsv) with independent errors. Separately deleting the same chromosome from both ages gives [total variation](tables/paired_age_distances.tsv) of 0.081 for losses and 0.199 for gains. These ages contain different animals and tested peak populations.
- [94c13](section_94c13_draft_comparisons.R) connects [13 draft statements](tables/claim_questions.tsv) to [the reported numbers](tables/claims_table.tsv). For H3K27ac it also compares [the combined promoter and intron fraction](tables/combined_locations.tsv). [94c14](section_94c14_robustness.R) distinguishes two notions of reversal. Of 84 main contrasts, 60 have intervals excluding zero. Among 1,428 changes of specification, [102 point estimates change sign](tables/point_reversals.tsv), ten from a resolved reference estimate. None has both intervals excluding zero on opposite sides. [Sixty intervals](tables/robustness_changes.tsv) lose resolution.


## Can the workbook alone recover the evidence?

Open the [comparison figure](figures/promoters_and_composition.pdf). The upper row starts from six [class-specific fractions](tables/plot_promoters.tsv). For example, 2,232 of 9,262 ATAC gains overlap a promoter under the 1 kb rule. The lower row compares [distributions of all four classes](tables/plot_composition.tsv). Empty reference positions indicate within-age comparisons which would compare the reference with itself.

1. [94c15](section_94c15_workbook_distances.R) defines the four features again from the original strings and derives a 3 kb promoter from signed distance alone. [Check the edges before filtering chromosomes](tables/distance_bounds.tsv). No non-promoter lies inside ±1,000 bp. For the [second review](../../reviews/opus_audit/chipseeker/verify/README.md), `start + 200` yielded 2,432 ATAC centers outside the full peak. This equals the midpoint only for a 401 bp window or nearby widths with the same integer midpoint. Among the merged windows, 2,146 flags change when using the actual midpoint. The [combined exclusion mask](tables/centre_rules.tsv) remains identical because it already excludes every non-401 window.
2. [94c16](section_94c16_sampled_peaks.R) draws 3,000 peaks without replacement from each of two adult workbooks. [Every sampled label](tables/sampled_labels.tsv) matches exactly at 1 kb. At 3 kb, category agreement is 91.8% for H2AK119ub and 92.9% for ATAC. The [40,642 earlier H2AK119ub peaks](tables/v2_promoter_counts.tsv) have 1,127 gains and 440 losses at promoters. The log odds ratio for a loss is +0.423.
3. [94c17](section_94c17_independent_contrasts.R) shows every [class count](tables/workbook_counts.tsv), the [reverse conditional proportions](tables/workbook_conditionals.tsv) and the [direct workbook effects](tables/workbook_effects.tsv). The raw log odds ratio for H2AK119ub loss in the newer workbook is +0.23840. Adding one half in each cell, as in 94c07, gives +0.23864. Neither compares losses exclusively to peaks below threshold.
4. [94c18](section_94c18_age_and_distance.R) separates [age comparisons of one share](tables/workbook_age_effects.tsv) with independent errors from [paired-chromosome distances](tables/workbook_distances.tsv). The ATAC promoter gap for gains versus below-threshold peaks persists at −5.30 points with [a 3 kb promoter](tables/wide_promoters.tsv) or −5.21 after excluding the 4,494 flagged windows at 1 kb. The [class-specific counts after the exclusion](tables/retained_atac.tsv) include 8,754 gains.
5. [94c19](section_94c19_workbook_width.R) reuses the logistic calculation on the actual workbook calls. The conditional comparison here is with below-threshold peaks. For H2AK119ub losses the [unadjusted promoter odds ratio](tables/workbook_odds.tsv) is 1.103 (1.012–1.202), changing to 0.958 (0.880–1.043) after adjusting for full-peak width. The secondary analysis used a multiplier of 1.96 for these intervals. [Median widths](tables/width_medians.tsv) retain both the median in bp and the back-transformed median of log widths.

## Which statements need qualification?

- [94c20](section_94c20_export_identities.R) checks all 34 relevant [paired BED exports](tables/bed_matches.tsv). The primary files carry **the literal one-based DiffBind starts**, including 120 repeated gain summits and 40 repeated loss summits in ATAC. The older adult H2AK119ub v3 files carry other test identities. The [separately exported P12 H3K27ac BED](tables/p12_export.tsv) follows BED conventions, yet every one of its 29,282 intervals matches a full peak despite the file name. The [three stored programs](tables/matching_rules.tsv) use different overlap and export rules. These artifacts leave the writer of the historical annotations unresolved. See [65c3](../65_histones/01_runs/section_65c3_appended_summits.R) for comparison with separately tested summits.
- [94c20b](section_94c20b_workbook_omissions.R) connects [the seven complete reports to their workbook rows](tables/assay_exclusions.tsv). Of 255,750 full tests, 269 are absent from the workbooks. There are 263 without a summit and six on [unplaced contigs with recorded summits](tables/unrepresented_tests.tsv). All 255,481 shared rows retain their summit coordinates and call class. Fold values differ by at most 4.93 × 10⁻⁸. The reported 6% loss share for ATAC rounds directly to 5% from either the full set or the workbook. See the two rounding paths in [64b2](../64_atac/tables/table_percentages.tsv).
- [94c21](section_94c21_scope_of_comparison.R) tests the broader statement in the review against [earlier releases and comparable GENCODE flags](tables/wider_comparison.tsv). Nine additional point estimates reverse from a resolved reference, all with alternate intervals crossing zero. Thirty-six additional comparisons lack support. A TSS overlap without feature priority changes the definition of a promoter. The largest [ATAC share movement](tables/atac_share_shifts.tsv) is 1.183 points. The maximum [adult H2AK119ub log odds ratio](tables/ub_odds_range.tsv) is 0.472 for the primary chromosomes and 0.489 for autosomes only.
- [94c21b](section_94c21b_reported_precision.R) distinguishes direct rounding from [rounding an intermediate](tables/rounded_intermediates.tsv). In P12 H3K27ac, adding the displayed shares 15.1% and 63.2% gives 78.3%. Dividing 1,335 promoter or intron gains by all 1,703 gains gives 78.391%, or 78.4% to one place. Five more last-place differences in the second review are also compatible with a second rounding. The calculations and signs are unchanged.
- [94c21c](section_94c21c_promoter_rule.R) inspects the [installed defaults](tables/promoter_method.tsv) and reconstructs every [promoter band](tables/promoter_labels.tsv). The default is ±3 kb. ChIPseeker 1.42.1 reproduces all returned labels at ±1 kb. This does not identify the original laboratory package version. [94c22](section_94c22_promoter_figure.R) draws both comparisons from their saved tables. This is a new explanatory figure.

## How to rerun

Start in `research/R`. The returned TSV files and PDF can be opened on either machine. On the Mac, 94c22 needs `data.table`, `ggplot2`, `patchwork` and Cairo graphics support. To inspect the release or sensitivity comparisons directly, load the corresponding RDS or TSV files with base R. The paths below select existing EC2 software. The GENCODE and original lab inputs require EC2. To preserve the supplied products when recalculating, point `BAP1_ANNOTATION` at a fresh directory below the project root and start at 94c01. With this variable unset, each section uses its saved chapter products.

```bash
cd /data2/codex/research/R
export PATH=/data2/codex/work/environments/mariner_env/bin:"$PATH"
export RETICULATE_PYTHON=/data2/codex/work/environments/astra/bin/python
export R_LIBS_SITE=/data2/codex/work/environments/mariner_env/lib/R/library
export R_LIBS_USER=/data2/codex/work/environments/mariner_env/astra-R
export R_LIBS="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript 94_chipseeker/section_94c01_peak_releases.R
Rscript 94_chipseeker/section_94c02_summit_assignments.R
Rscript 94_chipseeker/section_94c03_peak_intervals.R
Rscript 94_chipseeker/section_94c04_annotate.R
Rscript 94_chipseeker/section_94c05_feature_labels.R
Rscript 94_chipseeker/section_94c06_category_shares.R
Rscript 94_chipseeker/section_94c07_feature_contrasts.R
Rscript 94_chipseeker/section_94c08_continuous_effects.R
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 Rscript 94_chipseeker/section_94c09_width_adjustment.R
Rscript 94_chipseeker/section_94c10_other_annotation.R
Rscript 94_chipseeker/section_94c11_feature_distances.R
Rscript 94_chipseeker/section_94c12_cross_age.R
Rscript 94_chipseeker/section_94c13_draft_comparisons.R
Rscript 94_chipseeker/section_94c14_robustness.R
Rscript 94_chipseeker/section_94c15_workbook_distances.R
Rscript 94_chipseeker/section_94c16_sampled_peaks.R
Rscript 94_chipseeker/section_94c17_independent_contrasts.R
Rscript 94_chipseeker/section_94c18_age_and_distance.R
OPENBLAS_NUM_THREADS=3 OMP_NUM_THREADS=3 Rscript 94_chipseeker/section_94c19_workbook_width.R
Rscript 94_chipseeker/section_94c20_export_identities.R
Rscript 94_chipseeker/section_94c20b_workbook_omissions.R
Rscript 94_chipseeker/section_94c21_scope_of_comparison.R
Rscript 94_chipseeker/section_94c21b_reported_precision.R
Rscript 94_chipseeker/section_94c21c_promoter_rule.R
Rscript 94_chipseeker/section_94c22_promoter_figure.R
```

The optional 94c20b check also reads [65c3's appended rows · EC2 preview](../index.html#file/65_histones/01_runs/tables/appended.rds). The earlier generation does not enter the main workbook result. To change only the promoter distance within the tested grid, choose a different `tss` in 94c22 for panel A and use the corresponding estimates in [94c18](tables/wide_distances.tsv) for the available panel B comparisons. A new distance requires rerunning 94c04 onward and updating the direct-distance checks. [Verification details and logs](../verification/rna/94_chipseeker.md) include every failed attempt and the comparison to the two original narratives.

