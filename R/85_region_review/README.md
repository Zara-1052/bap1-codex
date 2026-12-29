# 85r · Why can two measures of CG modification tell different stories?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/85_region_review/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the four profiles](figures/profiles.pdf). The same 85,645 regions appear in both columns, ordered independently. In one column, the largest change in protected CAC coincides with more total modified CG. In the other, movement toward the active compartment in P13 Hi-C coincides with a larger adult 5hmCG share. The changes are mutant minus control. Moving toward the active compartment does not require crossing a compartment boundary.

[85r14](section_85r14_profile_values.R) computes every [point and interval](tables/figure.tsv), including a separate point for each female batch. [85r15](section_85r15_two_profiles.R) redraws the figure on a laptop. Each point represents a **percentile group of 25 kb bins**. The correlations use individual bins. The [first layout](figures/design.pdf) and [intermediate wording](figures/pre_units.pdf) used identical values. The final caption clarifies that PC1 has different units from the percentage-point DNA changes.

## Follow one bin through the measurements

```r
source("85_region_review/regional_measurements.R")
x <- review_design(pilot=TRUE)
i <- which(x$chrom=="chr1" & x$start==3025000L)
x[i,c("chrom","start","end","exact_n","T8","T12","F1_T","F2_T",
      "F_share","emseq_CAC","wgbs_CAC","P13_change")]
read.delim("85_region_review/tables/cg_first_bin.tsv")[1:4, ]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/67_85_region_review_README.log)

The last line shows the neighboring bin at 3,000,000 before masking. [85r01](section_85r01_independent_donors.R) joins [24 donors](tables/donors.tsv) to [the adult pool identities](../45_acquisition/tables/libraries.tsv). The four pilot mice are all male. They are independent of the female evoC animals. The deep EM-seq comparison uses the same tissue donors as evoC. The four possible [pilot differences · EC2 preview](../index.html#file/85_region_review/tables/pilot_contrasts.tsv.gz) reuse mice.

[85r02](section_85r02_count_again.R) independently sums over CpGs after confirming every reference orientation, both age-specific [count arrays](../01_measurements/README.md) and all 32 track entries. The denominator per site and library is total modified plus unmodified. Average site percentages. Within a pool compute the 5hmCG share as 100 H / (M + H), keeping it separate from H and from T, which includes untyped modified calls.

[85r03](section_85r03_direct_CAC.R) uses direct FASTA and BigWig queries at [95 locations](tables/cac_recount.tsv). The earlier review skipped WGBS on chromosomes 10–19 because its decoder could return empty results. [The additional check](tables/cac_extended.tsv) used the UCSC tool from [66d2](../66_noncg/section_66d2_pilot_sites.R) for these 50 bins. Its largest discrepancy was 1.44 × 10⁻⁸ point. The [855 individual differences](tables/cac_pairs.tsv) use only CAC calls shared within each pair. This extends the source check without changing the original pilot measurements.

[85r04](section_85r04_regional_signals.R) re-reads both Hi-C files, weights the chromatin [dates](tables/date_weights.tsv) equally and checks 14 nuclear RNA libraries. Of 87,797 initial bins, 86,553 pass the [mask and coverage rules · EC2 preview](../index.html#file/85_region_review/tables/signal_support.tsv.gz). [85r06](section_85r06_genomic_scale.R) keeps 84,410 bins in 2,270 sufficiently supported megabases for the local and broad [correlations](tables/correlations.tsv). The [strong H3K27me3 contact group](tables/hub_means.tsv) has 427 of 430 windows on the valid DNA grid.

## Test one restricted explanation

Suppose the two DNA responses equal constant multiples of a single regional signal plus offsets and errors. If those errors are uncorrelated with the two ordering measurements, the columns of the resulting cross-correlation matrix must be proportional.

| Predictor | Female total modified CG | Female 5hmCG share |
| --- | ---: | ---: |
| Male pilot EM-seq change in protected CAC | 0.392 | 0.009 |
| P13 compartment change | 0.037 | 0.439 |

[85r08](section_85r08_proportional_change.R) tests proportionality using the product of the diagonal correlations minus the product of the other two. The determinant is +0.172 [0.160, 0.184 over chromosome omissions]. It is positive on every [individual chromosome](tables/response_rank_chrom.tsv). Restricting to ordinary starting DNA levels in the opposite female batch reduces it to +0.087 or +0.084. [All 189 tests](tables/response_rank.tsv) · [Membership · EC2 preview](../index.html#file/85_region_review/tables/populations.tsv.gz). These results challenge constant proportionality. One perturbation can still cause both responses, including through variable sensitivity or cellular composition.

## Separate shared information, selection and curve shape

- [85r05](section_85r05_disjoint_DNA.R) tests disjoint-donor prediction. The two H2AK119ub changes add 0.0266 to female total Q² before including the pilot CAC measurements, and 0.0154 after. [Test losses · plain TSV](../reading/tables/85_region_review/tables/disjoint_blocks.tsv) · [Comparisons](tables/disjoint_predictions.tsv).
- [85r09](section_85r09_RNA_terms.R) separates [10 RNA change terms](tables/RNA_roles.tsv) from 13 other features. [85r10](section_85r10_chromosome_refits.R) independently standardizes using training chromosomes. Adding both PC1 changes improves adult share Q² by 0.0368 without RNA, 0.0383 with levels, and 0.0100 after including changes too. In the female comparison the pilot increment for total is 0.0246. Omitting 3139 from WGBS gives 0.0230 and from both assays 0.0166. [Predictors](tables/variables.tsv) · [Full results](tables/model_gains.tsv).
- [85r11](section_85r11_covariance_by_rank.R) investigates the surprising [Pearson 0.002 versus Spearman 0.192](tables/metric_sensitivity.tsv) for deep CAC and female share. The two tails can cancel the middle in a [linear correlation](tables/quantile_means.tsv). The highest pilot CAC percentile alone contributes −0.029 to the pilot correlation of +0.009.
- [85r12](section_85r12_CAC_curvature.R) estimates [seven knots](tables/training_knots.tsv) without the held chromosome. Allowing both slope and curvature adds 0.0407 to Q² for female share and 0.3579 for total from deep CAC alone. After adjustment these [increments](tables/shape_gains.tsv) fall to 0.0038 and 0.0939.
- [85r13](section_85r13_joint_directions.R) follows the earlier means back to [individual sites · EC2 preview](../index.html#file/85_region_review/tables/sign_membership.tsv.gz). Of 857 top pilot CAC bins, 581 have more total modified CG and a smaller share, and 494 meet both signs separately in both batches. The H fraction itself is lower in 482/857 versus 51,295/84,788 others. Its prevalence ratio of 0.93 [0.86, 1.01] gives no evidence that actual H losses are more frequent. These [directions](tables/signs.tsv) refer to point estimates in bins selected after inspection.

## Exact ties in empty RNA bins

[85r07](section_85r07_empty_RNA_bins.R) reproduces the [34b](../34_regional/section_34b_normalize.R) signed contrast. For a bin with no reads the library size cancels exactly from the normalized prior count. Subtraction at machine precision nevertheless gives −1.14 × 10⁻¹⁵ in [21,997 empty bins · EC2 preview](../index.html#file/85_region_review/tables/empty_rna.tsv.gz). Use the [corrected tie counts](tables/zero_signs.tsv) for direction. This reduces nominal negative RNA changes from 53,544 to 31,547 over the full grid and leaves all RNA ranks unchanged. Three P13 and one adult six-library PC1 means likewise have nonzero signs at an exact integer sum of zero. This check concerns averages, separate from [34l5's threshold audit](../34_regional/section_34l5_exact_pc1_thresholds.R).

[Restoring the ties · EC2 preview](../index.html#file/85_region_review/tables/ties.rds) changes none of the reported [determinant decisions](tables/rank_zero_changes.tsv), [228 ridge decisions](tables/ridge_zero_changes.tsv) or [curvature decisions](tables/shape_zero_changes.tsv). Largest ridge gain shift 2.23 × 10⁻¹⁶. The earlier signed values remain in 80f and are used only for reproducing the historical estimates in this comparison. [Corrected model gains](tables/corrected_model_gains.tsv) and [chromosome losses](tables/corrected_refit_chrom.tsv).

## Execution and chronology

Run from `research/R`. The [85r01](section_85r01_independent_donors.R) input grid requires [34n1](../34_regional/section_34n1_pilot_sites.R), [66f4](../66_noncg/section_66f4_library_tests.R) and [80f](../80_discordance/README.md). Regenerate 02–04 on EC2. The later sections use the [ordered 80e fit inputs](../80_discordance/README.md), the 80g predictor sets and 85r01. Section 06 also needs [26c](../26_background/section_26c_quiet_maps.R) and [39g2](../39_contact_reviews/section_39g2_distance_panels.R). Run 07 after 04, then 08–12. Run 13 and 14 after 11, then 15 after 14. For the short Mac route open the estimates and run 15 alone. [Execution notes](../documentation/execution.md) · [Verification](../verification/external/README.md#regional-review).

The [initial question](../../reviews/synthesis_region_check/logs/plan_initial.md.source) preceded the [model refinements](../../reviews/synthesis_region_check/logs/plan_models.md.source), [curvature check](../../reviews/synthesis_region_check/logs/plan_shape.md.source) and [subsequent joint counts](../../reviews/synthesis_region_check/plan.md). The work uses no new animals.
