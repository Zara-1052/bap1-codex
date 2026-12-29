# 32 · Do a promoter's measured contacts help predict its RNA response?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/32_promoters/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Two analyses answer different questions. The first starts with the lab's 5 kb contact maps and eligible regulatory regions before thresholding any enhancer–gene links. The second audits a historical activity-by-contact (ABC) score among links the lab had already selected. [Study methods](../../investigations/contacts/hic_methods.md) · [Historical ABC comparison](../../investigations/contacts/abc.md) · [Reproduction evidence](../verification/contacts/32.md)

## Follow one gene and a contact

Run from `research/R` with the saved tables. This example uses Kirrel3, a gene that also appears in the [within-gene comparison](../38_gene_contacts/README.md). The same chromosome carries several promoters, so use the gene symbol to select the correct row of the matrix.

```r
library(data.table)
source("32_promoters/promoter_profiles.R")
folder <- "32_promoters/tables"
g <- readRDS(file.path(folder, "annotated_genes.rds"))
one <- g[name == "Kirrel3"]
one[, .(chrom, tss, strand, tbin, local_n, adult_mean, adult_lfc, primary)]
maps <- read_promoter_profiles(file.path(folder, "contacts"), "adult", "vc", 3, one$chrom)
maps["Kirrel3", c("-6", "6"), ]
b <- readRDS(file.path(folder, "bins.rds"))
b[chrom == one$chrom & bin %in% (one$tbin + c(-6, 6)),
  .(start, end, reg_n, reg_act_wt, reg_act_ko, prom_n)]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/14_32_promoters_README.log)

The signed offsets are genomic. Six bins correspond to 30 kb. Each cell is observed divided by expected at that separation. A zero indicates no observed contacts among usable bins. A missing cell indicates a failed eligibility check. The three-by-three value averages nine separately normalized cells and requires all neighboring rows on both axes to pass. Control and mutant each have three libraries.

## From measured contacts to a prediction

1. [32a](section_32a_balance.R) estimates cis visibility. [32b](section_32b_maps.R) reads all upper-triangular raw counts including zero-filled short-range bands. [32c](section_32c_map_checks.R) compares native counts at the [30](../30_loops/README.md) loop coordinates. [32d](section_32d_marginals.R) shows why the native ICE factors divide counts. The contact weights in [37](../37_nuclear/README.md) use a separate whole-genome fit.
2. [32e](section_32e_peak_windows.R) and [32f](section_32f_candidates.R) retain complete peak spans, transcription start sites (TSSs), control and mutant candidate activity, and the two workbook RNA comparisons. ABC uses the BED left boundary on the plus strand and the right boundary on the minus strand. Direct transcribed-base analyses use the final included base on the minus strand. The [gene counts](tables/gene_flow.tsv) go from 28,217 shared genes to 10,409 autosomal coding genes observed in adult RNA with an unambiguous GENCODE vM25 locus, a clean ±7.5 kb promoter neighborhood, no Cre-region gene overlap and baseMean at least 20. Inspect [unresolved matches · plain TSV](../reading/tables/32_promoters/tables/unmatched_genes.tsv) before restricting to this population.
3. [32g](section_32g_promoter_context.R) assigns peaks to promoters, gene bodies and contact bins. Distances under 20 kb are local. [32h](section_32h_promoter_weights.R) makes age-specific masks, then [32i](section_32i_distance_profiles.R) estimates [distance decay · EC2 preview](../index.html#file/32_promoters/tables/expected_5kb.tsv.gz) with every usable pair in the denominator. [32i2](section_32i2_test_profiles.R) records [direct pixel checks · EC2 preview](../index.html#file/32_promoters/tables/probe_5kb.tsv.gz).
4. [32j](section_32j_promoter_features.R) separates linear distance, preferential contact and changes in contact. Open [the five-kilobase weighting calculation](promoter_features.R). The linear weight is four divided by the absolute bin offset. A candidate twice as far away gets half the weight. The measured contact adds an observed/expected multiplier. A separate summary of bins without candidates tests whether a broad activity-independent shift explains an apparent contact effect. The [eligibility table](tables/feature_eligibility.tsv) separates genes with testable candidates from genes meeting the primary contact filter.
5. [32k](section_32k_rna_prediction.R) uses 10,324 primary genes with at least half the possible offsets available and at least one nonpromoter candidate. A whole chromosome is held out of training before fitting its predictions. Read [one prediction per gene · EC2 preview](../index.html#file/32_promoters/tables/models/predictions_main_full_ridge.tsv.gz), [accuracy](tables/models/model_main_full_ridge.tsv), [model differences](tables/models/improvement_main_full_ridge.tsv) and [chromosome errors](tables/models/chromosomes_main_full_ridge.tsv). The pilot omits chromosomes 2, 5, 10, 14 and 19. A separate reserved test predicts all five together. The complete test omits each chromosome in turn. The independent unit resampled for the interval is a chromosome, with trained models fixed. These limits cannot quantify animal-to-animal variability.
6. [32l](section_32l_candidate_tests.R) revisits activity, distance and location restrictions, both contact widths and early, raw and ICE measurements. It reports how many genes have a candidate under each restriction. The full comparison [preserves the same eligible genes](tables/models/sensitivity_general_full.tsv) when the restricted feature is absent. Different normalization or age masks require a [common subset](tables/models/sensitivity_ice_full.tsv).

The full ridge comparison explains 45.61% of held-out RNA variance with the promoter variables. Linear candidate activity increases this to 47.85%. Measured preference adds 0.204 percentage points of variance. After adding gene-body marks, compartments and quiet-bin contacts, the combined contribution of preference and contact change is 0.154 percentage points, with a chromosome interval spanning zero. These continuous contrasts do not establish causal enhancer assignments.

## Is contact stronger in the direction of transcription?

[32m](section_32m_mirrored_contacts.R) aligns both strands. Each gene needs at least three valid matched distances, with the forward 5 or 15 kb partner fully inside the gene. In the adult ICE three-by-three analysis, 2,261 of 3,097 genes show greater mean contact toward the body. Among genes whose partners in both directions avoid candidate midpoints and transcript-start neighborhoods, the count is 817 of 1,031. [Orientation scores · EC2 preview](../index.html#file/32_promoters/tables/orientation_genes.tsv.gz) · [Strands and alternate normalizations](tables/orientation_summary.tsv)

The RNA correlation of the contact change is 0.304 on the body side and 0.035 on the upstream side in that restricted subset. [32n1](section_32n1_inside_outside.R) first distinguishes candidate activity inside and outside a gene without changing the distances. [32n2](section_32n2_orientation_context.R) retains 1,028 genes after joining gene-body measurements and requiring ten common CpGs. Adding the directional contact change to the full DNA and chromatin predictor set slightly worsens held-out accuracy. [Incremental estimates](tables/orientation_adjust_gains.tsv) · [Residual correlations](tables/orientation_adjust_residual.tsv)

[32q](section_32q_orientation_intervals.R) keeps each gene's original tied rank when resampling whole chromosomes. In the subset with quiet partners the RNA correlation differs by +0.269 between the two sides, with a [5,000-draw chromosome interval](tables/orientation_intervals.tsv) of +0.169 to +0.369. This comparison gives each side the same chromosome weights. It does not refit the ranks in each draw.

## Why did some selected ABC links reverse?

[32o1](section_32o1_abc_eligibility.R) recovers the original 179,709 links selected at an ABC score of at least 0.02 in either condition. For 14,457 pairs the other condition had been filled with zeros after a promoter eligibility filter. Each matched exactly one companion row with a promoter activity quantile below 0.30. The underlying expression field in the two ABC gene tables was empty, so this gate came from chromatin. The corrected table retains the original link population, including sex-chromosome records and loci excluded from the upstream promoter model.

- [32o2](section_32o2_abc_components.R) separates the activity and adjusted-contact terms. Among 13,749 genes with RNA, the rank correlation between RNA and the sum of product changes moves from 0.343 to 0.360. Using distance alone to weight activity change in these same selected links gives 0.350. Contact already influenced selection. [All comparisons](tables/abc/abc_components.tsv) · [Changed genes](tables/abc/abc_sign_changes.tsv)
- [32o3](section_32o3_abc_thresholds.R) reconstructs both genotype values and applies the strict 0.01 change cutoff at the printed precision. Of the 14,457 restored pairs, 6,301 drop to or below the cutoff and 2,258 cross to the opposite side above it. Three more original records were printed at the boundary. Self-promoter agreement with the power law can identify possible replacement values, with chance coincidences possible. [Transition counts](tables/abc/abc_threshold_transition.tsv) · [Repaired links · EC2 preview](../index.html#file/32_promoters/tables/abc/abc_restored_all.tsv.gz)
- [32o4](section_32o4_selection_audit.R) compares the retained thresholded products to the Step 6 selection. Those products omit other promoters and include some below-gate targets. The two complete original eligibility-filtered prediction files are absent. [Records that can be matched directly](tables/abc/selection_identity.tsv)
- [32p1](section_32p1_top_link.R) repeats the review's largest absolute normalized change assignment. The winning coordinates change in 212 genes, but the joint screen changes in none. [All gene winners · EC2 preview](../index.html#file/32_promoters/tables/abc/top_changes.tsv.gz) · [RNA associations](tables/abc/rna.tsv)
- [32p2](section_32p2_element_ubiquitin.R) shows why using the first activity value for a repeated element could change its direction. The repair removes target-dependent differences at 8,195 elements. Of those matched to H2AK119ub peaks, 1,265 change the activity sign. Correcting the one-base BED overlap convention changes no winning peak in this sample. [Matched elements · EC2 preview](../index.html#file/32_promoters/tables/abc/elements.tsv.gz) · [All overlap variants](tables/abc/activity.tsv)

## Running the chapter

Run from `research/R` using the command in each header. Use EC2 for 32a–i and 32o–p, with the original lab inputs, hictk 2.2.0 and the designated Python decoder environment. The [execution notes](../documentation/execution.md) describe these dependencies. Sections 32e and 32g read [31a and 31b](../31_panels/README.md). Section 32n2 additionally needs [03b](../03_regions/section_03b_measure_intervals.R). The main 32k and alternative 32l models can run from the stored [predictor tables](../index.html#dir/32_promoters/tables/contacts) and require NumPy for the chromosome draws and scikit-learn for histogram boosting. The ABC branch starts independently at 32f and 32o1.

## What if the native factor had been applied directly?

The [earlier sign check](historical/section_32r_initial_ice.R) tests the draft assumption that the ICE factor should fall with coverage. In the adult first control, the correlation is +0.963. All twelve measurements reject the draft criterion. On the three test chromosomes of that control the average marginal coefficient of variation is 0.248 for raw counts, 0.521 after multiplication and 0.00000214 after division. [Each library](historical/ice_convention.tsv) · [Reproduction details](../verification/contacts/32.md).
