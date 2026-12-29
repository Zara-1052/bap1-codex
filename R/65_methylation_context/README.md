> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/65_methylation_context/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.


# 65m • Why are most differential calls in gene bodies, CpG shores and shelves?

Start with [the six panels](figures/result4_audit.pdf) and [the figures' inputs](section_65m18_context_figure.R). With sex- and batch-adjusted edgeR, gene bodies, shores and shelves account for **19,882 of 21,044 autosomal 5mCG calls (94.5%)** and **17,609 of 17,933 5hmCG calls (98.2%)**. These are counts of annotation rows. The intervals overlap. A physical change can contribute more than once. Near islands and transcription starts, limited classified depth removes many annotated CpGs from the test altogether.

The [original audit](../../reviews/opus_audit/meth_result4/README.md) revisited a draft claim about six genomic contexts and sex. The [independent review](../../reviews/opus_audit/meth_result4/verify/README.md) questioned how much of the ordering follows from coverage and from the reference set used for sex. Both analyses used the **same eight adult pools** of three mice each. The follow-ups are exploratory.

## Follow one interval

1. [65m01](section_65m01_contexts.R) reads the specific run-5 GENCODE vM25/mm10 BEDs named in [inputs.tsv](tables/inputs.tsv). Start with the two modification tables, then inspect [each context](tables/context_calls.tsv) and [duplicates](tables/duplicate_rows.tsv). Retain BED coordinates for the historical study. The [restored endpoint analysis](../07_regional_counts/README.md) addresses a different question. The lab binomial calls here are supplied. [08](../08_pool_models/README.md) examines gene and peak inference.
2. [65m02](section_65m02_recount.R) uses the [01c per-base counts](../01_measurements/section_01c_counts.R) for the autosomes and queries X and Y directly. A CpG needs mean classified depth at least ten over eight libraries. Within an interval, sum successes and classified counts **before** dividing. An annotation row can overlap another row of the same type. Never collapse the two mark tables by symbol before pairing their intervals. [All count discrepancies · EC2 preview](../index.html#file/65_methylation_context/tables/count_differences.tsv.gz) and [autosomal eligibility](tables/annotated_vs_tested_summary.tsv) are saved.
3. [65m03](section_65m03_pool_models.R) fits 5mCG, 5hmCG and total modified CG in each context. Compare [edgeR and limma](context_models.R) and [the number of usable rows](tables/model_support.tsv). Each mark, model, context and chromosome group has a separate BH family at q < .05. The [compact handoff](section_65m03b_compact_models.R) changes zero signs and zero calls. All nine [gene comparisons](tables/crosscheck_astra_genes.tsv) agree with 08.

```r
source("65_methylation_context/context_inputs.R")
id <- read_meta()$sample_id
genes <- region_counts("genes")
gene_row <- which(genes$name=="Lypla1")
genes[gene_row,c("Chromosome","Start","End","num_contexts","new_sites","mc_delta")]
pool_matrix(genes[gene_row,],"n",id)
mark_fraction(genes[gene_row,],"mc",id)
fits <- readRDS(file.path(tables,"pool_models.rds"))
subset(fits,context=="genes" & row==genes$row[gene_row] & mark=="mc")
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/40_65_methylation_context_README.log)

The laboratory and current assay releases differ. Among all 126,158 tested rows [81 site counts differ](tables/report_coverage.tsv), giving 99.94% agreement. Across all contexts [the 99th percentile absolute effect differences](tables/report_release.tsv) are 0.070 points for 5mCG and 0.050 for 5hmCG. Some individual intervals differ by several points. The count match does not establish identity of the original input release.

## Why the two depth checks disagreed

[65m04](section_65m04_islands_tss.R) independently counts sites from the Tabix exports and reference from FASTA. The verifier used all observations, including unclassified reads, for both selection and denominators. The [two rules](tables/island_tss_testability.tsv) differ at 15 formerly untested islands and 12 untested TSS intervals. All 27 disagreements vanish with the classified denominator. Among 8,724 tested islands the corrected rule uses **98,834 of 602,208 CpGs (16.4%)**. The low fraction of differential calls alone cannot show that methylation hardly changes on the other CpGs.

[65m05](section_65m05_extracted_fractions.R) repeats pool-level tests with [the older three-decimal extracts](tables/extract_alignment.tsv). These fits use the first occurrence of a coordinate. [65m06](section_65m06_classified_depth.R) keeps the corrected verifier design fixed while changing depth. The island 5mCG count changes from 163 to 165 by edgeR and from 200 to 197 by limma. The corresponding TSS count changes from 98 to 95 and from 76 to 79. Inspect [gains and losses of calls](tables/island_impact.tsv) and [sex tests](tables/island_changes.tsv). [65m07](section_65m07_offsets.R) traces the remaining two island calls to the [library size convention](tables/offset_steps.tsv). Using constant offsets yields 164 5mCG and 52 5hmCG calls, as in 65m03.

Keep the failed approaches out of the regular path. [65m05h](historical/section_65m05h_unfiltered_extracts.R) retains the [effect of constant rows](historical/unfiltered_extract_impact.tsv). [65m06h](historical/section_65m06h_design_errors.R) reproduces the missing success intercept and [two repairs](historical/island_design_impact.tsv). [65m06i](historical/section_65m06i_design_diagnosis.R) crosses both count sources with both designs. [The omitted column](historical/design_diagnosis.tsv) accounts for the zero edgeR calls even on the auditor's own counts.

## Coverage, overlap and the reported percentages

- [65m08](section_65m08_called_fractions.R) separates [call fractions by context](tables/context_summary.tsv), the [share of all calls](tables/three_context_share.tsv) and [variation across the four interactions](tables/orthogonal_contrasts.tsv). With a pooled binomial standard error, additional calls can make a small change look precise. Compare this with variation across pools using [the two uncertainty scales](information.R).
- [65m09](section_65m09_coverage_matching.R) fits [a pooled logistic model](call_expectations.R). For 5mCG the ratio of observed to expected lab calls at shores is 1.23 with coverage alone and 1.00 after conditioning on control modification. At shelves the ratio becomes 1.36. See [the expected counts](tables/observed_expected.tsv). The fitted value summarizes this dataset and cannot identify a mechanism.
- [65m10](section_65m10_which_features_overlap.R) distinguishes [overlap and containment](tables/lab_overlap.tsv). Genes overlap 77.0% of called shores but already overlap 70.1% of all tested shores. Outside tested genes, 23.7% of shores are called. The [3,227 overlapping shores and 2,310 overlapping shelves](tables/report_coverage.tsv) include duplicate coordinates. Among duplicate shelves the 72 vs 74 extra 5mCG calls reflect all-chromosome q versus autosomal BH.
- [65m11](section_65m11_decile_ties.R) shows [three near-boundary rows](tables/decile_changes.tsv) with exactly 3,700 classified calls. One transitions between the two file readers. Right-closed integer bins retain all three in decile 7. Context comparisons change with the measurement and the stratum. In [the independent extract comparison](tables/extract_deciles.tsv), 26.8% of gene rows in decile 9 are called versus 20.5% at shores and 19.0% at shelves. A single decile still spans quite different amounts of data.
- **Panel C and the Cre-linked block** in the audit used angular limma values under an edgeR label. Compare [the reproduced label](historical/result4_original_label.pdf), [corrected label](figures/result4_audit.pdf) and [both actual curves](figures/panel_c_models.pdf). Switching estimators moves individual plotted values by up to 3.70 points. At chr8, 30–43 Mb the [shelf estimate](tables/report_cre.tsv) is 33.7% by limma and 39.5% by edgeR. These analyses include the genotype-linked block. See [67](../67_snp_blocks/README.md).

## What can be said about sex?

[65m12](section_65m12_balanced_splits.R) enumerates [all 35 splits](tables/split_design.tsv). Sixteen carry half the genotype contrast. Compare the sex split to the 18 genotype-orthogonal choices or to the four interaction contrasts in [65m13](section_65m13_orthogonal_controls.R). The [sex rank](tables/extract_orthogonal.tsv) is first of 18 for island 5mCG. The same measurements supply every split. The larger rank among all 35 can conceal a small effect. The genotype-mixed splits usually occupy ranks 2–17, with [two TSS 5hmCG exceptions](tables/report_rank.tsv). The [integer threshold check](tables/extract_thresholds.tsv) restores exact ties in the rounded extracts and changes three sex ranks against the interactions. It does not change the RMS comparison.

In [65m14](section_65m14_chromosome_pca.R), chromosome X contributes [18.6% and 23.6% of squared PC2 loadings](tables/pca_loadings.tsv) for 5mCG and 5hmCG. The 5mCG PC2 correlation with sex changes from −0.92 to +0.01 on autosomes. Use [65m15](section_65m15_sex_contrasts.R) for [unmoderated estimates](tables/sex_autosomal_ols.tsv), [13 island hits](tables/cgi_sex_limma_hits.tsv) and [Y coverage](tables/chrY_depth.tsv). The 13 arise from BH within 4,825 variable rows. Ten pass with all tested islands in that family. These results allow modest, model-dependent autosomal differences. The small number of pools limits sensitivity.

The two called Y shelf intervals have different right edges. Their overlap includes the same measured sites. One called island ends 870 bp before the supplied PAR boundary. For Kdm5d the earlier 26–27 female and approximately 4,000–4,500 male **total reads** describe batch 1. [Batch 2](tables/report_Y.tsv) has 32 female and 5,181–5,657 male reads per pool. The separate thresholded classified counts sum to 11 female and 175 male. Read assignment mechanisms remain unresolved.

## GO enrichment and one repeated symbol

[65m16](section_65m16_gene_sets.R) constructs two [sets of symbols · EC2 preview](../index.html#file/65_methylation_context/tables/go_gene_rows.tsv.gz) and [thirteen matched draws · EC2 preview](../index.html#file/65_methylation_context/tables/go_draws.rds). [65m17](section_65m17_biological_processes.R) spells out [membership, term size, hypergeometric probability and multiple testing](biological_process.R). The tested universe reduces 2,749 terms to 732 in the count audit. The [first three control draws](tables/go_summary.tsv) have 3,334–3,498 calls with the default background and zero with tested genes. All [top fifteen terms](tables/go_top_terms.tsv) remain under both tested-universe models.

[65m17b](section_65m17b_a_single_symbol.R) locates the difference between 732 and 731. The [first interval for Aldoa](tables/go_membership_delta.tsv) fails the threshold and the second passes. Allowing any positive interval adds just this gene. [Two terms drop out and one enters](tables/go_term_delta.tsv). [65m19](section_65m19_reporting.R) checks [the archived lab GO table](tables/report_go.tsv). Its 2,709 terms differ from the current all-chromosome fit of 2,742. Both the original gene and background denominators differ. The archive alone cannot identify the responsible annotation version.

## Execution

Use the numbered headers from `research/R`. Run 01 → 02 → 03 → 03b. Then run 04 → 06 → 07 and 05 independently after 01. The order 08 → 09 → 10 → 11 uses 03b and 05. Sections 12–15 need the measured counts in 02 or the original extracts in 01. Run 16 → 17 → 17b after 08, then 18 and 19. Use EC2 with mariner_env for the lab and annotation inputs. For Mac plotting run 18 with cleave-equivalent packages and only [the context table](tables/context_summary.tsv), [decile table](tables/stratified_by_information.tsv), [sample coordinates](tables/pca_columns.tsv) and [split estimates](tables/relabeling_35.tsv). Changing depth affects 02–03b, 04, 06–10, 12, 14–19 and the count histories. Changing only the GO universe affects 17, 17b and 19. See the [comparison ledger](../verification/rna/65_context.md) for exact versions, original model replays and preserved exceptions.

Next, [65p](../65_methylation_panels/README.md) asks how the eligibility rule and the genomic unit affect the gene-body, promoter and MeCP2-GST panels.

