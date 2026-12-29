# 11  Which historical RNA comparison is supported?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/11_workbooks/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The early TAD workbook matches the deposited cohort. The alternate workbook uses old mutant 6 in place of mutant 3. Both versions are retained. See the [full early matches](tables/p12_workbook_salmon_library_matches.tsv) and [all ten-library assignments](tables/p12_partial_fingerprint_10_libraries.tsv). Shared sample counts at the same gene agree exactly after recovering their separate normalization grids. The differing feature lists and one changed library still affect the fitted results.

## Identifying the columns

| Open | Decision | Inspect |
|---|---|---|
| [11a](section_11a_releases.R) | Check numerator, denominator, integer grid and selected candidates for each original workbook. | [Audit](tables/workbook_audit.tsv), [shared grids](tables/workbook_inferred_integer_overlap.tsv), [same-sample ratios](tables/p12_shared_library_audit.tsv) |
| [11b](section_11b_stable_ids.R) | Distinguish IDs, exact symbols, unique aliases and competing mappings. | [Initial](tables/workbook_gene_label_annotation.tsv), [updated](tables/workbook_gene_label_annotation_updated_symbols.tsv), [missing high-expression genes](tables/adult_workbook_high_expression_missing_genes.tsv) |
| [11c](section_11c_library_identity.R) | Remove gene means within each genotype, correlate high-abundance residual profiles and test matches in both directions. | [Genomic matches](tables/adult_workbook_te_library_matches.tsv), [Salmon check](tables/adult_workbook_salmon_library_matches.tsv), [RNA sex checks](tables/public_salmon_rna_sex_checks.tsv) |
| [11d](section_11d_partial_matches.R) | Recover the original depth, sex and partial-fingerprint evidence in chronological order. | [Depth alone](tables/p12_mutant_depth_assignment_heuristic.tsv), [sex constraint](tables/p12_sex_constrained_depth_assignments.tsv), [first three](tables/p12_partial_fingerprint_3_libraries.tsv) |
| [11e](section_11e_visible_genes.R) | Fit released-row sensitivities with alternate early samples. | [TAD interaction](tables/p12_tads_recovered_joint_genotype_age_interaction.tsv), [alternate interaction](tables/p12_early_modality_recovered_joint_genotype_age_interaction.tsv) |

**Why retain both sex checks?** The original Salmon four-Y-gene median called two early female samples male. Eif2s3y and Ddx3y alone were low in both, alongside high Xist. Requiring agreement with Xist restores 24 of 24 metadata matches. The lab workbooks use their own count threshold. The alternate mutant has no established deposited age. Only the early TAD version supports the recovered age adjustment.

The [adult release coverage](tables/adult_workbook_release_coverage.tsv) shows 8,025 of 24,047 modeled genomic-count genes without a mapped workbook entry. At baseMean ≥100 the omission count is 621. Two absent genes, Scarna10 and Gm28967, tie at exactly 407.209373533438. R and pandas printed these two in different orders. The [keyed check](../logs/rna/check_11ab.2.log) confirms both gene values and the full descending series. Do not interpret a missing workbook label as zero expression.

## Reconsidering the age claim

[Open the age figure](figures/11g_rna_comparison.pdf). Under standard filtering, early samples yield 1,099 adjusted q < .05 hits and adults yield 1,543. Each of the 21 equal-size adult subsets has fewer hits than the early group. Once the test asks whether the absolute change exceeds 1.5-fold, all 21 exceed the early result. [Call summary](tables/call_summary.tsv) · [10f fits](../10_rna/section_10f_equal_samples.R).

In [11f](section_11f_shared_changes.R), each genotype contrast compares animals sharing age, sex and collection dates. Only groups with both genotypes enter. To measure recurring direction and magnitude, multiply contrasts from different groups at each gene and average the products. The early 5 + 5 cohort supplies three eligible groups, the adult 7 + 7 cohort supplies five. On 10,333 common genes, the mean product rises from 0.0299 to 0.0685 squared log2 units. The difference is 0.0386 [0.0248, 0.0524] under chromosome omission. The animals stay fixed in that interval. A negative estimate of interaction energy can occur with heterogeneous groups. Treat it as a descriptive statistic. [Group identities](tables/strata.tsv) · [Products](tables/cross_products.tsv) · [All pairs](tables/cross_strata.tsv) · [Group omissions](tables/stratum_influence.tsv).

[11g](section_11g_age_figure.R) summarizes calls, [direct interactions](tables/interactions.tsv) and the plot data. The adjusted joint fit flags 398 of 17,692 genes with finite q. Of those, 279 have larger absolute estimates in adults. Selecting genes by the interaction encourages opposing signs, so the 212 opposite estimates alone cannot establish reversals.

## Rerunning

From `research/R`, run the plain commands in the headers. Use mariner_env for 11a, R_env for 11e and cleave for the rest. The [RNA notes](../verification/rna/README.md) give executable locations. 11a needs the original EC2 workbooks and 10e candidate list. 11b also needs the saved NCBI mouse gene_info. 11c–e can start on a Mac from the preceding tables, 10a,c–e and the original study logs. 11f needs mm10 masks and 10f common IDs. 11g can redraw from the saved tables. [Original study](../../investigations/rna/REPORT.md) · [Review](../../reviews/final/rna/README.md) · [Mapping checks](../verification/rna/11cd.tsv) · [Model checks](../verification/rna/11e.tsv) · [Product checks](../verification/rna/11fg.tsv).

## Independent adult-read sensitivity

[10b](../10_rna/section_10b_reads.R) also supplied an independent adult quantification. Its [age figure](../10_rna/requantified/age/figures/11g_rna_comparison.pdf) retains the same workbook matching and mouse assignments. For the 10,333 common genes the adult mean cross-product of distinct normalized RNA shifts changed from 0.06847 to 0.06707 squared log2 units. The early value stayed near 0.02986, and the workbook values were unchanged. [Paired estimates](../verification/rna/requantified/paired_age_figure_intervals.tsv) · [Individual group pairs](../verification/rna/requantified/paired_cross_strata.tsv) · [Stage-by-genotype changes](../verification/rna/requantified/paired_interactions.tsv).

[11g2](section_11g2_initial_plot.R) redraws the [two versions of panel C](figures/11g2_panel_versions.pdf) using their original offsets and axis limits. [Point coordinates](tables/panel_versions_points.tsv) and [intervals](tables/panel_versions_intervals.tsv) retain the same 26 stratum pairs and four means. The original label was clarified to identify the age and sex adjustment. [Version check](../verification/rna/11g2.tsv).
