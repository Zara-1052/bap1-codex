# 10  Which genes change in cerebellar nuclear RNA?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/10_rna/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with the [age-specific candidate plot](figures/10d_genotype.pdf) and [the 16 rows behind it](tables/salmon_age_candidate_intervals.tsv). The unit is one mouse per library. The deposited cohort has ten P11–12 animals and fourteen P50–126 animals. Each age group is balanced for genotype. Age, sex and collection dates still matter. The `p12` file label includes P11.

**Dnmt1 increases at both ages** in the adjusted transcriptome models. The estimates are +0.361 and +0.316 log2 units, with BH q of .00380 and .00388. In the [joint common-effect model](tables/salmon_joint_adjusted_common_genotype.tsv), Dnmt1 is +0.331 [0.224, 0.439]. That model assumes a common shift. Compare [adult minus early](tables/salmon_joint_adjusted_genotype_age_interaction.tsv) before making that assumption for another gene. Tet1, Tet2 and Tet3 lack evidence for a broad adult decrease. Bulk nuclear abundance alone does not determine protein amount or catalytic activity.

## From a library to one coefficient

| Open | Calculation and inspection | Saved output |
|---|---|---|
| [10a0](section_10a0_project_runs.R) | Pick RNA-Seq accessions from all 105 submitted runs and reconstruct the metadata queries. | [All assays and exclusions](tables/project_runs.tsv), [ordered request keys](tables/archive_queries.tsv), [selected ENA records](tables/public_rnaseq_selected.tsv) |
| [10a](section_10a_samples.R) | Match the SRA and BioSample XML, ENA read counts and local names by accession. Convert 1-based gene starts to 0-based positions in GENCODE vM10. | [Animals](tables/public_rnaseq_biology.tsv), [read pairs](tables/public_rnaseq_samples.tsv), [genes](tables/gencode_vM10_genes_bed_coordinates.tsv), [transcripts](tables/gencode_vM10_transcript_gene.tsv) |
| [10b](section_10b_reads.R) | Separate raw-read branch. Count transcript-compatible fragments with Salmon 1.10.1 and the original index, checking every available animal. | [FASTQ availability](tables/fastq_availability.tsv), [quantifications](../index.html#dir/10_rna/quantified) |
| [10c](section_10c_mapping.R) | Read the retained 24-library release. Check all processed pair counts, orientations and transcript IDs before comparing mapping rates. | [Library QC](tables/public_salmon_qc.tsv), [percentage point shifts](tables/public_salmon_mapping_condition_summary.tsv) |
| [10d](section_10d_genotype.R) | Follow `dnmt1` from estimated fragments and effective lengths to length-offset DESeq2. Compare early, adult, joint and two incomplete early fits. | [Early](tables/salmon_p12_adjusted_genes.tsv), [adult](tables/salmon_adult_adjusted_genes.tsv), [design](tables/salmon_adult_adjusted_design.tsv), [all-sample input](tables/salmon_all_estimated_gene_fragments.tsv) |
| [10e](section_10e_exon_counts.R) | Refit the adult TEtranscripts count matrix. Retain repeat features throughout adjustment. Compare the separate lab-export branch with an independent fit. | [Lab effects and normalized counts](tables/adult_te_genes.tsv), [unadjusted refit](tables/adult_te_refit_all_features.tsv), [adjusted](tables/adult_te_age_sex_adjusted_genes.tsv) |
| [10f](section_10f_equal_samples.R) | Repeat the age comparison with every five-of-seven adult pair subset. Distinguish thresholding an estimate from testing against 1.5-fold. | [Fixed family](equal_samples/common_counts.tsv), [all counts](equal_samples/equal_n.tsv), [46 gene-level tables](../index.html#dir/10_rna/equal_samples/fits) |
| [10g](section_10g_influence.R) | Omit animals one at a time from regressions of log2(normalized count + 0.5) on genotype and covariates. | [Estimates](tables/influence.tsv), [omissions](tables/influence_by_sample.tsv) |

The [11g age figure](../11_workbooks/figures/11g_rna_comparison.pdf) combines the equal-sample analysis with changes that recur across distinct animals. [Chapter 12](../12_splicing/README.md) checks the targeted loci directly in STAR alignments. [Chapter 13](../13_cell_state/README.md) asks whether maturation patterns account for the RNA effects. Comparisons with genomic counts reuse the same animals.

## Run order and input boundary

Run from `research/R`. Each file opens with its command. Use the [RNA software notes](../verification/rna/README.md) for the matching Rscript. The lab gene annotation, count matrix, FASTQs, index and retained Salmon files require EC2. Run 10a0, 10a, 10c and 10d, then 10e and 10f. 10g needs 10d only and can run on a Mac from the saved tables. 10b writes to a separate destination. It is independent of the 24-library release used in 10c–g. Change the destination for a fresh raw-read run.

The [original study](../../investigations/rna/REPORT.md) documents retrieval and the absence of ten early FASTQ pairs after quantification. Two of these were normalized SRA archives. [The mate decoder](split_spots.R) preserves their spot and orientation checks for a local copy. [Its test](../logs/rna/check_split_spots.1.log) exercises the parser on 1,000 real adult pairs with added read suffixes. The missing early archive conversion and early raw mappings remain unverified. In the two early sensitivities, omitting the two normalized-archive mutants leaves 5 controls and 3 mutants, and omitting the deepest run leaves 5 and 4. The full 5 + 5 cohort defines the early result.

## Checks

The [24-library comparison](../verification/rna/10d.tsv) covers 41 complete tables including 13 DESeq2 fits. The separate [gene recount](../verification/rna/10g_recount.tsv) sums Salmon transcript assignments before model rounding. One adult [direction exception](../verification/rna/10g_direction_exceptions.tsv) remains at Pla2g4c. Its unadjusted coefficient is +0.263 with q .890 despite a slightly lower mutant mean. The sign check compares two different statistics and does not override the coefficient.

The [adult lab comparison](../verification/rna/10e.tsv) found maximum q difference 8.84 × 10⁻⁸ in 25,297 unadjusted feature tests. No sign, q < .05 or 1.5-fold decision changed in the [per-feature differences](../verification/rna/10e_refit_differences.tsv). For the size comparison see the [full and subset checks](../verification/rna/10f.tsv) and [original review](../../reviews/final/rna/README.md).

## What changed when we started again at adult reads?

[10b](section_10b_reads.R) processed all **288,189,876 adult pairs** using the same Salmon 1.10.1 index, 116,148 targets per run, four threads, automatic orientation, sequence and GC correction. All inferred orientations were ISR. Three mapped counts changed by −11, +4 and −7 reads, for a net change of −14 out of 80,938,018 originally mapped pairs. Fragment-length models and equivalence class counts changed in all fourteen libraries. These small differences in the mapping totals do not measure transcript assignment stability. Of 1,626,072 transcript-by-library cells, 450,583 assigned counts differed at the stored precision. Open [all run summaries](../verification/rna/10b.tsv), [metadata differences](../verification/rna/10b_metadata.tsv) or the [changed transcript rows](../index.html#dir/verification/rna/requantified).

| Comparison | Retained q < .05 | Fresh adult q < .05 | Lost | Gained |
|---|---:|---:|---:|---:|
| Adult adjusted | 1,543 | 1,550 | 10 | 17 |
| Adult unadjusted | 1,355 | 1,345 | 16 | 6 |
| Joint common genotype | 2,173 | 2,176 | 9 | 12 |
| Joint adjusted interaction | 398 | 390 | 9 | 1 |

Both adult adjusted fits included 21,398 genes. Two left and two entered the family. The median absolute change in estimated log2 fold change was 0.00149 on common rows, with 85 sign changes, all nonsignificant in both fits. The archived q-value availability also changed for 415 rows. Read [the 18-model comparison](../verification/rna/requantified/model_changes.tsv), [actual changed decisions · EC2 preview](../index.html#file/verification/rna/requantified/gene_decisions.tsv.gz) and [paired candidate intervals](../verification/rna/requantified/gene_candidates.tsv). Dnmt1 changed from +0.316 to +0.318 and Eomes from −1.454 to −1.453 log2 units. The separately imported early fits were unchanged. A joint model and the all-library length imputation can propagate an adult change into an early estimate.

Use the [fresh candidate figure](requantified/models/figures/10d_genotype.pdf) and [fresh age figure](requantified/age/figures/11g_rna_comparison.pdf) as related sensitivities. All 46 equal-size models were re-fit. The 10,333 common gene IDs remained identical. The median BH call count in the adjusted 5 + 5 adult fits moved from 984 to 988 under standard filtering and from 831 to 837 on those fixed genes. [Every subset and rule](../verification/rna/requantified/equal_sample_changes.tsv) · [Gene-level decisions · plain TSV](../reading/tables/verification/rna/requantified/equal_sample_gene_decisions.tsv). The [commands and limits](../verification/rna/README.md#independent-adult-quantification) specify the exact branch. Other chapters use the retained estimates unless marked. One additional run measures reproducibility for these inputs, without estimating a distribution over repeated runs.

The [selected report checks](../verification/rna/reports/README.md) follow the Tet and Dnmt values, the interaction sign identities and four equal-sized criteria into the reported numbers.

## Why do some early gene counts differ by one?

The [earlier program print](../../investigations/rna/logs/analyze_salmon_parse.log) accepted an import of the early samples, the adults or both ages. It used the same output names for the age-specific models after either import. The [later program](../../investigations/rna/analyze_salmon.R) gives the early models from the joint import a distinct name. The print shows what parsed. It cannot establish which modes were actually run then or whether any files were replaced.

The [equal-size analysis](section_10f_equal_samples.R) imports all 24 samples and then fits the age groups separately. It gives 1,099 early genes below BH .05, of which 567 also exceed 1.5-fold. [10d](section_10d_genotype.R) preserves the 10-library early import as well. It gives 1,100 and 568. The extra adjusted call is **Rps27rt** with q changing from .05052 to .04738. Adult estimates in the main analysis use the full import.

| Adjusted comparison | Joint import | Age-specific import | Newly called | No longer called |
|---|---:|---:|---:|---:|
| Early q < .05 | 1,099 | 1,100 | 1 | 0 |
| Adult q < .05 | 1,543 | 1,541 | 2 | 4 |
| Early q < .05 and >1.5-fold | 567 | 568 | 1 | 0 |
| Adult q < .05 and >1.5-fold | 776 | 777 | 1 | 0 |

[10h](historical/section_10h_adult_import.R) fits the additional adult-only route supported by the earlier program. [10i](historical/section_10i_import_sensitivity.R) compares each age to the respective [10d estimates](../index.html#dir/10_rna/tables). Imported fragment counts and TPM agree. Effective lengths change in [200,171 early and 317,273 adult gene-by-sample cells](historical/import_lengths.tsv), all with zero TPM. Length offsets can affect estimated dispersion and normalization even for genes whose input counts do not change. The largest individual coefficient shift occurs for [Gm37070](historical/import_example.tsv), a sparse pseudogene with nonzero assigned counts in two early libraries. Its adjusted p-value is absent in both imports. [All changes · EC2 preview](../index.html#file/10_rna/historical/import_responses.tsv.gz) · [Call transitions](historical/import_decisions.tsv) · [Summary](historical/import_summary.tsv).

These are **optional historical sensitivities**. Run 10h in cleave from retained adult `quant.sf` files after 10a, then 10i after 10d and 10h. The saved model products suffice for 10i on a Mac. All [32 outputs of the earlier expression](../verification/rna/10h_replay.tsv) matched byte for byte in separate destinations. See [the data boundaries](../verification/rna/embedded.md).
