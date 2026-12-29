# 12  What do the aligned reads establish?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/12_splicing/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with the [Bap1 deletion figure](figures/12b_bap1_deletion.pdf). All seven adult mutants have fragments spanning exon 5 to 13. All seven controls have zero. The separate [exon depth ratios](tables/bap1_deletion_per_library.tsv) compare the floxed interval with the other exons of the same transcript. Residual RNA from the interval can coexist with deletion-specific fragments in bulk cerebellum.

The [earlier plot title](../verification/rna/history_edits.tsv) described RNA as verification of the genomic deletion. The later title specifies depletion of exons 6–12 in RNA. [Chromatin measurements](../63_chromatin_identity/README.md) address retention of the corresponding DNA directly. The change in wording left all plotted measurements unchanged.

## From a BAM alignment to an animal

| Open | Analysis | Saved measurements |
|---|---|---|
| [12a](section_12a_alignment.R) | Compare fastp reads divided by two against the public spot count and the number of pairs passed to STAR. Extract the complete vM10 transcript models of 17 targets. | [Original alignment QC](tables/adult_original_alignment_qc.tsv), [features · plain TSV](../reading/tables/12_splicing/tables/target_features.tsv) |
| [12b](section_12b_bap1.R) | Follow one mutant's Bap1-001 CIGAR and exon skip. Count aligned bases, mate records and distinct query names separately. | [Exon depths](tables/bap1_exon_coverage.tsv), [junctions](tables/bap1_splice_junctions.tsv), [animal ratios](tables/bap1_deletion_per_library.tsv) |
| [12c](section_12c_isoform_evidence.R) | Identify complete coding families before matching exact skipped intervals on each strand. | [Dnmt3a junction definitions](tables/dnmt3a_junction_annotation.tsv), [TET intervals](tables/tet_isoform_features.tsv), [counts](tables/tet_isoform_per_library.tsv) |
| [12d](section_12d_stranded_counts.R) | Apply ISR orientation, exclude ambiguous same-strand neighbors and inspect opposite-strand overlaps. | [Counts](tables/adult_targeted_gene_body_counts.tsv), [neighbors](tables/target_neighbors.tsv) |
| [12e](section_12e_animal_contrasts.R) | Contrast features after age, sex and date adjustment, varying pseudocount placement and scale by estimand. | [Dnmt3a](tables/dnmt3a_junction_sensitivity.tsv), [TET](tables/tet_isoform_sensitivity.tsv), [body and exons](tables/adult_targeted_gene_body_effects.tsv) |
| [12f](section_12f_transcript_families.R) | Refit Salmon after splitting only Dnmt3a and Tet3 into complete families and other transcripts. | [Membership](tables/salmon_isoform_transcript_groups.tsv), [full results](tables/salmon_all_isoform_group_results.tsv), [Tet3 ratios](tables/salmon_Tet3_ratio_models.tsv) |

[read_blocks.R](read_blocks.R) exposes the unique-primary filter, the coordinate conversion and the meaning of CIGAR N. Matched bases in overlapping mates count twice for exon **depth**. Junction **fragments** count each query name once within a set. STAR's independent per-junction totals can include support for more than one junction per read.

The long-associated Dnmt3a junction gives an adjusted +0.340 log2 estimate with a broad interval [−0.349, 1.028]. The diagnostic short form has no adult supporting fragments in this direct count. The annotation lacks short Tet1, so the upstream versus downstream coding comparison remains a proxy. Tet3 splice ratios and transcriptome-based TPM ratios have different denominators and wide intervals. This RNA evidence does not measure enzyme abundance, localization or enzymatic turnover.

The distinction between sense and antisense signal is consequential for Slc23a1. There are three retained sense fragments and 3,878 antisense fragments, including 2,907 overlapping an opposite-strand gene. [Inspect the neighbor intervals](tables/target_neighbors.tsv). A strong unstranded signal would be misleading here.

## Do the candidate changes survive alternative measurements?

[12g](section_12g_metadata_pairs.R) tests all four possible pairings within the reported strata. Dnmt1 and Dnmt3a rise for all seven pairs under every assignment. [Animal plot](figures/12g_adult_pairs.pdf) · [All assignments](tables/adult_candidate_pair_sensitivity.tsv).

[12h](section_12h_measurement_agreement.R) compares [candidate effects](tables/all_candidate_quantifications.tsv) by unique symbol and [whole-transcriptome agreement](tables/gene_quantification_agreement.tsv) by stable ID. It also extracts the [fixed regulator panel](tables/tet_regulator_candidate_effects.tsv) independent of significance. [12i](section_12i_candidate_figures.R) distinguishes the [historical releases](figures/12i_historical_candidates.pdf) from the [complete cohort comparison](figures/12i_salmon_candidates.pdf). The latter excludes Slc23a1 after the strand check. The two partial early fits remain in 12h.

## Running

Use cleave for 12a–d,f–i and mariner_env for 12e. Start in `research/R` with the command in each file. [Software](../verification/rna/README.md). EC2 is needed for 12a–d and 12f. These start from retained lab alignments, individual logs, GTF and transcript quantifications. The original alignment commands are provenance only. Do not run their hard-coded output paths. 12e and 12g–i can run on a Mac with earlier tables, chapter [10](../10_rna/README.md), chapter [11](../11_workbooks/README.md) and the [fixed regulator list](../../investigations/rna/tables/tet_regulator_candidates.tsv).

[Study report](../../investigations/rna/REPORT.md) · [Alignment, exon and splice checks](../verification/rna/12abc.tsv) · [Stranded counts and models](../verification/rna/12de.tsv) · [Transcript group checks](../verification/rna/12f.tsv) · [Candidate checks](../verification/rna/12ghi.tsv).

[12f](section_12f_transcript_families.R) also ran after the [adult read re-estimation](../10_rna/README.md#what-changed-when-we-started-again-at-adult-reads). The estimated adult shift in log2 short/full Tet3 changed from −0.462 to −0.464. Both 95% intervals include zero. The [paired ratio models](../verification/rna/requantified/paired_salmon_Tet3_ratio_models.tsv) and [all coding-family fits](../verification/rna/requantified/paired_salmon_all_isoform_group_results.tsv) keep that numerical sensitivity separate from the independently counted splice evidence.

## Why the first Dnmt3a junction check failed

[Historical section 12j](historical/section_12j_family_specificity.R) reproduces the [failed equality](../../investigations/rna/logs/dnmt3a_isoform_junctions.log). The long-associated junction is present in both complete 908-aa transcripts and also in [Dnmt3a-008](historical/junction_members.tsv), a 332-aa partial annotation. It excludes both complete short transcripts. Thus it distinguishes the two full families but does not establish that every supporting read arose from a full-length long transcript. The short-associated junction has exactly the two complete short transcripts.

Across seven control and seven mutant libraries the long-associated junction has [92 control and 137 mutant fragments](historical/junction_support.tsv). The two strict long junctions together have 15 and 21. These are different splice features. Do not subtract the counts to assign molecules to the partial transcript. [12c](section_12c_isoform_evidence.R) remains the measurement path. Run 12j from its saved tables for the optional historical check. [Agreement](../verification/rna/logged_failures.tsv).
