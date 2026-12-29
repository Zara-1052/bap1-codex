# Selected figures and table relationships

> [Mac reading edition](../../../MAC.md) · [View this page in the book](../../../index.html#read/verification/rna/reports/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Recount in R](../check_selected_reports.R) · [36 field checks](checks.tsv) · [Execution](../../../logs/rna/check_selected_reports.1.log) · [Original report checks](../../../../verification/report_tables.py)

Run `Rscript verification/rna/check_selected_reports.R` in mariner_env from `research/R` after the linked chapters. This check starts from translated tables and reproduces the original display precision, coefficient and direction identities, .05 decisions and denominators. The upstream chapter checks distinguish supplied libraries and fresh fits.

- The laboratory worksheet from [11a](../../../11_workbooks/section_11a_releases.R) contains Tet1–3 but omits Dnmt1, Dnmt3a and Dnmt3b. The [adjusted transcriptome fits from 10d](../../../10_rna/section_10d_genotype.R) retain Dnmt1. Its [adult and P12 effects](expression.tsv) are +0.316 and +0.361 log₂, respectively, with q = .0039 and .0038. These are the historical quantities. [Chapter 10](../../../10_rna/README.md) reports the separate adult requantification.
- The 398 [joint interaction calls](interactions.tsv) are among 17,692 adjusted tests. Adult minus early genotype changes recover each interaction. Absolute changes are larger in P12 for 119 of those genes and the two estimates have opposite signs for 212.
- [10f](../../../10_rna/section_10f_equal_samples.R) retains [each equal-sized comparison](../../../10_rna/equal_samples/equal_n.tsv). [Four criteria](equal_size.tsv) compare each early result with all 21 five-pair adult subsets.
- [19n](../../../19_long_genes/section_19n_relative_rna.R) gives an unadjusted slope of +.057 and an external-adjusted slope of +.032. The [additional adjustment for RNA abundance](relative_rna.tsv) gives +.033.
- [65y](../../../65_histones/06_development/section_65y_developmental_intervals.R) supplies the fixed regions. The [independent BH check](histone_family.tsv) uses the four region-by-normalization families from [65y4](../../../65_histones/06_development/section_65y4_adult_effects.R). The [retained counts](histone_counts.tsv) include the 4,078 adult losses among 12,963 eligible developmental losses. Of those hits, 2,790 fall outside the adult peak tests.
