# 68nt · Does the H slope follow the tissue that loses modified CG?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/68_tissues/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[View the shared-site comparison](figures/tissues.pdf) and [the values for all 24 points](figures/tissue_figure.tsv). Where cortex loses modification but cerebellum is stable, neighboring CpGs with a stronger TET score have **less 5hmCG in cortical ACE-seq** (−1.57 percentage points per SD) and **more in cerebellar nanopore** (+1.13). Reversing the tissue labels gives +2.00 and −2.45. Both assays use identical positions within each row. Age, tissue, cell composition and assay change together.

## Find the disagreement first

[68nt01](section_68nt01_ace_samples.R) separates [six sample records](tables/ace_samples.tsv) from [three aggregate maps](tables/ace_sources.tsv) in GSE116016. [68nt02](section_68nt02_nonconversion_counts.R) recovers the unique integer numerator from each frequency and depth, checks every pair against [46d](../46_ring_dna/section_46d_reciprocal_dyads.R) in mm9, then requires [53f](../53_sequence/section_53f_assembly_agreement.R) sequence agreement after strand assignment to mm10. Examine [the neuronal coverage](tables/ace_WT.Neuron.tsv) or the separate [WT](tables/ace_WT.ESC.tsv) and [Tet triple-deletion](tables/ace_TetTKO.ESC.tsv) ESC controls. There is no simultaneous T measurement from ACE-seq.

[68nt03](section_68nt03_same_ace_sites.R) compares [the same positions](shared_assays.R) in all three ACE maps and all four nanopore preparations. [68nt04](section_68nt04_ace_concordance.R) uses [matched model fits](assay_slopes.R). Under the laboratory cerebellar loss labels, the strand H slope is −1.12 in cerebellar nanopore and +2.28 in cortical ACE-seq. After centering strand differences by chromosome and oriented 8-mer, the H correlation between the two nanopore mice is 0.202. The correlation between their mean and cortical ACE-seq is 0.027. [All associations · EC2 preview](../index.html#file/68_tissues/tables/ace_comparison.tsv.gz) · [Covariances and correlations](tables/ace_correlation.tsv).

## Change the tissue defining the comparison

1. The disagreement prompted a [cortex follow-up](../../investigations/nanopore/cortex_plan.md). [68nt05](section_68nt05_cortical_direction.R) measures the P39 minus P0 change using [eight Li controls](tables/li_inputs.tsv). The [trajectory definitions](li_trajectory.R) include all controls, four split-control screens and separate classifications combining each laboratory direction with cortex. Original allC files are absent. [46g](../46_ring_dna/section_46g_li_counts.R) supplies the retained per-dyad counts with their original checksums.
2. [68nt06](section_68nt06_measured_tissues.R) matches positions and records [the assay and laboratory outcomes](paired_tissues.R). The primary neuron comparison does not require ESC coverage. [68nt07](section_68nt07_tissue_differences.R) pairs [the chromosome omissions](cortical_estimates.R) across assays. [Effects · plain TSV](../reading/tables/68_tissues/tables/cortex.tsv) · [Direct contrasts](tables/cortex_contrasts.tsv) · [Coverage by screen](tables/cortex_support.tsv).
3. The cortical strand slope stays positive (+1.02) across all cortical losses. In the subgroup ending below 40% at P39 it becomes −0.35 [−0.49, −0.21]. This partial replication motivated an [endpoint comparison](../../investigations/nanopore/endpoint_plan.md). [68nt08](section_68nt08_ending_levels.R) computes [within-window sums](endpoint_windows.R) and saves [individual assignments for chr14 · plain TSV](../reading/tables/68_tissues/tables/example_endpoints.tsv).
4. [68nt09](section_68nt09_match_the_endpoint.R) balances windows in [the late screening bands](endpoint_effects.R). The cortical loss-minus-stable difference in strand slopes shrinks from −4.59 to −0.36 under five-point matching. The corresponding cerebellar difference changes from −2.29 to −1.81. A remaining held-out late T difference of +0.57 and +0.24 points respectively shows the match is imperfect. [Before and after](tables/endpoint_summary.tsv) · [Intervals · plain TSV](../reading/tables/68_tissues/tables/endpoint_matches.tsv) · [Support](tables/endpoint_support.tsv). [68nt10](section_68nt10_endpoint_bands.R) also retains [sparse bands · plain TSV](../reading/tables/68_tissues/tables/endpoint_bins.tsv) where fewer than 50 windows remain in any assignment or deletion.
5. [68nt11](section_68nt11_tissue_figure.R) draws [the figure](figures/tissues.png) from 07. Panel A compares neighboring CpGs within a window and B compares marginal rates on the two strands of one CpG. Each uses its own preference scale.

```r
d <- read.delim(gzfile("68_tissues/tables/example_endpoints.tsv.gz"))
one <- subset(d,tissue=="cortex" & group=="loss" & s_late<40)
head(d[d$start==one$start[1],])
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/50_68_tissues_README.log)

Here `s_late` refers to the late screening measurement and `h_late` to the separate held-out controls. A missing group means none of the three thresholds was met. Neither selection uses the external H response.

## Where to start

Use the header commands from the R root. EC2 supplies the retained GEO inputs for 01–02. Sections 03–04 and 05–07 need [the laboratory–nanopore join](../68_sites/README.md) and [53d](../53_sequence/section_53d_strand_scores.R). Use 05 before both 06 and 08. Sections 09 and 10 need 08, and 09 additionally uses 07. On the Mac, 04, 07, 09, 10 and 11 can all start with the saved tables and RDS files. The [numerical checks](../verification/external/README.md#cortical-ace-and-tissue-endpoints) distinguish public source decoding from the retained Li counts.
