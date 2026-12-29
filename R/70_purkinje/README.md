# Does the adult Bap1 response resemble loss of Tet activity in Purkinje cells?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/70_purkinje/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the coverage figure](figures/coverage.pdf) and the [three versions of the neuronal comparison](figures/neuronal_comparison.pdf). The original comparison treated low **signal per gene base** as zero 5hmCG share. The knockout track covers many fewer bases. Changing coverage alone can produce a large apparent loss with that rule. Neither track density nor the ratio of two median changes estimates the proportion of Tet activity left after Bap1 loss.

## Follow Lypla1 through the denominator

[70a](section_70a_reference_files.R) identifies the [public files](tables/public_sources.tsv) and [track groups](tables/track_groups.tsv) for P0, P7, adult WT and adult Tet triple knockout (TKO). [70b](section_70b_deposited_strands.R) locates every observed base on the [01 CpG grid](../01_measurements/README.md). A value at the plus C belongs to the plus strand. A value at the next G belongs to the opposite strand. The [coverage table](tables/coverage.tsv) counts 36,195,549 adult WT strand records and 9,009,655 TKO records on autosomes. The four-stage overlap is smaller still.

```r
body <- read.delim("70_purkinje/tables/body_signals.tsv.gz")
lypla1 <- subset(body, gene == "Lypla1")
t(lypla1)
with(lypla1, re_hmc_ko / (re_mc_ko + re_hmc_ko))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/53_70_purkinje_README.log)

The interval spans 40,622 bp. The adult tracks give 756 WT and 248 TKO measurements. Dividing the TKO sums by gene width gives M = 0.00261 and H = 0.00102. Their sum falls below 0.01. The [earlier rule](strand_profiles.R) assigned zero even though H / (M + H) is 0.282. In WT the sum exceeds the cutoff and the share is 0.317. Thus the original procedure could report a total loss even with positive measured H in both tracks.

[70c](section_70c_lab_shares.R) starts from the [adult lab regional calls](../06_reported_regions/historical/section_06e_gene_labels.R). Inspect [the lab exclusions](tables/lab_exclusions.tsv) and [state assignments · EC2 preview](../index.html#file/70_purkinje/tables/lab_state_geometry.tsv.gz). The lab estimate is mutant minus control. The external change is TKO minus WT. In each case the numerator is 5hmCG (H), the denominator is 5mCG (M) plus 5hmCG. This composition can change through either component. Whole cerebellum and purified Purkinje cells need separate interpretations.

## What survives a change in coverage?

[70f](section_70f_corrected_shares.R) divides the summed H by the summed M + H when the latter is positive. A missing denominator leaves the composition undefined. It also asks two narrower questions on autosomes. First require the same measured strands in both adult Purkinje tracks. Then require both strands of each included dyad. Compare [individual sums · EC2 preview](../index.html#file/70_purkinje/tables/common_body.tsv.gz), [which genes change · EC2 preview](../index.html#file/70_purkinje/tables/share_changes.tsv.gz) and [the twelve specifications](tables/share_sensitivity.tsv). Matching the intervals requires both lab marks and the Purkinje entry to refer to the same gene body. The original relative-change denominator guard remains fixed for this comparison.

| Adult comparison | Genes | Median external change in H share | Rank correlation with Bap1 |
| --- | ---: | ---: | ---: |
| Original cutoff, symbol join including X | 20,851 | −0.25967 | 0.220 |
| Remove cutoff, same starting set | 20,623 | +0.00209 | 0.113 |
| Shared strands and matching intervals | 19,749 | −0.00462 | 0.117 |
| Both strands and matching intervals | 17,927 | −0.00248 | 0.056 |

The small remaining correlation among all genes depends on coverage. [70h](section_70h_neuronal_sets.R) uses both the earlier enrichment-derived neuronal definition and a broader GO list. It reconstructs the [MeCP2 peak assignments · EC2 preview](../index.html#file/70_purkinje/tables/peak_assignments.tsv.gz) used to select coordinated genes with significant M gain and H loss. [70i](section_70i_downstream_effects.R) follows these populations into lab panels 61f, 78d and 81e. Among the **same 6,069 coordinated genes**, Spearman’s ρ falls from 0.176 to −0.001 after dropping the cutoff. The [subgroup table](tables/downstream_correlations.tsv) distinguishes this result from the all-gene correlation. These are exploratory comparisons. The associations do not identify an enzymatic mechanism.

## Why did the original result look so strong?

The [earlier implementation](../../investigations/tet_reference/historical) used BED coordinates, a length and symbol filter, and six-place gene signals. [70c2](historical/section_70c2_decimal_handoff.R) isolates the printed precision of the lab table. [70d](historical/section_70d_symbol_comparison.R) reproduces the symbol join, [unmatched records · plain TSV](../reading/tables/70_purkinje/historical/unmatched.tsv), [statistics](historical/binary64/statistics.tsv) and distribution comparisons. Restrict these two scripts to the historical audit.

[70j](section_70j_independent_denominator.R) follows the [separate arithmetic review](../../reviews/tet_legacy/README.md) from both regenerated decimal handoffs. It keeps [unmatched symbols · plain TSV](../reading/tables/70_purkinje/tables/unjoined_symbols.tsv) and [seven borderline totals](tables/denominator_boundaries.tsv). The saved median change of −0.259673 becomes +0.002090 among the 20,623 rows with both printed denominators positive. This is a sensitivity to division of the saved columns. [70f](section_70f_corrected_shares.R) uses the unrounded site data. [Every eligible row and the six diagnostic entries](../verification/external/70j.tsv) agree with the separate audit.

[70e](section_70e_coverage_threshold.R) finds [14,292 relative losses of exactly 100%](tables/floor_counts.tsv). Of these, 14,077 have a positive printed TKO H value. In a separate autosomal test, holding WT composition fixed and replacing its measurement density with TKO density gives a median change of −0.260 and 13,496 complete losses. Inspect the [cutoff series](tables/floor.tsv) and [70g figure calculation](section_70g_coverage_figure.R). The first version subtracted two floating-point divisions even for mathematically identical shares. [The ties · plain TSV](../reading/tables/70_purkinje/tables/precision_ties.tsv) explain the spurious tiny changes. [70d2](historical/section_70d2_diagnostic_panels.R) displays the [original](historical/panels/original.pdf), [unfloored](historical/panels/unfloored.pdf) and [common-strand](historical/panels/common.pdf) panels together with a saved R object for each PDF.

## Execution

Use the plain commands at the top of the scripts from `research/R`. For the corrected comparison, run a, b, c and f with the EC2 inputs, including [04](../04_reference/README.md), [41a](../41_development/tables/purkinje_files.tsv) and the lab calls. Section f also saves the earlier estimates for reference. Recalculate the groups in h if the lab selection changes, then i. Section h uses the 70c symbols. The earlier printed handoff gives the same groups. Its [GO term](tables/neuronal_terms.tsv) and [symbol · EC2 preview](../index.html#file/70_purkinje/tables/neuronal_mappings.tsv.gz) subsets allow inspection without reinstalling the databases. The original peak and enrichment files are needed to rebuild all labels. With the saved measurements and labels, run g and i locally.

For the historical audit run c2 after c, then d, e, g and d2 after f. Section d includes a separate check from the archived lab input. Section e reads the binary64 comparison. See [precision, source and validation notes](../verification/external/README.md#the-tet-coverage-cutoff), [the earlier chronology](../../investigations/tet_reference/reproduce.md) and [the independent read analysis](../69_strand_index/README.md). Later analyses using raw reads answer a separate question about the underlying assays.
