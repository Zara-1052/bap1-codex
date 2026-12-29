# 56 · Does strand orientation matter at an individual CpG?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/56_direction/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

A CpG has a reference C at one position and the complementary C opposite the neighboring G. A strand-specific observation can therefore be assigned to the wrong side by shifting a position by one base. A missing observation has zero depth. Its fraction remains undefined. Start at the two records of one dyad in [56d](section_56d_paired_bismark.R).

## How the measured positions enter

1. [56a](section_56a_em_targets.R) reproduces the request for an external measurement from [53g membership](../53_sequence/section_53g_populations.R). It draws two numbers per common eligible CpG. A 15% sample from the union of the gain and loss tails gives 152,788 dyads. A second 0.5% sample of the full population gives 59,385. The overlap of 753 leaves [211,420 distinct requests · EC2 preview](../index.html#file/56_direction/tables/sites.tsv.gz). The [sampled table · EC2 preview](../index.html#file/56_direction/tables/em_panel.rds) retains each screen and both motifs. [56b](section_56b_export_slots.R) shows exactly how the external files were read. The [binary slot code](methylkit_slots.R) keeps strand-specific percentages and coverage separate. See [57](../57_em/README.md) for the measured response.
2. [56c](section_56c_common_sites.R) assigns [40 separate labels](selected_sites.R) across all [1,019,291 tail CpGs](tables/common.tsv), using [68b and d](../68_nanopore/README.md) for strand support. The two orientations share a genomic label. Four nanopore libraries require at least five valid calls per strand each, with two eligible dyads in the same window. This leaves 785,495 sites for the paired comparison.
3. [56d](section_56d_paired_bismark.R) re-reads [the original pilot libraries](../01_measurements/tables/wgbs_samples.tsv) and the [He whole-cerebellum releases](../45_acquisition/tables/TAB_files.tsv). The [coordinate conversion](strand_positions.R) maps the mm9 forward C and G separately and exchanges their order on inversions. The [WGBS](tables/counts_WGBS.tsv), [TAB](tables/counts_TAB.tsv) and [pilot](tables/counts_pilot.tsv) records sum to the earlier independent measurements at every included site. The two technical TAB files of one mouse stay distinct until pooling.
4. [56e](section_56e_atlas_strands.R) recovers [391 individual tracks](tables/atlas_counts.tsv) from [60](../60_composition/README.md). Twelve were parsed anew from ALLC, with prior compact cytosine tables for the rest. A sparse index uses `2 * index + strand`, with zero-based dyad index and 0 for plus. The [24 class and split totals](tables/atlas_classes.tsv) distinguish seeing both strands within one nucleus from observing them in different nuclei. [62](../62_mixture_critique/README.md) uses these re-created inputs.

From `research/R`, find both pilot and nanopore measurements of a common dyad. The former object stores the methylated and total counts, the latter H, M, C and four categories of excluded calls.

```r
s <- readRDS("56_direction/selected/chr19.rds")
p <- readRDS("56_direction/ctrl_3139.rds")$chr19
i <- which(s$nano_main & rowSums(p[s$grid+1L, , "n"]) > 0)[1]
s$pos[i]
s$masks[i, ]
p[s$grid[i]+1L, , ]
s$nano[i, , , ]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/26_56_direction_README.log)

Use the command at the top of each section from `research/R`. 56a and c are independent. The optional 56b step needs the original external methylKit files. The [EC2 verification](../verification/external/README.md#strand-measurements) uses real positive controls, the regenerated request and the delivered archive. Rebuilding 56d and 56e requires large EC2 genomic inputs. On a Mac inspect saved RDS files and the sample tables. See [the original study](../../investigations/direction/README.md) and [its order of tests](../../investigations/direction/reproduce.md). Continue below for the full population comparison.

## Cortex as a separate comparison

[56f](section_56f_cortical_counts.R) compares P39 and P0 at the [53e positions](../53_sequence/README.md) before extracting the 211,420 requested CpGs. The published cortical allC files are absent. The run uses all twelve [retained directional files](tables/li_sources.tsv) and reconciles the two strand counts against [the earlier complete dyad reconstruction](../46_ring_dna/section_46g_li_counts.R). [P39 support](tables/counts_li_P39.tsv) and [P0 support](tables/counts_li_P0.tsv) remain distinct. The allC parsing branch is untested on this machine. [57f](../57_em/section_57f_external_strands.R) carries the ordered counts forward.

## Which part of a score comes from individual bases?

[56g](section_56g_flank_partition.R) regresses the forward-minus-reverse DNMT3A preference on three other enzyme contrasts and nine indicators for the three flanking positions. Each indicator subtracts its reverse-complement partner. Every possible word has equal weight. In [the saved dictionary · plain TSV](../reading/tables/56_direction/tables/flank_terms.tsv), `other + additive + residual` returns `A`. The two residual tests in [57l](../57_em/section_57l_shared_signal.R) estimate either a slope on that residual or a slope conditional on the nine indicators. The conditional model can give a different answer because observed words have unequal frequencies. From the returned 53d inputs this section works on a laptop. [Check of the three designs](../verification/external/56g.tsv).

## Does matching the 8-mer remove the effect?

[![Orientation across independent mice, granule nuclei and cross-sample odds](figures/orientation.png)](figures/orientation.pdf)

In [56t](section_56t_normal_figure.R), classify an 8-mer as aligned if DNMT3A prefers one strand by at least one score SD and the oxidation score prefers that same strand by at least half an SD. The two seven-week animals have a mean gap of **+7.71 points in gain regions and −1.13 points in loss regions**. When the two preferences oppose, the two means are +12.19 and +5.08. [Individual estimates](figures/figure_normal_mice.tsv) · [Mouse means](figures/mouse_averages.tsv). The matched populations and technical protocols at different ages can differ.

1. [56h](section_56h_assemble_assays.R) combines 56c–f on the [full 1,019,291-site grid · EC2 preview](../index.html#file/56_direction/tables/paired_index.rds), preserving every assignment. The [roster](tables/paired_manifest.tsv) links each original library to its animal. [Before the joint filter](tables/assay_coverage.tsv), a site seen on both strands in one animal can be absent in a second.
2. [56i](section_56i_matched_dyads.R) orients both observations toward the favored side. For each mouse the main `other10` comparison weights the gain and loss arms to the same distribution of written words, total modification and 5hmCG in 10-point bins from a separate animal. The pilot uses the other control batch. In each cell, sites share the smaller arm's count equally within their arm. [The matching functions](matched_strands.R) retain single-precision boundaries, reverse strand calls and the distinction between site and weight counts.
3. [56j](section_56j_matched_intervals.R) averages screens after pairing each genomic deletion. The analysis changes the support and recomputes the match each time. See [WGBS · EC2 preview](../index.html#file/56_direction/tables/strand_WGBS.tsv.gz), [TAB · EC2 preview](../index.html#file/56_direction/tables/strand_TAB.tsv.gz), [nanopore · EC2 preview](../index.html#file/56_direction/tables/strand_nano.tsv.gz), [pilot · EC2 preview](../index.html#file/56_direction/tables/strand_pilot.tsv.gz) and [four unestimable and 26 small pilot comparisons](tables/strand_pilot_flags.tsv). Each estimate is conditional on observed animals.

To inspect a matching decision in CBM2, use the written word and both ten-point bins. The stored key is `word + 4096 × (10 × T_bin + H_bin)`. The code starts at zero. R indices start at one. Switch the screen to "12" to see membership change independently of the observed nanopore value.

```r
source("56_direction/matched_strands.R")
p <- paired_panel()
z <- readRDS("56_direction/tables/matches/nano_CBM2_both.rds")
cell <- z$methods$other10
gain <- panel_mask(p,"gain","11")[z$sites]
loss <- panel_mask(p,"loss","11")[z$sites]
use <- cell$use & (gain | loss)
by_word <- table(cell$key[use], loss[use])
head(by_word[rowSums(by_word>0)==2, ,drop=FALSE])
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/26_56_direction_README.log)

## What changes with age at the same positions?

[![Age means with total, hydroxymethylation and their residual](figures/chemistry_age.png)](figures/chemistry_age.pdf)

The [age figure](section_56u_chemistry_figure.R) requires both sides in all four mice and both assays, leaving 104,572–110,615 aligned-preference sites in gain regions. The total modification gap falls from **8.35 to 1.88 points**. The less favored side gains more total modification, while both sides gain similar amounts of 5hmCG. This comparison uses separate animals at the two ages with two males per age. It cannot identify the age of onset or isolate the contribution of changing cell composition.

- [56k](section_56k_identical_sites.R) and [56l](section_56l_aging_and_deletion.R) first compare positions supported within a single assay. The signed product contrast is −0.481 log₂ for [WGBS · EC2 preview](../index.html#file/56_direction/tables/same_WGBS.tsv.gz), at a minimum of 104,834 sites. The positions differ from those of the age figure. [TAB · EC2 preview](../index.html#file/56_direction/tables/same_TAB.tsv.gz) measures a different substrate. In the [P39 cortex table · EC2 preview](../index.html#file/56_direction/tables/same_Li39.tsv.gz) `early` is control and `late` is conditional Dnmt3a knockout. There is no age difference between the two cortical groups. Low-support rows remain in [the exclusions](tables/same_WGBS_skipped.tsv).
- [56m](section_56m_separate_chemistries.R) and [56n](section_56n_chemical_differences.R) restrict to joint coverage. Subtract the two assay-specific percentages after dividing by their own denominators. Individual WGBS minus TAB values can be negative. [The channel table · EC2 preview](../index.html#file/56_direction/tables/channels.tsv.gz) keeps them and counts such cases separately. [All six choices of older mice](tables/channel_age_exchanges.tsv) move WGBS and TAB together. The extra two nanopore mice contribute only on common support.

## Is the signal present in the same nucleus?

[56o](section_56o_within_nuclei.R) finds **139,757 observations** at 129,678 distinct CpGs with data on both sides within a granule nucleus. Pooling before pairing gives 910,976 [eligible positions](tables/atlas_support.tsv). In [56p](section_56p_nuclear_contrasts.R), the same-nucleus gap on aligned preferences is +8.99 points at gains and −1.96 at losses. All [14 contributing groups](figures/figure_source_groups.tsv) have a positive difference. A source group can share animals with another group. [Four small comparisons](tables/atlas_scarce.tsv) remain visible.

[56q](section_56q_discordant_sites.R) and [56r](section_56r_conditional_orientation.R) ask which side carries the only modified call in two independent draws. With one actual observation per strand in a granule nucleus these probabilities reduce to zeroes and ones. Even in a nucleus the two observations can come from different molecules. The [word-specific products](within_word_odds.R) compare gains in one group with losses in the other and then exchange their roles. [The figure](figures/figure_discordance.tsv) uses the average of the two log ratios. See also [all granule estimates · plain TSV](../reading/tables/56_direction/tables/discordant_granule.tsv).

**Optional history.** [56s](section_56s_historical_failures.R) reconstructs a [missing column](historical/discordant/stopped.tsv) and a second failure when the historical code divided a fraction by 100 a second time. The first young WGBS animal would have lost 3,928,608 modified calls. The safeguard failed on [1,410,621 slots](historical/discordant/unit_error.tsv) before computing the contrast. The final program and 56q use the correct unit.

From `research/R` run h after c–f, then i → j, k → l, m → n or o → p. The same-nucleus and conditional odds work uses the 56e files. Run q after o, then r. For the figures run t after j, p and r, and u after n. Rebuilding h from raw inputs and the retained cortical archive requires EC2. The later sections use returned R objects. For a short laptop route run either figure from the saved tables. [Evidence and commands](../verification/external/README.md#strand-direction-in-normal-tissue).
