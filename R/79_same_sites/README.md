# 79 · Does Bap1 loss narrow the strand difference even where total modification rises?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/79_same_sites/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the two-panel figure](figures/same_sites.pdf). Each row compares the same CpGs in both assays within an assignment. A positive mean change on the left can accompany a weaker relationship with sequence preference on the right. Start with [the 16 plotted estimates](figures/figure_data.tsv), then [the 96 assignments](tables/assignments.tsv). These are post hoc checks on the [earlier matched comparisons](../55_regulatory/README.md), [deep EM](../57_em/README.md) and [chemical decomposition](../58_evoc/README.md). The [audit plan](../../reviews/audit_primary/plan.md) distinguishes the first questions from the follow-up comparisons suggested by the findings.

| Adult mutant minus control | Mean evoC total, points | Mean EM total, points | evoC strand slope | EM strand slope |
| --- | ---: | ---: | ---: | ---: |
| Higher H3K4me3 and RING1B (KR) | −9.29 | −9.20 | −1.67 | −1.96 |
| Lower H3K27ac (Ac) | +4.11 | +4.03 | −0.94 | −1.19 |

A slope here is in percentage points per SD of the oriented DNMT3A sequence score. Both technologies compare material from the same 24 adults in eight pools. Each genotype contributes four pools, one per sex and batch combination. All four paired total changes in each group have the sign of the displayed mean. A genomic interval holds the observed animals and selected weights fixed while dropping each chromosome.

## Start at a window

[79a](section_79a_common_positions.R) checks the sample order against the [calibration record](../55_regulatory/section_55a_control_predictions.R), aligns the two technologies by their [adult contributors](../01_measurements/tables/deep_EM_evoC.tsv) and derives both chromatin groups from their original measurements. Both groups normally gain at least 20 points of modified CG, selected in separate controls. Dual responders do not enter either group. [79b](section_79b_matched_coordinates.R) keeps a window with a positive calibrated weight in any assignment, including windows with no sampled, completely measured CpG.

| Group | Unique windows | With a shared CpG | Distinct common CpGs |
| --- | ---: | ---: | ---: |
| [KR BED](regions/KR.bed) | 3,715 | 2,464 | 4,328 |
| [Ac BED](regions/Ac.bed) | 8,613 | 5,460 | 8,646 |

[Window weights · EC2 preview](../index.html#file/79_same_sites/regions/windows.tsv.gz) · [CpG coordinates · plain TSV](../reading/tables/79_same_sites/regions/CpGs.tsv) · [Pool map](regions/assignments.tsv) · [Full precision · EC2 preview](../index.html#file/79_same_sites/tables/matched.rds)

The BED intervals are zero-based and half-open. The 1 bp site records denote the forward C, with its complementary partner one base later. To inspect the same example as [79g](section_79g_transferred_effects.R), open the KR window at chr1 14,757,500. With the first female screen, two sampled dyads each receive half its weight. `site` counts from zero in the [original window grid](../45_acquisition/section_45l_panel.R). `panel_index` also counts from zero, in the [56a random draw](../56_direction/section_56a_em_targets.R).

```r
a <- readRDS("79_same_sites/tables/matched.rds")
w <- subset(a$windows, window=="KR_chr1_14757500")
s <- subset(a$CpGs, site==w$site)
s[c("pos0","end0","panel_index","A")]
w$w11F / w$strand_CpGs
d <- readRDS("58_evoc/tables/strands.rds")
d[s$panel_index+1L, , , "evoC-Bap1-ctrl-F-B2"]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/61_79_same_sites_README.log)

## Compare the two measurements

- [79c](section_79c_agreement.R) averages the two sexes within a screen, then compares the oriented changes at strongly preferred sites on all normal gains. Mean gaps narrow by 3.11 points in evoC and 3.06 in EM. The mean within-screen correlation is only 0.072, increasing to 0.086 at three calls per strand. Among [dyads with two nonzero changes](tables/agreement_sites.tsv) 53.1% agree in direction, compared with 51.0% under independence of the observed signs. Ties are below 10⁻⁹ points in magnitude. The [full summary](tables/agreement.tsv) includes covariances within and between sexes. [The individual measurements · EC2 preview](../index.html#file/79_same_sites/tables/per_site.rds) can contain the same site in multiple screens.
- [79d](section_79d_call_influence.R) works back from the desired slope or strong-site gap to each site's contribution. [79e](section_79e_unknown_calls.R) asks how unknown calls could change the estimated share attributed to 5mCG. In the main adult slope, the measured 5mCG change minus half the total change is −0.244. Assigning the 21,298 untyped modified observations arbitrarily to 5mCG or 5hmCG gives bounds of −0.431 to −0.065. Allowing the other 22,451 unclassified observations to be 5mCG, 5hmCG or C and changing the denominator extends these to −0.634 to +0.136. The larger contribution of 5mCG is therefore less certain under that broader assumption. See [all 40 bounds](tables/unknown.tsv) including the more restrictive [shared-sequence rule](ambiguity.R). These bounds cannot account for missing reads or misclassification of calls already labeled with high confidence.
- [79f](section_79f_control_balance.R) checks [held-out control distributions](tables/balance.tsv) across the whole matched windows. The mean difference in adult control total is −0.083 points. Any common monotone function of that single measured quantity, bounded between 0 and 100, can separate the groups by at most 2.08 points on average. The observed mutant difference is −13.30. The [step-function argument](../../reviews/audit_primary/methods.md#calculations) gives this limit. It says nothing about other inputs to a response.
- [79g](section_79g_transferred_effects.R) transfers each window's weight to its common measured CpGs and [refits weighted regressions](transfer_weights.R). In the calibrated comparison (`core`), about 63–66% of the original mass remains. The whole windows give −8.76 and +4.46 points. Restricting to these CpGs and giving equal weight to the two strands gives the table above. The `raw` variant gives each CpG equal weight, with window mass recorded solely as an availability check. The `common` variant also matches on other chromatin responses, potentially consequences of the mutant state. Its corresponding evoC means are −5.96 and −0.96, with the Ac interval spanning zero. See [full-window values](tables/recount.tsv), [transferred values](tables/transfer.tsv) and [every membership · EC2 preview](../index.html#file/79_same_sites/tables/transferred.rds). P12 diagnostics in this particular table are grouped by the adult comparison, as in the [original methods](../../reviews/audit_primary/methods.md).

## Run a smaller check

From `research/R`, run `Rscript 79_same_sites/section_79h_laptop.R` with data.table, digest and jsonlite. [79h](section_79h_laptop.R) takes [12 data files](tables/local_inputs.tsv) totaling 97,796,399 bytes in this release, plus [the small R files](../verification/external/79_portable_inputs.tsv). It requires neither an EC2 data volume nor Python. It decodes both supplied ZIPs, checks the pool map, reassigns the gain labels and computes the partial DNMT3A slope by [residualizing its predictor](laptop_estimates.R). The [174 estimates](tables/local_estimates.tsv) include 126 for whole windows and 48 on common strand support. The [same-position check](section_79i_from_bed.R) takes the exported coordinates and weights back through the calculation. [Results](tables/bed_estimates.tsv) · [Isolation test and numerical evidence](../verification/external/README.md#same-site-audit)

For a full rebuild, run 79a with the saved [45ae window measurements](../45_acquisition/section_45ae_full_history.R), [53d profiles](../53_sequence/section_53d_strand_scores.R), [55b2 weights](../55_regulatory/section_55b2_export_weights.R) and 56–58 data above. Sections b, c, d, f, g and h can then run independently, e follows d, and i follows b. [79j](section_79j_same_sites_figure.R) needs just the two TSVs from 79g plus ggplot2, dplyr, patchwork, data.table and Cairo. Its [first layout](figures/first_layout.pdf) puts male and female symbols at overlapping vertical positions. Use the [final figure](figures/same_sites.pdf) for reading. Choosing new weights in 55b2 affects 79b, f, g and h and the outputs downstream of those sections. It leaves the unweighted tests in c–e unchanged.
