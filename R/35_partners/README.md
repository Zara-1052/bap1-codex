# 35 · Which genomic neighbor responds more like the center?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/35_partners/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Physical partners figure](figures/physical_partners.pdf) · [Figure calculation](section_35h_contact_figure.R) · [Early control comparison](tables/choice_P13_ice_ctrl.tsv) · [Numerical checks and limitations](../verification/contacts/35.md)

Take one 25 kb interval, then look the same distance to its left and its right. Use P13 control Hi-C to choose the more frequently contacted side. In the adult assay compare the DNA response at the center with the responses of both neighbors. The left and right positions are equally distant and can have quite different local chromatin.

Across **2,601,998 triples at 84,721 centers** with at least twofold contact preference, the preferred partner had the closer change in 5hmCG share **57.2%** of the time. The chromosome bootstrap range is 56.8–57.7%. Average absolute error fell by 0.402 percentage points. The [classified sum](../34_regional/README.md) has a smaller win rate of 52.9%. The underlying comparison is descriptive and uses bulk tissue. A shared compartment state, activity, cell mixture or another correlated feature could generate the association.

## Follow one measurement

1. [35a](section_35a_regional_contacts.R) starts with the original [5 kb maps](../32_promoters/section_32b_maps.R) and [visibility estimates](../32_promoters/section_32h_promoter_weights.R). Each 25 kb bin needs support from four of five children. [The arithmetic](regions.R) divides the weighted sum by the number of eligible child pairs and then by the chromosome, library and distance mean, including zero-count pairs. Gaps remain missing. [P13 expectations · EC2 preview](../index.html#file/35_partners/tables/band25_P13_ice.tsv.gz).
2. [35d1](section_35d1_response_pairs.R) assigns the adult DNA changes and the [early control domains · EC2 preview](../index.html#file/35_partners/tables/domains.tsv.gz). The columns `fraction_b1` and `fraction_b2` are the changes in 5hmCG share, in percentage points, in two different batches. The first direction uses batch 1 at the center and batch 2 at the neighbors. The reverse direction swaps the batches. A separate control reverses just the male genotype contrast.
3. [35d2](section_35d2_equal_choices.R) evaluates distances of 100 kb through 2 Mb every 25 kb. The [eligibility rules](partner_choice.R) exclude tied contacts. The five map panels include controls and mutants at each age with ICE and the early control raw-count sensitivity. In the first comparison, 1,429,436 of 6,760,369 possible triples lack complete support and 561 have a contact tie. [Counts by chromosome](tables/choices/P13_ice_ctrl_support.tsv).
4. [35d3](section_35d3_partner_response.R) scores a molecular tie as half a win, averages both measurement directions, then averages over distances at a center and finally over centers. The [first center](tables/choices/early_distances.tsv) shows how each distance contributes. A different question gives each **triple** the same weight and is retained under `win_fraction_unweighted`. The two sign-agreement columns use only the first orientation.

From `research/R` inspect the three positions behind the first twofold comparison. The row numbers index [the shared DNA grid · EC2 preview](../index.html#file/35_partners/tables/responses.rds). The map row numbers, in contrast, must be derived from the genomic coordinate.

```r
library(data.table)
z <- readRDS("35_partners/tables/choices/P13_ice_ctrl/chr1.rds")
d <- readRDS("35_partners/tables/responses.rds")
one <- z$links[which(z$keep$twofold)[1]]
d[c(one$left, one$center, one$right),
  .(chrom, start, end, domain, ncg, fraction_b1, fraction_b2)]
map <- readRDS("35_partners/tables/band25/P13_ice_chr1.rds")
center <- d$start[one$center] %/% 25000L + 1L
map$oe[c(center - one$distance, center), one$distance, 1:3]
one$prefer_right
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/17_35_partners_README.log)

The map stores the higher-coordinate position as an offset from the lower-coordinate one. Thus those two rows give left-to-center and center-to-right contacts. The [first examples](tables/choices/early_example.tsv) list coordinates in bases.

## Does the association require the actual contact direction?

Translating the source of the contact choice by half a chromosome leaves 1,960,665 triples. The shifted direction wins 49.9% of comparisons for 5hmCG share. On the same subset the actual direction wins about 57.1%. If both partners stay inside the center's early control domain the rate is 60.2%. With both outside that domain the rate is 56.3%. The [threshold, separation and domain tests](tables/choice_P13_ice_ctrl.tsv) examine overlapping populations. The [integer PC1 check](tables/choices/P13_ice_ctrl_exact.tsv) changes some of their memberships.

**A smaller error could arise from less variable partners.** [35e1](section_35e1_independent_pairs.R) independently recovers every twofold choice by searching one distance at a time. [35e2](section_35e2_adjust_partner_effects.R) predicts each batch from other chromosomes and saves the remaining signal. [35e3](section_35e3_partner_covariance.R) centers the two directions separately on each chromosome. The excess covariance is divided by the center's standard deviation and the pooled standard deviation of the two alternatives. This puts both partners on the same scale. For change in share the [scaled advantage](tables/partner_covariance.tsv) is 0.215 before adjustment and 0.027 after both ages of chromatin, DNA and nuclear RNA enter. Interpreting residuals depends on the model and the precision of these assays.

[35f](section_35f_histone_and_ch.R) tests the same choices using [other histones and non-CG measurements](tables/partner_chromatin.tsv). Histone measurements come from separate halves at the center and neighbors. The deep and pilot DNA comparisons can share animals. The workbook RNA calculation in 35d1 uses [gene starts · EC2 preview](../index.html#file/35_partners/tables/rna_assignments.tsv.gz), whereas 35e2 contrasts all assigned nuclear fragments with [different sample groups](tables/split_rna.tsv). The two RNA results have different genomic support.

## Does continuous weighting improve prediction?

[35b](section_35b_partner_measurements.R) assigns both neighbors equal weight and calculates how much each estimate changes under contact weighting. For contact strengths R and L, the increment equals (R − L) / (R + L + 0.2) times half the right-minus-left molecular difference. Missing translated contacts supply no increment. For binary partner choice, missing translated directions exclude the row from **both** comparisons. [Field names](tables/mirror/fields.tsv) · [Sampled direct estimates](tables/mirror/P13_ice_ctrl_checks.tsv).

[35c](section_35c_contact_prediction.R) requires at least half of the distances in each band. The early control fit keeps 68,910 centers. The [gain in held-out Q²](tables/mirror_gain_P13_ice_ctrl.tsv) for adult share from early partner information is 0.00243 relative to the same equal-weight neighbors and geometry. [35g](section_35g_histone_forecasts.R) adds the 25, 50 and 75 kb flanks and [tests disjoint histone halves](tables/mirror_histone_gains.tsv). These gains quantify prediction beyond a specified baseline. The binary comparison asks only which neighbor is closer.

The [promoter tests](../32_promoters/README.md) in the lower panels ask about RNA prediction. At 10,324 genes the incremental gain for contact preference is about 0.0020 and on the reserved chromosomes it is slightly negative. Distinguishing activity inside and outside a gene has a larger effect. See [the plotted promoter gains](tables/plot_promoters.tsv) and [individual Hi-C library ratios](tables/plot_libraries.tsv). The [gene-specific 5 kb comparison](../38_gene_contacts/README.md) and [independent matching study](../39_contact_reviews/README.md) use different genomic scales and support rules.

[All direct prediction checks](../verification/contacts/35.md#individual-forecasts-and-residuals) include the complete 35e2 and 35f residual matrices and every individual 35c and 35g held-out prediction. The earlier summary files omit those arrays.

## Rebuilding a result

Work from `research/R`. The [original study](../../investigations/contacts/contacts.md) and [methods](../../investigations/contacts/hic_methods.md) document the development of these exploratory tests. Chapter 35 uses the [shared software settings](../documentation/execution.md). The figure alone can be regenerated locally with R, data.table, ggplot2, patchwork, Cairo and DejaVu Sans. The matrices and models require more memory and the numerical environment described for [chapter 34](../34_regional/execution.md). They were run on EC2.

```sh
Rscript 35_partners/section_35h_contact_figure.R
```

- To start from the saved maps, use [35a products](../index.html#dir/35_partners/tables/band25) with [34f](../34_regional/section_34f_amount_and_share.R). To regenerate those products, first complete 32a–h and then 35a. The four profiles require both ages, six libraries per age and raw and ICE conventions.
- Run 35b then 35c for continuous adjustment. [The program defining each baseline](partner_prediction.R) takes the [34k1 predictor definitions](../34_regional/axis_models.R) and [34l age variables](../34_regional/age_fields.R).
- Run 35d1 on EC2 using the original early consensus TSV under `repos/mariner_hi-c/tads/results/early/consensus`, [33a](../33_compartments/section_33a_joint_pc1.R), [32g](../32_promoters/section_32g_promoter_context.R) and 34d–f. Then 35d2 builds the [saved choices](../index.html#dir/35_partners/tables/choices) and 35d3 produces summaries. A different boundary set changes the affected 35d2 masks, 35d3 and its comparisons.
- For the second enumeration use 35e1 after 35a, then 35e2 with 35d1 and [34r1–4](../34_regional/README.md), then 35e3. [The shared estimators](partner_covariance.R) also support 35f after [34v1](../34_regional/section_34v1_context_grid.R). Run 35g separately with the 35a and 34v1 inputs. The model tests resample chromosomes, holding the measured libraries fixed.
- The figure uses outputs of 35d3, 35e3, 32k, 32m and 32n. The inputs and displayed values for all four panels are available in [the plot tables](../index.html#dir/35_partners/tables) and the [figure script](section_35h_contact_figure.R).
