# 57 · Does the deep adult assay confirm the strand comparison?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/57_em/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The original measurement was returned from Expanse in a [compressed binary archive](../../investigations/em_strands/input/cg_strands.zip). The four male pilot samples and the eight pooled adult libraries provide different measurements. These pools contain the same 24 animals as the adult evoC set. Agreement across these assays cannot supply new biological replication.

## Inspect one site

[57a](section_57a_paired_release.R) reads the submitted coverage and C percentage in hundredths on each side, in the order of the [56a request · EC2 preview](../index.html#file/56_direction/tables/sites.tsv.gz). It checks the site list, 24 donor tags, eight library names, eight independent pUC19 signatures and the genomic context on both the actual and shifted grids. [Library evidence](tables/export.tsv) gives the sample order and maximum rounding discrepancy. With no depth reaching 10,000, every positive slot admits a single integer C count. A zero-depth slot is missing.

```r
x <- readRDS("57_em/tables/paired.rds")
i <- which(x$panel$tail & x$min_depth >= 3)[1]
x$panel[i, 1:7]
x$depth[i, , ]
x$hundredths[i, , ] / 100
x$methylated[i, , ]
x$percent[i, , ]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/31_57_em_README.log)

Among 211,420 distinct requested sites, 208,320 have both strands in all eight libraries. [Coverage thresholds and one-pool omissions](tables/R_depth.tsv) show 193,317 at depth three and 160,937 at five. For the comparison on matched chromatin groups continue to [55i](../55_regulatory/section_55i_weighted_dyads.R). Its independent [rounded-percentage check](../55_regulatory/section_55j_depth_and_rank.R) reads the ZIP directly.

Run `Rscript 57_em/section_57a_paired_release.R` from `research/R` after [56a](../56_direction/section_56a_em_targets.R), [53d](../53_sequence/section_53d_strand_scores.R), [66a1](../66_noncg/README.md), [50d](../50_assay_controls/README.md) including the connected control tables, and [01](../01_measurements/README.md). A local copy of the ZIP and the full mm10 BSgenome suffice with the saved tables. The eight genome-wide methylKit exports are absent on EC2. The actual input begins at the ZIP and [the exact comparisons](../verification/external/57a.tsv) cover every released observation. See [the original methods](../../investigations/em_strands/methods.md).

## How the two strands enter the adult model

The [prior test](../../investigations/em_strands/plan.md) concerned the adult EM sign and a stronger reduction on normal gains than at stable regions. Further comparisons follow prior work on other assays and are exploratory. For the main estimate, [57c](section_57c_em_coefficients.R) takes the modified percentage on the reference C minus the percentage on the complementary strand. A single observation is one covered dyad in one pool. It regresses this signed difference on forward minus reverse DNMT3A preference, including DNMT3B, TET, DNMT1 and two shifted controls. [The model](strand_model.R) standardizes each orientation over all 4,096 contexts at the [53d](../53_sequence/section_53d_strand_scores.R) step. The slope uses that single-orientation SD. `mean_T` and `discordance` use different outcomes. The latter assumes independent strand draws and cannot establish a duplex state.

[57d](section_57d_pair_intervals.R) subtracts control from mutant, retaining the same chromosomes and pool assignments on both sides. At normal gains, the strand slope changes by −1.484 percentage points per score SD. The 95% genomic interval is [−1.546, −1.421] and the four-pair interval is [−1.549, −1.418]. The change is −0.204 at stable windows. The genomic and pool intervals ask different questions about these repeated screens. The two P12 suffixes used to screen a given adult pool do not add adults. [Pool estimates · EC2 preview](../index.html#file/57_em/tables/pools.tsv.gz) · [Coverage · plain TSV](../reading/tables/57_em/tables/support.tsv) · [Contrasts · EC2 preview](../index.html#file/57_em/tables/effects.tsv.gz) · [Omission arrays · EC2 preview](../index.html#file/57_em/tables/omissions.rds)

```r
source("57_em/strand_model.R")
z <- em_panel()
sites <- screen_sites(z$panel,"12")$gain
i <- em_selection(z,"ctrl_M1",sites,"each1")
x <- strand_design(z$panel)
y <- em_responses(z,"ctrl_M1",i)
head(cbind(z$panel[i,1:3],x[i,"A"],y))
lm.fit(x[i, ],y[,"strand_T"])$coefficients["A"]
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/31_57_em_README.log)

[57b](section_57b_control_labels.R) and [57e](section_57e_independent_qr.R) are a separate route. They read [45a tiles](../45_acquisition/section_45a_windows.R) by coordinate, [supply the control fields · EC2 preview](../index.html#file/57_em/tables/reference_labels.tsv.gz), re-extract both [8-mers · EC2 preview](../index.html#file/57_em/tables/independent_words.tsv.gz) from the FASTA, rebuild the predictors from workbooks, and recover the response from the original ZIP by byte weights. Compare [all 96 QR fits](tables/R_fits.tsv) to 57c. Rebuilding this route requires the original EC2 files. The saved 57a and 53d data suffice for 57c and d. The [comparison evidence](../verification/external/README.md#oriented-dna-measurements) covers both routes. Continue to [58](../58_evoc/README.md) for the separate chemical contributions and measurements in juvenile tissue.

## Place the same dyads in other assays

[57f](section_57f_external_strands.R) retrieves each forward C at its own coordinate on the 53e grid and checks the unshifted and shifted motifs. The external measurements come from [56d and f](../56_direction/README.md), [68d](../68_nanopore/README.md) and [62k](../62_mixture_critique/section_62k_map_dyads.R). The expected pooled fields come from [58a](../58_evoc/section_58a_expected_sums.R), which can run before 57f. [The registry · EC2 preview](../index.html#file/57_em/tables/reference_P39.rds) includes four He WGBS mice and their separately summed TAB lanes. [Coverage](tables/links_P39.tsv) varies across assays. The eight [P0 samples · EC2 preview](../index.html#file/57_em/tables/Li0.rds) did not enter this P39 comparison. They are a separately checked extension. [External strand levels](outside_profiles.R) supply the WGBS and nanopore choices in [58l](../58_evoc/section_58l_two_coordinates.R).

## Which side changes?

[![The measured EM slopes and strand differences](figures/strand_change.png)](figures/strand_change.pdf)

Start with the [figure data](figures/figure_strands.tsv). The normal-gain group in panel B has **20,797 to 21,849 CpGs** per assignment. The control means are 76.83% and 68.11%. In mutants the strand with higher DNMT3A preference falls by 3.57 percentage points. Its partner falls by 0.37. The gap changes by **−3.20 [−3.43, −2.98] points**, with uncertainty across four matched pairs. In the lower-acetylation group in normal gains both sides instead increase, by 5.37 and 6.61. The gap narrows there too.

1. [57g](section_57g_plasmid_orientation.R) fits the sequence model to the [50d positive control](../50_assay_controls/README.md). Under all seven masks, the interval on the genotype change in the A slope includes zero. Examine the [circular sequence and exclusions](tables/plasmid_mask.tsv) before interpreting [the fits](tables/plasmid.tsv). A methylated plasmid cannot test every source of genomic bias.
2. [57h](section_57h_favored_strands.R) chooses the larger score, then requires at least three observations on each strand in all eight pools. This is the `strong`, `all3` comparison. The unthresholded `all` orientation keeps the forward C first. [Dyad calculations](oriented_dyads.R) also distinguish the chance of discordant independent draws from the direction of that discordance. Both can change the difference of marginal percentages. See [numerators · EC2 preview](../index.html#file/57_em/tables/sides_numerators.tsv.gz), [observed means · EC2 preview](../index.html#file/57_em/tables/sides_observed.tsv.gz) and [groups with under 100 sites after a chromosome omission](tables/sides_omitted.tsv).
3. [57i](section_57i_pair_contrasts.R) pairs the changes in the same individuals across regions. [57j](section_57j_strand_figure.R) checks the assignments before plotting the [continuous model](figures/figure_coefficients.tsv) and [all 72 points](figures/points.tsv). The [earlier image log](../../logs/em_figure.log) precedes a [label adjustment](../../logs/em_figure_clean.log). Only the latter image survives.
4. [57k](section_57k_label_exchange.R) rotates adult genotype jointly across both assays and recomputes the screen on the independent 0.5% sample. The real genotype assignment gives the most negative A slope change in normal gains, and the most negative gain-minus-stable difference, for both depths. [One of 16](tables/exchange_counts.tsv) is the smallest attainable inclusive tail fraction. These are continuous regression coefficients. The thresholded gap in panel B is a different statistic.

For the first male comparison, follow a single sampled CpG on chromosome 1 at zero-based position 5,024,747. In the control the forward C reads 100% and the reverse 75%. The gap is 25 points. In the mutant it is about 12.38 points.

```r
source("57_em/oriented_dyads.R")
em <- em_panel()
target <- readRDS("57_em/tables/side_targets.rds")[["12"]][["gain strong all3"]]
pair <- strand_pairs(em,"M1",target$rows,target$sign)
head(data.frame(em$panel[pair$rows,1:3],preferred=pair$high,opposite=pair$low))
table(sign(round(pair$high[,1]-pair$low[,1],8)))
```

[Saved console output · example 3](../verification/core/reading/walk_bf3jrf6f/31_57_em_README.log)

## Does the change extend beyond sequence?

[57l](section_57l_shared_signal.R) uses the product of the male and female observations at one CpG. This separates their shared pattern from noise specific to one pool. [57m](section_57m_shared_magnitudes.R) averages products over screens, then takes the root when defined. At normal gains the shared strand magnitude declines from 12.53 to 9.12 points. After removing the mean for each exact 8-mer the change is from 9.21 to 7.01. [Negative products and undefined ratios](tables/shared_unavailable.tsv) remain visible. This calculation measures what the two sexes share, including potentially common technical effects. [56g](../56_direction/section_56g_flank_partition.R) supplies the per-base comparison for [the component slopes](tables/components.tsv).

[57n](section_57n_proportional_change.R) tests a simpler explanation. A larger starting gap might allow a larger absolute decline under the same proportional change. The mutant-to-control A slope ratios are 0.642 at gains, 0.572 at stable sites and 0.696 at losses. Both differences from gains have genomic intervals including zero. Within gains the joint H3K4me3/RING1B increase and lower-acetylation groups have ratios of 0.454 and 0.635. Their difference is −0.181 [−0.249, −0.113]. Compare [ratios of means](tables/ratios.tsv) with [means of ratios](tables/scales.tsv) and inspect [training on the other chromosomes](profile_scale.R).

## Does the age comparison predict the genotype comparison?

[57o](section_57o_same_sites.R) restricts comparisons to identical CpGs. [57p](section_57p_compare_changes.R) estimates similarities after different control adjustments. For centered observed changes at normal gains the similarity to He aging is +0.078 for strand differences and −0.119 for means. Using products across replicates gives +0.698 and −0.364. The estimates depend on small second moments. [475 flags · plain TSV](../reading/tables/57_em/tables/partners_flags.tsv) identify weak baselines, ratios with unavailable denominators and similarities above one in magnitude in at least one calculation. See [the paired values · EC2 preview](../index.html#file/57_em/tables/partners.tsv.gz), [the method](linked_profiles.R) and [interpretive limits](../../investigations/em_strands/age.md).

[57q](section_57q_age_orientation.R) uses one seven-week and one 79-week mouse to choose a side. With a minimum 20-point separation, the difference of age changes drops from 41.69 points in those mice to 3.14 [2.67, 3.61] in the other two. The adult mutant change is less negative on the same side, giving a +1.15 [1.00, 1.30] point gap change. The mean increases with age but decreases in mutants. This test followed the covariance comparison. The [16 combinations · EC2 preview](../index.html#file/57_em/tables/empirical_screens.tsv.gz) reuse the same four external mice. [Sensitivity to orientation and depth · EC2 preview](../index.html#file/57_em/tables/empirical.tsv.gz).

## What if the two contexts are identical?

[57r](section_57r_matched_support.R) compares loci with the same sequence distribution. It also balances measurements from the other batch and, on narrower support, other animals. [57s](section_57s_matched_outcomes.R) uses the resulting [weights · EC2 preview](../index.html#file/57_em/tables/balance_weights.rds) and refits the slope after each genomic deletion, keeping the matching fixed. The gain-minus-stable slope change shifts from −1.253 unweighted to −0.487 after balancing DNA levels, gap and amount changes. The joint fit on external support gives −0.372. The evaluation pools still differ in their starting values. [All measured contrasts · EC2 preview](../index.html#file/57_em/tables/balance.tsv.gz) · [136 support records](tables/balance_support.tsv).

**Correction to the two unthresholded strand means.** The historical rule assigned a direction to 37 self-complementary words owing to separate standardization of the two columns. At chr1 position 9,908,845, the word CAGCGCTG reads identically on both strands. A score difference of 3.82 × 10⁻¹⁷ made the forward strand appear favored. This affects [3,130 requested positions](historical/orientation/affected_dyads.tsv) and 2,738 pass depth three. For a tie the original formula assigns the mean to each side. Section 57s now detects ties directly from the published activities. [57s2](section_57s2_tied_contexts.R) reconstructs the historical diagnostic separately. It is optional.

The [largest absolute change](tables/orientation_changes.tsv) is 0.03253 points after averaging and 0.07457 [within a screen](tables/orientation_by_screen.tsv). No sign or interval decision changes in 204 summaries. All slopes, matches and the strong-preference figure are unchanged. [54e](../54_enzyme_controls/README.md) discusses a distinct count in which a tie leaves the directional analysis entirely.

## Run the follow-ups

From `research/R`, use the command in each header. After 57a–f run g as an independent control, h → i → j for the main figure, and k from the full 45a tiles. For shared profiles run 56g → 57l → m → n. For external measurements run 57o → p and separately q. Run r → s after 57a, c, f and i. The ordinary calculations read saved tables and arrays, except g also needs the plasmid FASTA and k reads about 3 GiB of tiles. Use EC2 for those and full rebuilds. The saved [figure](figures/strand_change.pdf), 57j and summary tables are portable. The [comparison guide](../verification/external/README.md#adult-em-strand-models) separates test data from original results.

## Do both kinds of local difference shrink together?

[57t](section_57t_local_rescaling.R) tests a prediction of a common change of scale across a pair of nearby CpGs. Start with [the local contrast in 57x02](../57_alternatives/section_57x02_local_dilution.R) and its [worked example](../57_alternatives/README.md#trace-one-neighbor). The earlier calculation sets the direction with the other control of the same batch. Using [six choices · plain TSV](../reading/tables/57_em/tables/rescaling_screens.tsv) gives cross-product ratios from 0.643 to 0.726 across all separations in normal gains. The expectation is one under common rescaling. Comparing the larger strand gap with the smaller strand gap at two locations is a separate test. All six of these [residual intervals · plain TSV](../reading/tables/57_em/tables/rescaling.tsv) include zero. The selected CpGs need only be consecutive in the sampled window. Run t from 57a, f and 57x02.
