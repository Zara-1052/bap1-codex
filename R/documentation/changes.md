# If I change one decision, what needs to run again?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/documentation/changes.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Reading guide](../README.md) · [Local inputs and tests](../verification/core/reading/README.md) · [Source and evidence map](../verification/map.html) · [EC2 settings](execution.md)

Use `/data2/codex/research/R` on EC2 as the working directory. The teaching order and the execution order differ. A section can use an earlier measurement from a later-numbered chapter. Its header names the inputs. Start with the last input your decision leaves unchanged. Use a separate working copy of the needed files for a new analysis. Many scripts replace their own tables on a second run.

## From 40 CpGs to one point

Open the [Kirrel3 figure](../38_gene_contacts/figures/Kirrel3.pdf) and [38g1](../38_gene_contacts/section_38g1_follow_Kirrel3.R). Kirrel3 was chosen after looking at the results. Open the saved console results below the code. Use the full EC2 project to rerun the example.

```r
here <- "38_gene_contacts/examples/Kirrel3"
sites <- read.delim(file.path(here, "site_counts.tsv.gz"))
bins <- read.delim(file.path(here, "pool_bins.tsv.gz"))
peak <- subset(bins, from_top == 1 & offset == 8)
stopifnot(nrow(peak) == 1L)
one <- subset(sites, offset == peak$offset & start == peak$start)
head(one[c("sample_id","pos","M","H","T","C")])
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/02_documentation_changes.log)

This is the first adult female control in batch 1. The highest P20 H3K27ac interval begins at chr9 position 34,900,000 on the zero-based grid. At the first measured CpG, 13 of 17 calls are 5hmC. The denominator is T + C, all modified plus unmodified calls. T includes untyped modified calls. Each CpG contributes one percentage to the interval, even when their depths differ. The original file used single precision. The [summation](../38_gene_contacts/site_means.R) repeats that rounding within the interval.

```r
source("shared/measurements.R")
source("38_gene_contacts/site_means.R")
h <- with(one, float32(100 * H / (T + C)))
observed <- site_means(cbind(H = h), one$start)
stopifnot(observed$n == peak$n, observed$means[1, "H"] == peak$H)
peak[c("start","n","H","F","tail","weight")]
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/02_documentation_changes.log)

The 40-CpG mean is **40.73% 5hmCG**. The 5hmCG share is **64.06%** of the two typed modifications, computed as `100 * H / (M + H)` from the interval means. See the [reference CpGs · plain TSV](../reading/tables/38_gene_contacts/examples/Kirrel3/reference_CpGs.tsv) and [discarded intervals](../38_gene_contacts/examples/Kirrel3/selection.tsv) before changing the denominator.

Kirrel3 has 109 eligible positions. Each of the top 21 contributes +1/21 and each of the bottom 21 contributes −1/21. The 67 middle positions still enter the whole-gene rank. Within each adult sex and batch the subtraction is mutant minus control. Average the four paired differences after comparing the two tails.

```r
a <- read.delim(file.path(here, "adult_by_position.tsv.gz"))
pairs <- with(a, tapply(H * weight, list(sex, batch), sum))
pairs
mean(pairs)
```

[Saved console output · example 3](../verification/core/reading/walk_bf3jrf6f/02_documentation_changes.log)

The resulting [high-minus-low difference](../38_gene_contacts/examples/Kirrel3/adult_high_minus_low.tsv) is **+1.845 points** for 5hmCG and **−1.564 points** for share. A gene can have more modified DNA locally and a smaller 5hmCG share. The [full population](../38_gene_contacts/section_38g3_scale_contrasts.R) addresses how often the same pattern appears across genes.

### If the position choice changes

| Choice | Start here | Recalculate next |
|---|---|---|
| Change the within-gene tail fraction just for the [age figure](../96_gene_development/figures/age_effects.pdf) | In [96gd01](../96_gene_development/section_96gd01_fixed_fifths.R), change `within_parts`. Keep `gene_parts` fixed for the gene selection. | [96gd02](../96_gene_development/section_96gd02_age_changes.R) recomputes the pool levels and contrasts. [96gd03](../96_gene_development/section_96gd03_age_figure.R) draws the new data. [96gd04](../96_gene_development/section_96gd04_amount_balance.R) compares amount and share. |
| Change which genes can enter the analysis | [38f1](../38_gene_contacts/section_38f1_scale_population.R) sets the minimum of six eligible positions and requires a finite external adult granule RNA value. Inspect [both failures · plain TSV](../reading/tables/38_gene_contacts/tables/scale_candidates.tsv). | Revisit [38f2](../38_gene_contacts/section_38f2_other_ranking.R), [38g2](../38_gene_contacts/section_38g2_ranking.R), 38g3 and [the fifths](../38_gene_contacts/section_38h1_fifths.R). Rerun 96gd01–04, then review any [reported comparisons](../97_gene_discussion/README.md) that use this population. |
| Change the gene-body grid, CpG minimum or visibility rule | [38a](../38_gene_contacts/section_38a_sites.R) assigns sites. [38c](../38_gene_contacts/section_38c_grid.R) applies the grid, neighborhood, ten-CpG and denominator requirements. | Regenerate the position-linked [states](../38_gene_contacts/section_38d1_states.R), [normal activity](../38_gene_contacts/section_38d2_normal_activity.R) and [local RNA](../38_gene_contacts/section_38e1_local_RNA.R) before 38f1. [38g1](../38_gene_contacts/section_38g1_follow_Kirrel3.R) checks the path for one gene. |

The [edit test](../verification/core/reading/change_72b29d77a/tail_membership.tsv) widened the local tails from fifths to quarters in a separate copy. The 584 gene identities stayed fixed. An additional 679 intervals per side brought each tail to 3,120. All [160 means](../verification/core/reading/change_72b29d77a/pool_checks.tsv) agree with direct averaging from the input grid. This exercises the code. The original comparison uses fifths. In the historical ranking a tie is settled by input order. [38g2](../38_gene_contacts/section_38g2_ranking.R) keeps the actual boundary ties by reference.

## If an RNA filter changes

Use [14b](../14_perturbations/section_14b_crosswalk.R) for transcript assignments. Use [14c](../14_perturbations/section_14c_directions.R) for control expression, direction, length and block size. In 14c the worked example uses `brd4_loss`, loss direction, `long_genes = FALSE` and seven control libraries. The name refers to the published long-loss panel. A separate 100 kb analysis changes the background.

```r
p <- read.delim("14_perturbations/tables/selected_direction_metrics_verified.tsv")
subset(p, stage == "adult" & panel == "brd4_loss" & direction == "loss" &
          !long_genes & population == "selected",
       select = c(threshold, n, n_concordant, conditional_difference,
                  conditional_ci_low, conditional_ci_high))
```

[Saved console output · example 4](../verification/core/reading/walk_bf3jrf6f/02_documentation_changes.log)

Increasing `minimum_control` in the worked example from 10 to 50 changes 64/91 to 58/81 concordant genes. The unlisted group falls from 15,179 to 9,642. The adjusted excess decrease changes from 0.422 to 0.414 log₂ units. See [which selected genes left](../verification/core/reading/change_72b29d77a/excluded_at_50.tsv) and [both settings in all four mappings](../verification/core/reading/change_72b29d77a/thresholds.tsv).

- The sweep in 14c.5 already runs both thresholds. To add another one, edit the cutoff vector there too. Refit [the decile indicators and genomic block covariance](../14_perturbations/gene_comparisons.R) on the new population. Do not reuse the earlier design after removing rows.
- If a transcript assignment changes, rerun 14b before 14c. Follow the affected library scores, state matching, figures and interval checks in [14d–k](../14_perturbations/README.md#from-genes-to-animals). Those analyses have their own eligibility rules. The measured Bap1 RNA effects in [10d](../10_rna/section_10d_genotype.R) and [10e](../10_rna/section_10e_exon_counts.R) stay fixed when only a published panel changes.

## Other decisions with downstream effects

| Decision | Measurements to revisit | Outputs to revisit |
|---|---|---|
| Change an adult donor assignment | [01f](../01_measurements/section_01f_donors.R), [donor crosswalk](../01_measurements/tables/deep_EM_evoC.tsv) and [02c](../02_chromatin_signals/section_02c_k36_identity.R). Distinguish changing a contributor label from moving a measured library to a different pool. | Check the [57a strand archive](../57_em/section_57a_paired_release.R) and [79a alignment](../79_same_sites/section_79a_common_positions.R) before recomputing paired results. If the pool order changes too, rebuild every offset-indexed count array from [01](../01_measurements/README.md) onward. |
| Exchange or exclude the two disputed early marks | Preserve filenames. [02d](../02_chromatin_signals/section_02d_early_Z_identity.R) creates three rosters. [02e](../02_chromatin_signals/section_02e_developmental_labels.R) holds scale fixed. | [02f](../02_chromatin_signals/section_02f_rescaled_sites.R) and [02g](../02_chromatin_signals/section_02g_rescaled_contrasts.R) repeat scaling. See [other affected chapters](../02_chromatin_signals/README.md#two-early-h2az-libraries). No assignment is proven by a signal profile. |
| Change the first or last included base | [07b](../07_regional_counts/section_07b_boundaries.R) defines the span. [07c](../07_regional_counts/section_07c_recount.R) counts eligible sites again. | [09a](../09_endpoint_effects/section_09a_retest.R) refits the tested family, so a gene can change q without a change in its counts. Repeat [09c–e](../09_endpoint_effects/README.md) and [46ab](../46_ring_dna/section_46ab_peak_contribution.R) for the respective summaries. For chromatin peak coordinates see [23co](../23_peak_coordinates/README.md). |
| Change a total-modification equivalence margin | Keep the original count and coefficient tables. Change `margins` in [09c](../09_endpoint_effects/section_09c_equivalence.R). | Refit both one-sided tests and the adjusted families. Revisit [09d](../09_endpoint_effects/section_09d_peak_and_gene_figures.R), [09e](../09_endpoint_effects/section_09e_early_groups.R) and [the corresponding slide](../97_meeting/section_97mt08_pool_and_endpoint_decisions.R). Keep the original one-point column for sections that request it explicitly. |

## Look up another output

[Sections](../verification/sections.tsv) lists command lines, nearest guide and coverage rows. [File dependencies](../verification/consumers.tsv) pairs a writer with a reader when both name the same saved file. [Imports](../verification/core/imports.tsv) identifies a section's shared calculations. For example, from `research/R` run

```r
uses <- read.delim("verification/consumers.tsv")
subset(uses, path == "38_gene_contacts/tables/scale_input.rds",
       select = c(writer, write_line, reader, read_line))
```

[Saved console output · example 5](../verification/core/reading/walk_bf3jrf6f/02_documentation_changes.log)

Use the result to find the next line to read. An imported function can also open data by chromosome, sample, version or an environment setting. Search the filename or its stable stem in VS Code and check the relevant guide for those routes. [The file calls · EC2 preview](../index.html#file/verification/core/file_calls.tsv.gz) include unresolved arguments. A path match alone cannot prove a branch executed or that an output must change.
