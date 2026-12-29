# What predicts the amount and composition of modified DNA?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/80_discordance/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the prediction figure](figures/prediction.pdf). Adding H2AK119ub changes at both ages improves prediction of total modified CG and protected CAC more than it improves prediction of the share of 5hmCG. The nuclear RNA terms add the most of the four displayed families for that share. Each number is conditional on the other measurements already in its model. Signal levels can include both genotypes. The exercise predicts regions of these samples and cannot tell us whether an enzyme moved or a mouse would respond.

| Added measurements in the count-based ridge model | Total modified CG | 5hmCG share | Protected CAC |
| --- | ---: | ---: | ---: |
| H2AK119ub | 2.99 | 0.20 | 7.25 |
| H3K27ac | 2.77 | 1.03 | 1.44 |
| Nuclear RNA | 2.06 | 7.99 | 1.04 |
| Compartment PC1 | 1.34 | 1.00 | 1.33 |

Entries are 100 × the increase in Q² on chromosomes withheld from fitting. Compare [the other scales](tables/prediction_plot.tsv) and [the complete set](tables/linear_results.tsv). With ranks, the H3K27ac increment for total modified CG falls from 2.77 to 0.31. The size of a contribution depends on how we express a signal.

## Follow one region

1. [80a](section_80a_regional_DNA.R) uses [the 38 site rule](../38_gene_contacts/sites.R). At chr1 BED start 3,000,000, [113 eligible CpGs](tables/example_CG.tsv) give a mean adult control pool 8 T of 85.52%. The unit is a mean of percentages, not a fraction of all reads pooled across the region. T includes untyped modified calls. H share is 100 × H / (M + H) within each pool. The two measurements respond to different changes in the component fractions.
2. [80b](section_80b_interval_centers.R) creates the [mask · plain TSV](../reading/tables/80_discordance/tables/mask.tsv) used here and the [151,534 smaller locations · EC2 preview](../index.html#file/80_discordance/tables/regions.rds) used for spatial comparisons. The same chromatin preparations contribute to both. [80c](section_80c_chromatin_libraries.R) identifies [78 fragment libraries and 48 tracks](tables/marks.tsv). In [80d](section_80d_count_chromatin.R) keep the right central base of an even-length fragment. [Chapter 46](../46_ring_dna/count_midpoints.R) used the left base. [The two measurement functions](chromatin_profiles.R) count unique endpoints or integrate actual signal widths. The fixed grid includes a partial terminal bin.
3. [80e](section_80e_regional_chromatin.R) divides by readable fragments and uses a half-count before taking log₂. Average log CPM by genotype within [each collection](tables/collection_roles.tsv), then give each collection the same weight. See [the first adult H2AK119ub date](tables/first_date.tsv). [80f](section_80f_regional_context.R) joins by chromosome and fixed start to [the 34v1 table](../34_regional/section_34v1_context_grid.R). Of 87,797 complete 25 kb bins, 86,553 pass the expanded masks and measurement rules. Inspect [each exclusion · EC2 preview](../index.html#file/80_discordance/tables/region_support.tsv.gz) and [the earlier release comparison](tables/release_check.tsv). The latter compares different measurement definitions. For example, 1,784 adult T effects have opposite signs in the two releases even at correlation 0.9991. Inspect magnitude before interpreting small changes.
4. [80k](section_80k_quiet_map.R) joins [26c](../26_background/section_26c_quiet_maps.R) and [26h](../26_background/section_26h_compartment_density.R) measurements of residual chromatin. The map needs sufficient unmarked sequence within a megabase. The DNA comparison then requires at least 20 valid bins. The 2,270 retained megabases cover 84,410 bins. Within these megabases the [quiet map · EC2 preview](../index.html#file/80_discordance/tables/maps.tsv.gz) correlates 0.570 with mean T change, −0.102 with mean H share change and 0.460 with mean protected CAC change. Compare [the fifths](tables/map_fifths.tsv), [within-megabase deviations](tables/map_rho.tsv) and [subsets from the contact review](tables/contact_dna.tsv) at their own spatial scales.

```r
source("80_discordance/regional_fields.R")
regions <- regional_data()
first <- subset(regions, chrom == "chr1" & start == 3000000)
first[c("valid","exact_n","M8","H8","T8","adult_T","adult_share")]
subset(regions, chrom == "chr1" & mb == 3 & valid,
       select = c(start, adult_T, adult_share, adult_ub_raw, ub_map))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/62_80_discordance_README.log)

## Inspect the prediction

[80g](section_80g_predictor_sets.R) constructs [the two ordered designs](tables/model_terms.tsv) and [eight populations](tables/model_support.tsv). To see why signal levels appear in both models, inspect [the feature definitions](regional_design.R). The local sensitivity removes the observed neighborhood mean from predictors and outcomes. The comparison outside ATAC peaks uses the earlier classified sum and requires at least 12,500 retained bases. CAC never serves as a predictor of its own change.

[80h](section_80h_ridge_forecasts.R) fits the other 18 chromosomes and scores [the held chromosome · EC2 preview](../index.html#file/80_discordance/tables/chr1_predictions.tsv.gz). Follow [the training means and scaled penalty](regional_ridge.R) to [the before and after errors · EC2 preview](../index.html#file/80_discordance/tables/linear_blocks.tsv.gz). The chromosome omission interval keeps fits and the full reference mean fixed. It describes sensitivity of the prediction gain to genomic location.

[80i](section_80i_tree_forecasts.R) uses [five groups of chromosomes · EC2 preview](../index.html#file/80_discordance/tables/tree_membership.tsv.gz), [110 boosting iterations](tables/tree_settings.tsv) and separate test files for each outcome. [80j](section_80j_tree_scores.R) joins by chromosome and start. [Comparing models](tables/tree_vs_ridge.tsv) changes both the function being fitted and the chromosomes available for training. [80n](section_80n_prediction_figure.R) redraws the comparison from these saved tables.

[80l](section_80l_collection_precision.R) asks whether having more adult collections can explain their greater predictive contribution. If errors are independent between dates and independent of the underlying change, [between-date covariance](date_reliability.R) estimates the shared signal. With the other model predictors held constant, the estimated repeatable fraction of the residual H2AK119ub mean is 0.40 at P12 and 0.74 in adults. Under these assumptions adult H2AK119ub still explains more residual T variation. [Omissions and other adjustments · EC2 preview](../index.html#file/80_discordance/tables/date_precision.tsv.gz) are sensitivities. A larger adult coefficient does not tell us when the effect began.

### Reproduce the first numerical check

The [first fit](native_ridge/section_80h_ridge_forecasts.R) uses R column means, cross-products and solves. Run it separately after 80g. It writes to `native_ridge/rerun` so the [recommended fit](section_80h_ridge_forecasts.R) and the first recorded results stay intact. [All 24 files](../verification/external/80h_native_replay.tsv) reproduced byte for byte, including [the four chromosome 17 sums](../verification/external/80h_sse_changes.tsv) outside the original tolerance. The largest change to a Q² increment was 7.66 × 10⁻¹³. No model preference or sign changed. [Follow one prediction](../verification/external/check_80h_order.R) through the alternative arithmetic.

## The separate peak question

[80m](section_80m_opposing_signals.R) returns to 19,105 control acetylation peaks. This time take the log **after** averaging CPM within genotype. Require 60 or more adult fragments per mark summed across libraries. Inspect [the 55 exclusions · EC2 preview](../index.html#file/80_discordance/tables/selection_support.tsv.gz), [36 overlapping date allocations](tables/splits.tsv), [quantile boundaries](tables/selection_thresholds.tsv) and [changes on dates excluded from selection](tables/held_means.tsv). A gain of at least 0.5 log₂ units for H2AK119ub and loss of at least 0.5 for H3K27ac define the opposing pair. Other groups use absolute changes below 0.15 or two gains. The alternative rank labels answer a different selection question.

## Execution and dependencies

All header commands run from `research/R`. Sections a and b are independent. Use 01, 03, 04, [22g](../22_ubiquitin/section_22g_early_response.R), 26, 34, [44l](../44_valleys/section_44l_same_summits.R), [45l](../45_acquisition/section_45l_panel.R) and [46c](../46_ring_dna/section_46c_count_fragments.R) before rebuilding from external inputs on EC2. Before c and d set `BAP1_BINS` to the full 194-track HDF5 directory from [02b](../02_chromatin_signals/section_02b_signal_grid.R). In [the library table](tables/marks.tsv) the 48 track paths refer to the default relative destination. The runtime directory can change without changing the filenames. The 78 fragment files have their own source paths. After c and d, run e then f. One additional e run fixes the vector logarithm order for reproducible model inputs.

```bash
BAP1_REGIONAL_LOG=source BAP1_REGIONAL=80_discordance/ordered Rscript 80_discordance/section_80e_regional_chromatin.R
```

Run g → h and g → i, then j and n. Section k needs [the control contact grid](../39_contact_reviews/section_39g1_control_marks.R) and f with the ordered inputs. Section l uses g. Section m needs only b–d and the 22g dates. Use the saved [regional data · EC2 preview](../index.html#file/80_discordance/tables/regional.rds), [ordered chromatin · EC2 preview](../index.html#file/80_discordance/ordered/regional_chromatin.rds) and [fits](../index.html#dir/80_discordance/ridge) to start at a model without recounting. The summaries, band definitions and figure can be inspected locally. See [verification, failed attempts and precision](../verification/external/README.md#regional-dna-and-chromatin), [the original plan](../../investigations/discordance/regional_plan.md) and [the interpretation](../../investigations/discordance/regional.md).
