# 36 · Does DNA modification follow the same developmental changes as chromosome contacts?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/36_architecture/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Compare the same locations across ages](figures/matched.pdf) · [Follow the sites inside a megabase](section_36h4b_exact_pc1.R) · [Test prediction on other chromosomes](figures/range.pdf) · [Inputs and execution](execution.md) · [Agreement and remaining gaps](../verification/contacts/36.md)

**A large part of the compartment transition occurs in both genotypes. The difference in 5hmCG between the same two sets of regions grows less in the mutants.** An early shift in the Hi-C measurements helps explain why looking only at the adult difference could give a different impression.

## Start with healthy granule nuclei

A region can contact a different part of its chromosome without changing the CpG content of its partners. It can also gain CpG-rich partners without changing typical genomic distance. We use two separate measurements.

- **Partner CpG density** is the number of CpG dinucleotides per million valid adjacent bases in the sequences reached by a contact. The score weights each partner by contact count and omits self-contacts. It uses sequence alone. [36a3](section_36a3_sequence_density.R) derives the denominator from mm10 and [36c2](section_36c2_lab_profiles.R) shows how one control library supplies its weights.
- **Contact range** is log₂ of the ratio of cis contacts at distances ≥10 Mb to those at 1–9 Mb. [36f1](section_36f1_contact_range.R) measures this ratio on the common genomic grid. An increase can reflect either side of the ratio.

Regional labels come from normal mouse granule nuclei in the [Tan atlas](../../investigations/architecture/literature.md). [36b1](section_36b1_granule_cells.R) finds 6,005 passing mouse cerebellar cells, of which 4,729 have a granule label. [36c1](section_36c1_normal_profiles.R) makes the primary comparison between 287 C57BL/6J granule nuclei at P14 and 334 at P56. The [preparation sheet](tables/animals.tsv) lists just two mice at each age. Grouping by chronological age avoids defining the primary trajectory from structural classes based on the very contact data being tested.

The atlas uses nonoverlapping windows centered at multiples of 1 Mb. A site at 6,500,000 bp falls in the window centered at 7,000,000. The source `idx` is zero-based across chromosomes. The [reference table · EC2 preview](../index.html#file/36_architecture/tables/reference.tsv.gz) joins the published scores with [PC1](../33_compartments/section_33a_joint_pc1.R) and [trans A/B preference](../33_compartments/section_33g3_trans_profiles.R). There are 1,691 autosomal regions with a known CpG fraction, support in at least 90% of passing cells, at least 32 clean 25 kb PC1 intervals and at least eight supported 100 kb trans intervals.

## Compare the same genomic locations

[36d1](section_36d1_maturation.R) first asks whether lab PC1 age changes align with normal partner CpG changes. Correlations are +0.760 in controls and +0.714 in mutants. The P13 and adult genotype differences both oppose the normal trajectory. The difference of age slopes is +0.0059 PC1 per SD of normal change, with a 95% library interval of −0.0092 to +0.0211. Those correlations describe locations. The interval concerns the twelve Hi-C libraries.

The **matched analysis was exploratory** and followed the continuous result. [36h1](section_36h1_match_windows.R) pairs a normal gain and loss on the same chromosome, using coverage, central and nearby CpG composition and average normal architecture. The two windows need not contact each other. Of 403 gain and 395 loss candidates, 213 pairs meet all requirements. Inspect every [candidate · EC2 preview](../index.html#file/36_architecture/tables/match_candidates.tsv.gz), [attempted pairing · EC2 preview](../index.html#file/36_architecture/tables/match_opportunities.tsv.gz) and [final pair · EC2 preview](../index.html#file/36_architecture/tables/matched.tsv.gz). [36h2](section_36h2_matched_effects.R) first subtracts loss from gain in each library. Subtract the control age change from the mutant age change to obtain the interaction.

| Matched measurement | Control age change | Mutant age change | Interaction and 95% library interval |
|---|---:|---:|---:|
| PC1 | +0.748 | +0.800 | +0.052 [+0.001, +0.102] |
| Contact range, log₂ ratio | −0.351 | −0.272 | +0.079 [+0.055, +0.103] |
| 5hmCG, percentage points | +2.464 | +1.761 | −0.703 [−0.782, −0.624] |
| 5mCG, percentage points | −2.866 | −1.825 | +1.041 [+0.913, +1.169] |
| Classified sum, percentage points | −0.403 | −0.064 | +0.339 [+0.266, +0.412] |

[All matched estimates](tables/matched_effects.tsv) · [The two arms separately](tables/arms.tsv) · [Library points](tables/matched_samples.tsv) · [Figure calculation](section_36n1_matched_figure.R)

The control-to-mutant difference in PC1 separation begins at −0.134 at P13 and is −0.082 in adults. In 5hmCG the difference grows from −0.073 points at P12 to −0.776 in adults. [36h3](section_36h3_development_ratios.R) estimates mutant divided by control development of **1.069 for PC1 and 0.715 for 5hmCG**. Their separate 97.5% library intervals are [0.944, 1.199] and [0.680, 0.753]. Interpret these ratios on the selected genomic comparison. The classified sum can approach zero in the denominator. Its [bootstrap ratios](tables/development_ratios.tsv) are unstable. [36o](section_36o_ratio_review.R) reconstructs all seven reported ratios from arm means.

## Trace the first matched pair to its CpGs

Run the following in `research/R` with the saved R objects. A row index into `site$milli` identifies a reference dyad in [01b](../01_measurements/README.md). The methylation and hydroxymethylation fractions are in thousandths. Averaging all common dyads in clean sub-bins gives each dyad equal weight. An empty sub-bin contributes no denominator. The [first pair · EC2 preview](../index.html#file/36_architecture/tables/matched.tsv.gz) compares chr1 centers 7 and 11 Mb.

```r
library(data.table)
source("shared/measurements.R")
pair <- readRDS("36_architecture/tables/window_matches.rds")$matches$mid$pairs[1]
site <- read_sites(pair$chrom)
m <- readRDS("36_architecture/tables/site_masks_exact.rds")[[pair$chrom]]
gain <- m$row[m$idx == pair$gain_idx]
loss <- m$row[m$idx == pair$loss_idx]
sample <- "evoC-Bap1-P12-ctrl-F-1"
head(data.table(pos = site$pos[gain], hmc_percent = site$milli[gain,sample,"hmc"] / 10))
mean(site$milli[gain,sample,"hmc"]) / 10 - mean(site$milli[loss,sample,"hmc"]) / 10
s <- readRDS("36_architecture/tables/matched.rds")$samples
s[match == "mid" & mode == "value" & track == paste0(sample, "_hmc")]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/18_36_architecture_README.log)

The last line averages over all 213 pairs. Use `m$masks$remote` alongside either region test to restrict the query to positions far from genes and active elements. [36e1](section_36e1_regional_dna.R) supplies 13,676,283 common CpGs across the whole reference mask. The 1 Mb window centered at chr5 132 Mb has no common dyads. The [local coverage table](tables/low_coverage.tsv) shows why it cannot support a genotype estimate.

## Which alternative explanations survive?

- **Where in the region does the effect occur?** The [context figure](figures/contexts.pdf) uses corrected integer PC1 boundaries. [36h4](section_36h4_within_windows.R) reconstructs all ten site subsets, and [36h4b](section_36h4b_exact_pc1.R) corrects floating-point ties in the three PC1 restrictions. The 5hmCG interaction persists far from genes and active elements at −0.347 points across 149 pairs. Requiring only small shifts in local PC1 reduces it to −0.095 across 169 pairs, with chromosome range −0.235 to +0.061. [Exact results](tables/within_exact.tsv) · [Historical differences](tables/pc1_mask_changes.tsv) · [Both figure versions](section_36n2_contexts_figure.R).
- **Can changing cellular makeup account for it?** [36g1](section_36g1_regional_correlations.R) tests four non-granule reference profiles and different anchors. Associations of adult PC1 and 5hmCG survive multiple adjustments. Several RNA and histone estimates are more sensitive. [36h5](section_36h5_reselect.R) reselects regions with other healthy references, [36h6](section_36h6_sorted_granule.R) compares 188 supported pairs in sorted-cell transcript data and [36h7](section_36h7_purkinje_dyads.R) follows 2,625,937 dyads observed on both Purkinje strands. Their age contrast is +0.263 5hmCG points, versus +2.494 in the lab controls at the same dyads. The age intervals and chemistries differ.
- **Is there an earlier or later period of change?** [36i1](section_36i1_adjacent_ages.R) and [36i2](section_36i2_age_difference.R) estimate adjacent intervals together and split the reference at shared ages. [36i3](section_36i3_marked_switches.R) tests previously selected H3K27me3-associated switches with independent normal trajectories and withheld libraries. Adult A retention differs even where the mean PC1 shift is similar. The 81 assignments reuse the same samples.
- **Do individual contacts tell the same story?** [36m2](section_36m2_partner_enrichment.R) conditions on the number of contacts available to each endpoint at each separation class. The [edge projections](tables/edge_effects.tsv) give similar age slopes in control and mutant for the three classes. [36m5](section_36m5_alternative_profiles.R) shows the limits of simple reference combinations. The most flexible specification predicts 95.6% of the control age pattern in partner composition, but only 11.9% of the adult genotype pattern. It does not identify cell fractions.
- **Can an independent perturbation pick out similar locations?** At P22, Chd4 cKO shifts the [matched range ratio](tables/chd4_summary.tsv) by +0.079 log₂ units, but the interval includes zero after dropping the shallowest two maps. The [comparison across perturbations](section_36k3_shared_perturbation.R) distinguishes that single-age difference from the Bap1 interaction. [Accessibility and 5hmCG](section_36k5_chd4_prediction.R) tests background overlap, rotation and disjoint controls.

## Predict the affected regions

The two normal changes correlate only −0.105 across the primary windows. In the [range figure](figures/range.pdf), healthy range change correlates +0.940 and +0.904 with the respective lab age changes but −0.072 with their difference. The relationship with the 5hmCG interaction is +0.450. [36l5](section_36l5_reference_prediction.R) withholds each chromosome in turn. Partner composition alone yields Q² = 0.051 for adult 5hmCG genotype differences. Range alone yields 0.185 and both together 0.220. Using the F1 changes gives 0.206. The gain from both normal changes falls to 0.016 once early lab measurements enter, then near zero when adult molecular and contact effects enter. [All backgrounds](tables/reference_models.tsv) · [Earlier lab-only model comparisons](tables/predict.tsv).

The low-minus-high range decile contrast in 5hmCG interaction is −1.106 percentage points. [36l6](section_36l6_range_deciles.R) records chromosome 10 omission, stronger dyad support and removal of extreme interactions as checks motivated by the plot. [36l3](section_36l3_near_partner_limits.R) shows that the adjusted partial correlation falls from 0.251 to 0.031 when the denominator starts at 3 Mb. [36l4](section_36l4_separate_offsets.R) tests each contribution separately. Both numerator and denominator matter. Prediction here concerns other regions in the measured cohorts. It cannot identify an intracellular sequence of events.

## A separate boundary problem

[The S6 diagnostic](figures/boundary_check.pdf) compares all 41,028 printed mouse statistics with the underlying count tables. [36j1](section_36j1_boundary_rows.R) finds only 17 matches in row order and 41,014 uniquely inferable assignments at absolute tolerance 10⁻⁹. The resulting [boundary fits](tables/recovered_effects.tsv) increase the 400 kb control correlation from −0.044 to +0.296. The [original S6 report](../../investigations/architecture/boundary.md) treats this mapping as inferred. The old associations are retained for diagnosis only. Neither the age reference nor the main matched analysis depends on this worksheet.

[Original findings](../../investigations/architecture/README.md) · [Analysis chronology](../../investigations/architecture/checkpoint.md) · [Contact tests](../../investigations/architecture/contacts.md) · [Denominators and uncertainty](../../investigations/architecture/methods.md) · [What to rerun after a change](execution.md)
