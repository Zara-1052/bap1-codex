# 58 · Which chemical form contributes to the strand difference?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/58_evoc/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the five panels](figures/chemistry.pdf). At CpGs with a strong difference in sequence preference for DNMT3A, the gap in total modified CG increases from +2.20 to +8.02 points in controls and from +1.79 to +4.91 in mutants. The gap is the percentage on the sequence-favored strand minus that on the other strand. The two strands are measured as population frequencies. We cannot say which cytosines were paired on the same DNA molecule.

## Two ways to ask about strand differences

[The regression](section_58d_age_and_chemistry.R) keeps the signed continuous score, using both positive and negative values and taking the plus-strand percentage minus the minus-strand percentage. [The direct comparison](section_58g_gap_measurements.R) orients both measured sides of each CpG by sequence, then asks how much they differ. The estimates have different units. [These predictions](../../investigations/evoc_strands/predictions.md) were recorded before receiving the genomic strand panel, following the [EM-seq results](../57_em/README.md) and earlier exploration.

| Adult mutant minus control at normal gains | Total | 5mCG | 5hmCG | Untyped modified |
| --- | ---: | ---: | ---: | ---: |
| Slope, points per DNMT3A score SD, coverage in each tested pool | −1.506 | −0.997 | −0.502 | −0.007 |
| Gap, points, strong preference and coverage in all 16 pools | −3.108 | −2.282 | −0.838 | +0.011 |

[58e](section_58e_developmental_response.R) estimates that the adult 5mCG slope change minus half the total change is −0.244 [−0.320, −0.169] points per score SD. The bracket is a 95% genomic interval. Under the main rule the early total change is −0.113 points, with a four-pair interval including zero. Holding sites fixed in all pools, the adult effect minus the early effect is −1.326 points. Requiring three calls on each side in all pools gives −1.156. See the [assignment-specific coefficients · EC2 preview](../index.html#file/58_evoc/tables/measurements.tsv.gz) and [complete estimates · EC2 preview](../index.html#file/58_evoc/tables/estimates.tsv.gz) under `each1`, `all1` and `all3`. Coverage can itself depend on the biology and the assay.

[58g](section_58g_gap_measurements.R) also asks whether the observed gap recurs in a second assay. Requiring both strands in all pools of both assays and an absolute score difference of at least two SDs, the adult evoC change is −3.06 points on the favored side and +0.05 on its partner. The gap therefore narrows by 3.11 points. In EM-seq it narrows by 3.06. These are the **same adult mice** in the two assays and different animals at P12. The average agreement does not establish [agreement at individual CpGs](../79_same_sites/section_79c_agreement.R). [Read one screen · EC2 preview](../index.html#file/58_evoc/tables/rates_by_screen.tsv.gz), [compare coverage · plain TSV](../reading/tables/58_evoc/tables/rates_support.tsv) or [inspect the summary · EC2 preview](../index.html#file/58_evoc/tables/rates.tsv.gz).

## Follow one dyad

```r
source("58_evoc/paired_assays.R")
z <- paired_strands()
k <- chemical_assignments()[["11F"]]
gain <- screen_sites(z$panel, k$screen)$gain
strong <- side_definitions(z$design)$strong
i <- which(gain & strong$keep & strong$reverse & z$joint >= 1)[1]
z$panel[i, 1:7]
z$design[i, ]
z$value[i, k$test, , "T"]
z$em[i, k$test[3:4] - 8L, ]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/32_58_evoc_README.log)

Here the preferred strand is the minus strand. Subtract its partner's percentage from its own within every pool. The first two rows of the evoC matrix are the P12 control and mutant. Rows three and four are the adult pair. [The paired assay code](paired_assays.R) links all 24 adult donors by library, records which sites lack coverage and applies that same orientation at each age. [The intervals](side_intervals.R) keep a common chromosome omission across both arms, and combine repeated measurements of the same adult or P12 pair before estimating pool uncertainty. Age contrasts have no single-age pool interval.

## What was measured

1. [58a](section_58a_expected_sums.R) starts with [56a](../56_direction/section_56a_em_targets.R) and the [merged counts](../01_measurements/section_01c_counts.R). The [request](request/spec.json) predicts all five count fields after summing the strands. An untyped modified call is counted in the total modified numerator. An unclassified observation is outside both numerator and denominator.
2. [58b](section_58b_read_stores.R) reads a zipped Zarr v2 store through [the block reader](zarr_counts.R). It subtracts the coordinate basis and one more base on the minus strand. [Both small stores](tables/store_support.tsv) are tests. The E14 file has contig 1 in its array despite the chromosome 19 filename. Each [pUC19 control · EC2 preview](../index.html#file/58_evoc/tables/plasmid.rds) was checked against the [independent BAM counts · plain TSV](../reading/tables/50_assay_controls/tables/puc19_cg.tsv). Neither test supplies genomic Bap1 estimates.
3. The [two genomic stores](tables/store_inputs.tsv) are absent. [58c](section_58c_strand_release.R) starts with [the delivered extract](../../investigations/evoc_strands/input/evoc_strands.zip), using [the unsigned decoder](../38_gene_contacts/strand_counts.R) and a separate field-by-field check against 58a. The [reconciliation](tables/libraries.tsv) covers all 16,913,600 merged count cells. Swapping strands would preserve a sum. The original source orientation cannot be independently checked on every genomic position here. [Depth](tables/depth.tsv) distinguishes no measured strand from a measured zero.
4. [58d](section_58d_age_and_chemistry.R) and [58e](section_58e_developmental_response.R) use [the common regression](../57_em/strand_model.R) and [eight assignments](tables/assignments.tsv). The assignment labels denote the controls used for screening. The [independent QR calculation](section_58f_repeat_from_bytes.R) restarts from the ZIP and [57e workbook and reference extraction](../57_em/section_57e_independent_qr.R). Inspect [the 384 fits](tables/independent_fits.tsv) and [the five contrasts for each outcome and depth rule](tables/reconciled_effects.tsv).
5. [58h](section_58h_strand_figure.R) draws the direct measurements using [all 51 quantities](figures/figure_chemistry.tsv), [104 pool points](figures/points.tsv) and [26 labels and mean bars](figures/means.tsv). The groups in panel E can overlap the strong set. The shifted and genomic-plus controls are in the 58g tables.

## Run order

Run from `research/R`. The EC2 rebuild is 58a → 58c. The optional 58b check runs in its own R process using `BAP1_ZARR_PYTHON`. With the two lab stores available, set `BAP1_EVOC_ADULT` and `BAP1_EVOC_P12` to their local filenames for a new ZIP. Use a fresh destination. The local result ends at the test stores. The biological run used the supplied ZIP throughout.

With saved measurements, run d → e, f independently, and g → h. Section g needs [57a](../57_em/section_57a_paired_release.R) and [the donor bridge](../01_measurements/tables/deep_EM_evoC.tsv). Sections c–h work locally with the recorded R dependencies and inputs. Run `Rscript 58_evoc/section_58h_strand_figure.R` to redraw from the three rate tables alone. [Evidence and limitations](../verification/external/README.md#oriented-dna-measurements) include the original and shuffled tests. Continue to the share and timing checks below.

## Can the amount alone explain the gap?

The following calculations extend the initial report. They were motivated by the earlier measurements. See [the chronology](../../investigations/evoc_strands/predictions.md), [timing models](../../investigations/evoc_strands/timing.md) and [specificity tests](../../investigations/evoc_strands/specificity.md).

- [58i](section_58i_conditional_shares.R) recomputes each [share and residual · EC2 preview](../index.html#file/58_evoc/tables/partition.tsv.gz) at a common product weight. Each site contributes a product of four totals, one per strand and genotype, or eight when holding weights fixed across ages. Zero total contributes zero weight. For the strong sequence comparison in normal gains, the adult H/T gap changes by +0.143 points [−0.164, +0.450 by chromosome] and [+0.007, +0.279 by pool]. The difference between these intervals matters.
- [58j](section_58j_amount_and_composition.R) separates the change in 5hmCG into [amount and composition terms · EC2 preview](../index.html#file/58_evoc/tables/weighted.tsv.gz). [The product calculation](chemical_products.R) removes contributions of a single read to both factors. The raw and EM alternatives use different assumptions. [58k](section_58k_product_checks.R) verifies finite-depth expectations by enumerating the call possibilities.
- [58l](section_58l_two_coordinates.R) tests [nine pairs of coordinates · EC2 preview](../index.html#file/58_evoc/tables/line.tsv.gz). The test allows different positions along a straight control trajectory at each dyad. It still requires both measurements to imply the same displacement. Signed comparisons include [independent sequence and external choices](../57_em/section_57f_external_strands.R). [58m](section_58m_chromosome_scaling.R) learns a separate attenuation multiplier without using the tested chromosome. The normal-gain slope change falls from −1.444 to −0.161 under the sequence scale. [The KR group](tables/scale.tsv) retains −0.746 [−1.114, −0.378]. The original [axis error](../verification/external/iterations/58/timing/failure.log) stopped the projection before fitting.
- [58n](section_58n_local_timing.R) permits a different time displacement and multiplier at every site. No preferred strand is required. Compare [three implementations of the determinant](tables/timing_site.tsv) with [58o](section_58o_independent_timing.R), which reads both ZIPs again and removes repeated calls by a different expression. [58p](section_58p_timing_controls.R) checks the formulas on constructed trajectories and all three-call states. These are necessary conditions for specific models. Failure cannot identify a mechanism.

## Do alternative scores or gene direction change the interpretation?

[58q](section_58q_context.R) joins [03a vM25](../03_regions/section_03a_genes_and_peaks.R) to [10 RNA](../10_rna/README.md). Inspect [candidate overlaps · EC2 preview](../index.html#file/58_evoc/tables/context_hits.rds) before filtering and [assignments · EC2 preview](../index.html#file/58_evoc/tables/context.rds) afterward. Keep a site at least 1 kb inside one concordant protein-coding gene in both annotations. The 75,852 expressed-gene sites represent 5,239 genes. The [four independent reference tables](../54_enzyme_controls/README.md) now start from the retained assay inputs.

[58r](section_58r_enzyme_scores.R) changes the [regression predictors · EC2 preview](../index.html#file/58_evoc/tables/specific_slopes.tsv.gz). [58s](section_58s_oriented_motifs.R) tests [predictions based on central sequence · plain TSV](../reading/tables/58_evoc/tables/specific_sides.tsv). The neuronal adult control H gap at ACGA is 1.21 points smaller than at CCGT, reversing the ordering suggested by the cellular induction. [58t](section_58t_gene_and_neighbor.R) repeats matching [inside each chromosome omission](specificity_inputs.R). A positive neighbor direction means the nearer CpG lies to the right. The expressed-site coding gap and the 11 or 14 bp comparison have [intervals spanning zero · EC2 preview](../index.html#file/58_evoc/tables/specific_other.tsv.gz). [Low support · plain TSV](../reading/tables/58_evoc/tables/specific_other_support.tsv) removes a comparison if any omission leaves less than 35 matched units.

With saved 58c and 57a inputs, run i, j, k, l, m, n, o and p in sequence. Section l additionally needs 57f. Section o uses the two archives and 57b labels. Rebuild q on EC2 after 54e, then r, s and t can each start at q. [Real-input checks and two historical stops](../verification/external/README.md#strand-controls-and-timing) include signed site identities, omitted fits and both interval types.
