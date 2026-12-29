# 69 · Does the relative contribution of M and H depend on the age series?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/69_age_transfer/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [primary comparison](../69_granule_dna/section_69gd16_shared_ages.R) identified a larger 5mCG contribution in the P7-to-P21 granule series and a larger 5hmCG contribution in the lab controls. That observation motivated [this review](../../reviews/age_transfer/plan.md). The two series cover overlapping ages and different preparations measured with different assays. They cannot establish when or whether the chemistry changes within an individual neuron.

[69at07](section_69at07_common_support.R) estimates the same effect from raw chemical channels. The unit is a change in the strand coefficient in percentage points per SD of the single-orientation DNMT3A score. T is total modification. M estimates 5mCG. H estimates 5hmCG. Lab T can also include untyped modified calls. These are [95% intervals over genomic regions](tables/recount.tsv) on the same 45,258–47,642 gain CpGs per screen, with the measured libraries fixed.

| Age change | T | M | H | M minus H |
| --- | ---: | ---: | ---: | ---: |
| P21 minus P7, Laas | +5.771 | +4.279 | +1.493 | +2.786 [2.119, 3.453] |
| Adult minus P12, lab controls | +2.831 | +0.734 | +2.107 | −1.373 [−1.589, −1.158] |
| Laas change minus lab change | +2.940 | +3.545 | −0.614 | **+4.159 [3.504, 4.814]** |

## Can the same sites change this interpretation?

The original [56a panel](../56_direction/section_56a_em_targets.R) combined a 15% draw within normal-gain or loss windows with a separate 0.5% background draw. The main age comparison included 1,255–1,331 eligible positions per gain screen selected only in the background draw. Requiring the 15% draw leaves 44,003–46,311 CpGs and gives **+4.250 [3.668, 4.832]**. The two sampling rules remain separate in [the assignment table](tables/coverage.tsv).

Holding sites fixed across both mates gives +4.54 [2.97, 6.12] with read 1 and +4.06 [2.82, 5.29] with read 2. Both lanes support 2,235–2,317 sites. Their respective cross-study contrasts are +4.61 [0.44, 8.78] and +5.74 [1.25, 10.24]. The Laas-only M-minus-H intervals include zero for each lane alone. Requiring three observations per strand across all 20 libraries also leaves the main contrast uncertain at +3.22 [−0.95, 7.39].

To trace a position picked only through the background draw, run from `research/R` after [69at07](section_69at07_common_support.R). The first fit uses screen 11 with one observation per strand in all libraries. The `tail` version restricts the sampling route at the same depth.

~~~r
root <- "69_age_transfer/tables"
panel <- readRDS("56_direction/tables/em_panel.rds")
coverage <- read.delim(file.path(root,"coverage.tsv"))
fits <- readRDS(file.path(root,"age_fit_details.rds"))
keep <- with(coverage, screen == 11 & method == "main" & rule == "slope" & minimum == 1)
full <- fits[[which(keep & coverage$selection == "combined")]]
tail_only <- fits[[which(keep & coverage$selection == "tail")]]
i <- setdiff(full$ids,tail_only$ids)[1]
panel[i,c("chrom","pos0","gain11","tail","background")]
readRDS(file.path(root,"design.rds"))[i,]
full$channels["full",]
full$contrasts$age_difference["full",]
tail_only$contrasts$age_difference["full",]
~~~

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/51_69_age_transfer_README.log)

## Independent inputs and calculations

1. [69at01](section_69at01_treatment_and_selection.R) rechecks the [run and protocol details](tables/age_lanes.tsv), every receipt and [all four gain flags · EC2 preview](../index.html#file/69_age_transfer/tables/normal_screens.rds) using [57b control levels](../57_em/section_57b_control_labels.R). The protocol describes 150 bp reads. The archived spot totals and raw probes have 151 cycles, which the reader uses. Two technical lanes per reaction are sequenced from a single preparation per age.
2. [69at02](section_69at02_directional_design.R) regenerates [4,096 word scores](tables/workbook_scores.tsv) directly from the [three workbooks](tables/workbook_files.tsv). Single-orientation standardization precedes strand subtraction. Check [every genomic word](../58_evoc/section_58q_context.R) and [the displaced control](../57_em/section_57e_independent_qr.R) against the sampled positions before using the [design · EC2 preview](../index.html#file/69_age_transfer/tables/design.rds).
3. [69at03](section_69at03_evoc_counts.R) reads the original [evoC extract](../../investigations/evoc_strands/input/evoc_strands.zip) as unsigned byte pairs. Trace the [eight groups · EC2 preview](../index.html#file/69_age_transfer/tables/evoc_pairs.rds) back to [the 16 pools](tables/evoc_pool_depth.tsv). [69at04](section_69at04_mates_and_lanes.R) matches the [primary and four restricted Laas channels · EC2 preview](../index.html#file/69_age_transfer/tables/laas_channels.rds) from [69gd05](../69_granule_dna/section_69gd05_count_dyads.R) to every [sampled site · EC2 preview](../index.html#file/69_age_transfer/tables/laas_link.tsv.gz).
4. [69at05](section_69at05_forward_reference.R) uses the forward genome and [1,024 placements](tables/chosen_probes.tsv) sampled across strand, mate and retained state. The reverse physical C is one base past the forward C. [69at06](section_69at06_chr18_endpoints.R) uses literal genomic intervals for all [918,434 chromosome 18 observations](tables/chr18_support.tsv). See [one duplicated position](tables/chr18_example.tsv). These checks establish orientation within the observed material. They cannot assess missing placements in unavailable reads.
5. [69at07](section_69at07_common_support.R) uses [chromosome cross-products and a residualized predictor](recount_models.R). It contrasts coefficients from the measured channels after fitting, retaining [all included site IDs and deletion estimates · EC2 preview](../index.html#file/69_age_transfer/tables/age_fit_details.rds). Compare with the [primary fit to site-level contrasts](../69_granule_dna/age_series.R). All 405 original gain estimates agree between the two implementations.
6. [69at08](section_69at08_oxidation_sensitivity.R) evaluates a directional bias in OxBS. Because M minus H equals twice OxBS minus BS, an upward bias of 1.393 points per SD in the OxBS age change could remove the external excess. A bias of 2.080 could remove the between-study difference. Under a different model, the [uniform leakage fractions](tables/oxidation_sensitivity.tsv) would be 0.483 and 0.582. These illustrative thresholds cannot be estimated from the [lambda checks](../69_granule_dna/section_69gd14_lambda_retention.R).
7. [69at09](section_69at09_reported_quantities.R) selects [275 numbers](tables/reported_quantities.tsv) underlying the original prefix, full series and review. [69at10](section_69at10_round_once.R) reports five [last-place corrections](../verification/rna/69at10.tsv), including the complete gap-change lower limit of 10.51 and the H slope increase of 1.37 in the larger, Laas-only common-chemistry population. The original estimates, intervals, plots and conclusions are unchanged. [Rounding the components before subtracting](tables/component_rounding.tsv) could produce the written H value. The report left no calculation log for that step.

## Execution

Use [mariner_env](../documentation/execution.md) and each header command from `research/R`. The EC2 inputs are needed for 01–02 and 05–06. Section 03 uses the supplied ZIP retained in the original research folder. Run 01–04 before 07, then 08. Sections 05 and 06 are independent checks on the original mapping and require 69gd03 and the event files respectively. With saved inputs the 07–10 calculations can run locally. Section 09 also needs the [granule estimate tables](../index.html#dir/69_granule_dna/tables), including 69gd14 and 69gd16. Changes in coverage affect 07 onward. Changes in mapping or assay identity require revisiting 69gd05, 01–04 and their dependents. See [verification and limitations](../verification/rna/69_granule.md).
