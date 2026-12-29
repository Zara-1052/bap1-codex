# 29sh · Why can H3K36me3 signal remain after target depletion?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_shipman/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open [the recovery figure](figures/recovery.pdf). A high-to-low H3K36me3 contrast persists in a depleted cell line. **The same locations also differ strongly in input DNA.** This limits what residual enrichment can tell us about antibody recognition. The original technical comparison is described in [the H3K36 study](../../investigations/polycomb/specificity.md#input-dna-accounts-for-much-of-the-apparent-separation). [29sp](../29_specificity/README.md) asks a related question in the neuronal material.

## Follow the first comparison

[29sh00](section_29sh00_candidate_reagents.R) preserves the [three candidate records](tables/candidate_reagents.tsv). All name Active Motif 61101. [29sh01](section_29sh01_target_abundance.R) links [the antibody supplement](tables/antibodies.tsv) and [mass spectrometry and ChIP-Rx values](tables/published_measurements.tsv) to H3K36me2 and H3K36me3 in C3H10T1/2 mouse mesenchymal cells. The quadruple loss affects NSD1/2/3 and SETD2. The quintuple loss also affects ASH1L. The three quintuple H3K36me3 readings are 0 by mass spectrometry and 0.03 by ChIP-Rx. In parental cells the corresponding ranges are 6.44–8.23 and 0.66–0.79 in the respective source units. A reported zero does not rule out low residual target.

The ChIP profiles are from the [Shipman series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243566). The [Padilla series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274367) supplies H3K27me3 and H3K9me3 CUT&RUN signals. Match [the 30 libraries](tables/shipman_sources.tsv) across studies by cell-line condition. There is no evidence here of matched aliquots or of a shared reagent lot with the laboratory experiment.

1. [29sh02](section_29sh02_windows.R) assigns each complete autosomal 10 kb bin a GC fraction, number of CpGs and overlap with genes and masks. [29sh03](section_29sh03_deposited_profiles.R) attaches counts per million (CPM) in all 30 profiles. Of 246,266 windows, 227,542 have complete [support · EC2 preview](../index.html#file/29_shipman/tables/support.tsv.gz) outside the merged blacklist, assembly gaps and ambiguous sequence. The first comparison includes 66,402 bins with no gene in the bin or its 10 kb margins.
2. [29sh04](section_29sh04_match_extremes.R) selects the upper and lower tenths using the first H3K27me3 replicate in the quintuple loss group. Match on chromosome, GC decile, CpG quintile and the quintile of the mean H3K9me3 signal. Ties at a selection threshold enter their respective tail. A stratum contributes only when **both** tails are represented. With `h` high and `l` low bins, both sides receive mass `h × l / (h + l)` before normalization. The [first matched table · EC2 preview](../index.html#file/29_shipman/tables/first_matched_bins.tsv.gz) includes 1,684 high and 521 low bins with positive weight. See [all other strata](../index.html#dir/29_shipman/tables/matches) and [the effective sample sizes](tables/matched_support.tsv).
3. [29sh05](section_29sh05_residual_ip.R) computes a weighted mean per group, then takes log2(high / low) separately in each [ChIP library · plain TSV](../reading/tables/29_shipman/tables/shipman_ip.tsv). Exponentiating the average of three log ratios gives **2.354-fold** for H3K36me3 and **2.356-fold** for H3K36me2. Compare [the raw and capped estimates · plain TSV](../reading/tables/29_shipman/tables/shipman_effects.tsv), [whole-distribution rank correlations](tables/shipman_correlations.tsv) and [chromosome omissions · EC2 preview](../index.html#file/29_shipman/tables/ip_chromosome_omissions.tsv.gz).
4. [29sh11](section_29sh11_ip_minus_input.R) asks whether the same pattern appears in input DNA from the depleted cell line. For this comparison the mapped IP and input use the same mouse reference and filtering. The measurement is the average log2 ratio over three IP libraries minus the average over three inputs. The two selector rows reuse the same six libraries. Tables use a minimum mate MAPQ of 3 unless otherwise stated.

| H3K27me3 selector | High / low windows | Input log2 ratio | IP log2 ratio | IP minus input | 95% Welch interval | Chromosome interval |
|---|---:|---:|---:|---:|---:|---:|
| First | 1,684 / 521 | 2.254 | 2.481 | +0.227 | −0.327 to +0.781 | −0.157 to +0.610 |
| Second | 1,671 / 376 | 2.184 | 2.216 | +0.032 | −0.337 to +0.401 | −0.280 to +0.345 |

Both Welch intervals include zero. At MAPQ 30, the two estimates are +0.367 and +0.070. The chromosome interval for the first excludes zero while the Welch interval still includes it. The [first interval](tables/shipman_input_effects.tsv) describes variation between libraries and the [second · EC2 preview](../index.html#file/29_shipman/tables/input_chromosome_omissions.tsv.gz) omits one chromosome at a time with the original assignments and weights held fixed. Neither establishes an off-target fraction in brain.

## Follow the measurement back to the read

[29sh06](section_29sh06_read_sources.R) identifies [six paired runs](tables/read_sources.tsv) from GEO, SRA XML and the [ENA records](tables/ena_sources.tsv). [29sh07](section_29sh07_spot_draws.R) draws 1.5 million spots per library before mapping. The [ordered selections](../index.html#dir/29_shipman/tables/draws) reproduce every [stored mask digest](tables/spot_draws.tsv). [29sh08](section_29sh08_mapping_evidence.R) reads [the retained pairs](../index.html#dir/29_shipman/tables/fragments), verifies the [actual alignment blocks](tables/depletion_subset_alignment_checks.tsv) and preserves the missing full-reference runs in [the roster](tables/alignment_inputs.tsv).

[29sh09](section_29sh09_archive_attempts.R) distinguishes the percentage of *mates* aligned in Bowtie2 from the number of proper *pairs* retained. Input 1 and IP 1 respectively have 46.53% and 18.94% of mates aligned. Their proper-pair fractions are 38.04% and 15.88%. The deposited signal tracks used a different alignment and coverage procedure, including a mouse-plus-fly reference. Avoid comparing the magnitudes of the full CPM and sampled read contrasts as if they were calibrated in a common unit.

[29sh10](section_29sh10_count_midpoints.R) assigns each proper autosomal pair to the bin containing the left central base. A 100 bp fragment beginning at 500 contributes at 549. Low-quality and duplicate filters are separate. In the collapsed version keep the highest MAPQ at repeated chromosome, left and span. Inspect [one library's bin assignments · EC2 preview](../index.html#file/29_shipman/tables/assignments/hard_SRR26115384.rds) against [the endpoint rows · EC2 preview](../index.html#file/29_shipman/tables/fragments/hard_SRR26115384.rds).

```r
library(data.table)
root <- "29_shipman/tables"
d <- readRDS(file.path(root,"fragments/hard_SRR26115384.rds"))
a <- readRDS(file.path(root,"assignments/hard_SRR26115384.rds"))
weights <- fread(file.path(root,"first_matched_bins.tsv.gz"))
site <- weights[high>0][1]
site
observed <- a[row0==site$row0]
cbind(d[observed$record],observed)
x <- readRDS(file.path(root,"sampled.rds"))
x[site$row0+1L,"hard_mq3_input_1"]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/10_29_shipman_README.log)

## Try the alternatives

- **Reference sequence.** [29sh12](section_29sh12_paired_references.R) compares two input libraries and one IP on identical sampled reads. In the first matched comparison, [additional masked bases](tables/mask_fraction_by_selection.tsv) cover 38.3% of high and 81.6% of low territory after weighting. The initial high-to-low IP ratio at MAPQ 30 is +2.367 log2 and the full-reference value is +1.724. Subtracting the two-input average gives [estimates](tables/shipman_subset_contrasts.tsv) of +0.008 and +0.071. For selector 2 those are −0.055 and +0.157. Both change intervals include zero. [29sh12c](section_29sh12c_full_design.R) measures the [complete six-run contrast](tables/complete_reference_effects.tsv) only where every library exists.
- **Precision of the selection.** The [earlier program](../../investigations/polycomb/earlier/shipman_rank/shipman_subset.py) stopped when an earlier six-run comparison did not agree. [29sh12b](section_29sh12b_rank_failure.R) recovers the interruption and labels later rows as a sensitivity. [29sh12d](section_29sh12d_cutoff_identity.R) traces the first failure to [four tied H3K27me3 values](tables/historical/cutoff_rows.tsv) outside CpG islands. The 90th percentile moves from 0.08278671652 to 0.08278671950. One of those four bins had positive matched weight. Changing just this threshold lowers +0.343992 to +0.342156. The [other-mark quintiles](tables/historical/rank_counts.tsv) do change elsewhere. The [full comparison](tables/historical/rank_consequences.tsv) shows no point or interval sign change.
- **DNA recovery in an unrelated tissue.** [29sh13](section_29sh13_unrelated_inputs.R) uses [eleven brain input files](tables/brain_source_libraries.tsv) once each. Mean spatial log2 ratios are +0.719 and +0.773 in the original two matched comparisons. [29sh14](section_29sh14_adjacent_controls.R) requires at least six valid neighboring bins among the five on either side and omits the center. The [recovery contrast](tables/shipman_recovery_flanks.tsv) is substantially larger at centers than in flanks. The earlier single-precision prefix sums failed a direct averaging check. Repeating with double precision moves the 44 unrelated-input flank comparisons by up to 0.0000167 log2 with no change of direction.
- **Extra matching.** [29sh15](section_29sh15_recovery_matching.R) selects on two input profiles, [holds out the third](tables/shipman_recovery_groups.tsv) and measures IP and input on the same bins. The counts are stratified up to 8. The alternative brain-input restriction excludes the bottom tenth. Across all [seven diagnostic rules](tables/shipman_recovery_effects.tsv) both MAPQ 3 H3K27me3 IP-minus-input chromosome intervals include zero. The most restrictive reference columns rely on relatively few weighted observations. Check the effective sample sizes before comparing coefficients.

[29sh16](section_29sh16_depleted_profiles.R) draws [the library ratios](tables/plot_library_ratios.tsv), [Welch comparisons](tables/plot_welch.tsv) and [paired reference sensitivity](tables/plot_reference.tsv). For source versions and execution limits see [verification](VERIFICATION.md).

[29rg](../29_reagents/README.md) reconstructs the antibody search and explains why the 61101 product demonstration and prior assays do not calibrate a laboratory lot.
