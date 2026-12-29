# Which cytosines are measured at the same regulatory sites?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/81_joint_sites/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [regional comparison](../80_discordance/README.md) used fixed 25 kb bins. Here a control peak or a selected tile supplies a center. The [first acetylation peak](../80_discordance/section_80b_interval_centers.R) spans chr1 [3,671,650, 3,672,669) and has a midpoint at 3,672,159. The nearest control ATAC midpoint inside this peak is 3,672,113. Moving the center by 46 bp changes the sequence in each [spatial band](../80_discordance/tables/band_limits.tsv).

## Inspect the measurements at row zero

1. [81a](section_81a_same_cytosines.R) reads two combined adult EM-seq tracks. At a reference C read the forward sequence. At a reference G take the reverse complement. For example, reference GTG ending at the observed G represents reverse-strand CAC. Of the 652,623,800 shared positions assigned to the four reported classes, 71,459,007 are CAC. [The example positions](tables/CH_examples.tsv) include the unsmoothed control and mutant fractions. The two combined tracks cannot estimate variability between individual mice.
2. [81b](section_81b_common_CG.R) requires coverage in every evoC pool. A separate screen requires at least five observations per site in each of the sixteen pools. [The first core](tables/CG_example.tsv) contains 30 common CpGs. Three pass the higher depth rule. Measure M and H separately, keep all modified calls including untyped ones in T and divide by T + unmodified C for each site. Average the site percentages after division. Coverage and total modified counts are saved alongside these percentages.
3. [81c](section_81c_joint_support.R) compares [all bands for this peak](tables/paired_example.tsv). Among all 151,534 rows, 455 lack a common CpG in the core, 42 lack shared CAC, and 151,062 have both. [The support table](tables/band_support.tsv) makes clear how the denominators change with distance. Requiring other CH classes in every band is a stricter question.

```r
source("81_joint_sites/band_profiles.R")
first <- read_joint_chromosome("chr1")
subset(first, row == 0, select = c(zone, nCG, nCG5, T8, nCAC, CAC_ctrl, CAC_mut))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/63_81_joint_sites_README.log)

## Rebuild a band

[The common geometry](site_geometry.R) covers a 500 bp center and five more bands through ±12.5 kb. The outermost band extends from 12.5 to 25 kb on each side. The 1 kb and 25 kb windows and the original full span are separate alternatives. Ends are excluded. Use `row` together with `zone`. A control peak may overlap a second peak. Individual cytosines can then participate in two different anchored comparisons.

Run a and b independently on EC2 after [01](../01_measurements/README.md), [04a](../04_reference/section_04a_mm10.R), [34t1](../34_regional/section_34t1_non_cg_tracks.R), [45a](../45_acquisition/section_45a_windows.R), [66l](../66_noncg/README.md) and 80b. The full inputs are [here](tables/CH_inputs.tsv). Set `BAP1_CH_CHROMS=chr19` and `BAP1_CH_OUT` to a fresh destination to repeat the small single-chromosome check. Use a and b on all chromosomes before c. To inspect the full center table locally, use [the core file · EC2 preview](../index.html#file/81_joint_sites/zones/core.rds). A change to any edge requires repeating both measurements and c. See [verification](../verification/external/README.md#joint-cytosine-profiles).

## Selection before interpreting the changes

[81d](section_81d_panel_eligibility.R) joins the positive-weight 500 bp windows from [79b](../79_same_sites/section_79b_matched_coordinates.R) and [59j](../59_masking/section_59j_matched_ub.R), and the independently selected [44l RING1B groups](../44_valleys/section_44l_same_summits.R). The [selected interval table · EC2 preview](../index.html#file/81_joint_sites/selected/panel.rds) has 32,312 rows. The 19,105 control H3K27ac peaks are called elements. The 12,328 distinct developmental windows and 879 RING1B summits have their own histories. The column `row` is an immutable zero-based index into 80b. New subset row numbers have no biological meaning.

The main element comparison requires a clear regional mask, at least one ATAC midpoint and observations of CG, CAC, CC, CTC and other CA in five separate measurements. The core extends 250 bases on each side, the middle band 1–2 kb and the outer band 3–12.5 kb. The other two measurements are the full original peak and the combined 25 kb neighborhood. This leaves [13,221 elements](tables/mask_sizes.tsv). Requiring all ten bands and a clear wider interval leaves 12,724. [Support flags · EC2 preview](../index.html#file/81_joint_sites/selected/support.rds) · [Window fractions by group](tables/weight_support.tsv) · [Individual assignments · EC2 preview](../index.html#file/81_joint_sites/selected/weights.rds)

[81e](section_81e_individual_signals.R) puts all [126 libraries](tables/band_libraries.tsv) in that same order. The selected observations are fragment counts or mean track signals as specified in the `kind` column. Inspect the ordered DNA and chromatin rows with these commands.

```r
source("81_joint_sites/selected_panel.R")
p <- read_panel_map()
d <- panel_dna("mid")
s <- panel_marks("mid")
i <- which(panel_masks()$main)[1]
p[i, c("row","chrom","center","start","end")]
d[i, c("row","nCG","nCAC","T8","H8","CAC_ctrl","CAC_mut")]
s[i, 1:6]
```

[Saved console output · example 2](../verification/core/reading/walk_bf3jrf6f/63_81_joint_sites_README.log)

[81f](section_81f_pilot_cytosines.R) matches the combined adult EM measurements to the individual male pilot libraries in [66d2](../66_noncg/section_66d2_pilot_sites.R). The codes `02` and `13` preserve both corresponding male pairs. `0123` requires all four individuals measured in the same pilot assay. At [the example core](pilot/example.tsv), inspect `n` before dividing either sum. Zero measured sites means there is no estimate.

## Before and after matching

[81g](section_81g_date_means.R) asks a descriptive question using the [original 36 date splits](../80_discordance/section_80m_opposing_signals.R). It measures the share of typed modified CG after calculating the two means for each library, as 100 H / (H + M). A zero denominator halted the first run for promoter peaks with both marks higher. The [eight affected assignments](tables/initial_zero.tsv) had one to six peaks. The completed rule excludes this optional group when fewer than 20 peaks qualify, retaining [the excluded entries · plain TSV](../reading/tables/81_joint_sites/tables/upup_exclusions.tsv) separately. It leaves the four primary groups unchanged. See [selection means · EC2 preview](../index.html#file/81_joint_sites/tables/screening.tsv.gz), [date results · EC2 preview](../index.html#file/81_joint_sites/tables/date_means.rds) and [the aggregate](tables/date_summary.tsv).

[81h](section_81h_previous_weights.R) uses earlier selections with each weight assigned to the correct adult batch or P12 suffix. [Its assignment means · EC2 preview](../index.html#file/81_joint_sites/tables/matched_assignments.tsv.gz) contribute equally to [the summary](tables/matched_summary.tsv). [81i](section_81i_chromatin_by_band.R) asks whether the local chromatin response persists on held dates. Inspect [all measured dates · EC2 preview](../index.html#file/81_joint_sites/tables/aggregate_marks.tsv.gz), [held dates · plain TSV](../reading/tables/81_joint_sites/tables/held_profiles.tsv) and [their averages · plain TSV](../reading/tables/81_joint_sites/tables/average_marks.tsv). These ratios of aggregate signal use no pseudocount. The [matched analysis](../82_spatial_matches/README.md) has distinct date roles and per-peak transformations.

From `research/R` run d after c and its three input chapters. Run e after d and [80d](../80_discordance/section_80d_count_chromatin.R). Sections f, g and h can run separately after d, then i after e and g. Full chromosome extraction needs the large measurements. With those saved, d and e use the on-disk arrays, and g–i need only the R tables and selected measurements with Matrix, dplyr and data.table. [Verification](../verification/external/README.md#matched-regulatory-profiles) separates original and corrected denominator checks.
