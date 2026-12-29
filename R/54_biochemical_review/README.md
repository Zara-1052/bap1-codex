# 54b · What does a strand preference tell us about a reaction?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/54_biochemical_review/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The two measurements in the mouse stem-cell experiment can favor different strands. At **CCGT relative to ACGG**, average loss of WGBS protection differs by just **+0.45 percentage points** over 12 h. Net gain of ACE protection differs by **−7.60 points**. All 16 flanking sequence pairs have the negative ACE sign, including when each physical genomic strand is analyzed separately.

[![TET3 response across three pairs of four-base cores](figures/tet.png)](figures/tet.pdf)

[Plot data](tables/tet_plot.tsv) · [Six means and their labels](tables/tet_labels.tsv) · [Drawing code](section_54b05_tet3_figure.R) · [Verification](VERIFICATION.md)

## Start with one word

In [54e02](../54_enzyme_controls/section_54e02_endpoint_calls.R) a Bismark flag records protection. A reference C or G identifies the genomic strand. Those are different labels. [54e03](../54_enzyme_controls/section_54e03_cellular_rates.R) combines oriented counts across strands, takes percentages separately within each library and averages the three libraries per endpoint. For WGBS, subtract 18 h from 6 h. For ACE, subtract 0 h from 12 h. A positive value therefore means greater **loss** in one assay and greater **gain** in the other. The windows overlap only partly.

From `research/R`, inspect ACCGTA and its reverse complement together. The first table shows the protected and total counts. The second gives the three-library means and the signed 12 h difference plotted for the first sequence.

```r
source("54_enzyme_controls/enzyme_inputs.R")
counts <- read_control("counts/counts.tsv")
subset(counts, assay=="ACE" & scope=="expanded_nonCGI" &
       hexamer %in% c("ACCGTA","TACGGT"))
rates <- read_control("rates/expanded_nonCGI.tsv")
one <- subset(rates, hexamer %in% c("ACCGTA","TACGGT"))
one[c("hexamer","ACE_0h_pp","ACE_12h_pp","ACE_minus_rc_pp_per_h")]
12 * one$ACE_minus_rc_pp_per_h[one$hexamer=="ACCGTA"]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/24_54_biochemical_review_README.log)

The two results are **averages across occurrences** of each word. The experiment did not link the two sides of one DNA molecule. Net ACE protection can rise through increased formation or slower removal of 5hmC. The [original plan](../../reviews/strand_biology/tet_audit_plan.md) followed knowledge of the WGBS pattern and preceded examination of the ACE calls. It expected weaker agreement between the two directional profiles than between the single orientations. Outside islands the corresponding correlations were **0.757 and 0.669**, respectively. That prediction failed.

### Which choices matter?

- [54b01](section_54b01_reference_material.R) identifies the [two assays and twelve libraries](tables/endpoints.tsv), [TET data](tables/tet_files.tsv) and [hairpin control files](tables/hairpin_files.tsv). [54b02](section_54b02_coordinate_check.R) asks why the first count attempt stopped. More than 99% of calls in both chromosome 1 checks identify a CpG at the deposited base. [Moving by one base](tables/coordinate_shifts.tsv) reduces this to about half. [Every mismatch](tables/non_cg_calls.tsv) keeps its source row and nine-base window. The reason for these exceptions is unresolved.
- [54b03](section_54b03_purified_tet3.R) rebuilds both slopes behind each workbook mean from [measured time points](tables/time_points.tsv). A blank in the fit can occur even with an assay value. Of 255 [substrates](tables/substrates.tsv), 49 complete CpGs represent 38 different six-base words. The [activity comparison](tables/activity_agreement.tsv) changes with the order of logs and averaging. The review's discrepancy with the paper remains. See [what could be checked](VERIFICATION.md#what-the-measurements-do-not-settle).
- [54b04](section_54b04_strand_checks.R) subtracts the exact partner, first for the 16 CCGT comparisons, then for [six cores](tables/core.tsv), [both genomic strands](tables/strand.tsv) and [4,096 equally weighted eight-base contexts](tables/correlations.tsv). A reverse copy with reversed sign adds no independent observation. [54b05](section_54b05_tet3_figure.R) uses just the asymmetric MCGW pairs, where M is A or C and W is A or T. The ACGT core satisfies both orientations and drops out. [54b09a](section_54b09a_tet_support.R) compares [coverage](tables/tet_depth.tsv) and [nine paired estimates](tables/tet_core_changes.tsv) with the [disjoint comparisons](tables/tet_repeats.tsv). Those nine estimates share six libraries.
- The [island boundary calculation](../54_enzyme_controls/tables/boundary_effects.tsv) recovers the deposited WGBS series by a second exclusion. The comparison above uses the original single exclusion consistently for both chemistries. The [neuronal context analysis](../58_evoc/section_58q_context.R) uses the empirical profiles.

## What changes when the strands are linked?

[54e05–07](../54_enzyme_controls/README.md) read both halves of a substrate and fit the biochemical scores to purified reactions. [54b09b](section_54b09b_linked_controls.R) counts the [single-sided pairs](tables/linked_pairs.tsv). Of the strong discordant pairs in the two DNMT3A trials, 4,062/4,351 and 3,696/4,130 retain protection on the higher-scoring side. [Unbalanced flanks](tables/flank_bases.tsv) and [incomplete sequence coverage · EC2 preview](../index.html#file/54_biochemical_review/tables/octamer_support.tsv.gz) matter for the magnitude. The complete grid restores missing rows with undefined probabilities. No choice of matched width in [this comparison](tables/published_counts.tsv) recovers both published counts.

A positive coefficient on the DNMT1 score remains possible in a DNMT3A reaction. Inspect the [balanced and half-specific estimates](tables/assay_models.tsv) and [nonlinear alternatives](../54_enzyme_controls/tables/pure_specificity.tsv) before assigning an effect to an enzyme. [54b09c](section_54b09c_maintenance_orientation.R) independently locates the validation sequences in Table S1. [The Figure S8 labels](tables/dnmt1_labels.tsv) describe the already modified partner. The [random-flank assay](tables/dnmt1_orientation.tsv) supports the target orientation. These are different checks. The [dated hairpin plan](../../reviews/strand_biology/hairpin_plan.md) identifies which analyses were added after seeing the fitted slopes.

## Return after the adult EM and evoC measurements

These are post hoc checks of restrictions on [57](../57_em/README.md) and [58](../58_evoc/README.md). The adult pools share mice across the two measurements.

1. [54b06](section_54b06_common_scale.R) asks whether one common offset and multiplier could explain the adult EM observations. At depth three the difference in mean modification between the two disjoint chromatin groups requires a multiplier of **2.747**. Their strand gaps instead require **0.726** and **0.432**. All [four pool pairs and three depths](tables/affine.tsv) give the same ordering. The offset cancels in every subtraction. A site-specific change remains possible.
2. [54b07](section_54b07_duplex_bounds.R) recovers [margins](tables/margins.tsv) at normal gains. Conditional on those percentages, a single modified side is possible in **8.02–53.81%** of control duplexes and **4.91–56.83%** of mutant duplexes. [These allocations](tables/hypothetical.tsv) demonstrate both extremes. A narrower observed gap alone cannot tell us which way the molecular fraction changed. [All bounds](tables/feasibility.tsv) also include state-specific constraints when untyped calls are available. [The historical calculation](VERIFICATION.md#rounding-at-the-boundary) has its own outputs.
3. [54b08](section_54b08_chemical_contrasts.R) separates the [adult effects](tables/adult_contrasts.tsv) at strong normal gains from their chromatin subgroup differences. The total gap contracts by 3.108 points, with 2.282 assigned to 5mCG. In the **additional** contraction at higher H3K4me3 and RING1B relative to lower H3K27ac, 5hmCG contributes the larger point estimate. The genomic interval on M minus half of total is [−0.289, +3.455] points for that contrast. There is considerable uncertainty in the partition.

## How the review chose external studies

[54b10a](section_54b10a_archive_hits.R) follows [the archive records](tables/archive_hits.tsv). [54b10b](section_54b10b_search_selection.R) separates the [five PubMed queries](tables/pubmed_queries.tsv) from [manual choices](tables/selected_sources.tsv). Only 27 of 52 selected records came from that search. The TET3 study is among the other 25. [54b10c](section_54b10c_reading_sources.R) distinguishes [failed and successful attempts](tables/reading_attempts.tsv). [54b10d](section_54b10d_reading_list.R) traces [the two reading lists](tables/reading_versions.tsv) to [identifiers and topics](tables/reading_list.tsv). The [original interpretation](../../reviews/strand_biology/literature.md) distinguishes precedence for individual findings from the combination studied here.

[54b11a](section_54b11a_published_panels.R) counts [Peg3 rows](tables/peg3_counts.tsv) from an earlier linked assay, checks [the physical spacing convention](tables/spacing.tsv) and retrieves [the published trial totals](tables/reaction_counts.tsv). [54b11b](section_54b11b_cerebellar_files.R) checks the [Gabel file prefix](tables/gabel_probe.tsv), [Beard library labels](tables/beard_libraries.tsv), [sorted granule series](tables/mellen.tsv) and [Piccolo data statement](tables/piccolo.tsv). The [Gabel chromosome comparison](../56_gabel/README.md) starts at the complete public release.

[Run order, historical attempts and limits](VERIFICATION.md) · [Original strand review](../../reviews/strand_biology/README.md) · [Back to the project](../README.md)
