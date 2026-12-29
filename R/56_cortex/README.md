# 56cx · Does cortical Dnmt3a loss affect the strand association?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/56_cortex/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [earlier age comparison](../56_direction/README.md) and [Bap1 pilot](../56_pilot/README.md) suggested that the change in the favored strand could be related to methylation. This external genetic control perturbs a writer directly. All the measured outcomes are from male Neurod6-lineage **cortical** neurons. Here `tissue` names the source of a classification, not the tissue being measured. The [published design and original interpretation](../../investigations/direction/cortex.md) distinguish this comparison from a Bap1 measurement.

## Which controls define a gain?

[01](section_56cx01_screen_windows.R) follows [46e sample identities](../46_ring_dna/section_46e_public_libraries.R), [56f strand counts](../56_direction/section_56f_cortical_counts.R) and [53g eligible windows](../53_sequence/section_53g_populations.R). Check the [library list](tables/libraries.tsv) first. Each P0 control library has one contributor. Each P39 pool has two.

Add the two strands for the coverage screen. Require five or more calls in both P39 controls and two or more in every P0 control. Each clean 500 bp window needs five such CpGs and the wider mask clearance. For split 11, compare control 1 at P39 with P0 controls 1, 3 and 5. Use the other controls to measure the genotype response. Gains rise at least 20 percentage points, losses fall at least 20 and stable windows move at most five. Rotate both choices as in [the assignments](tables/assignments.tsv). The cerebellar labels from [45](../45_acquisition/README.md) use the same cortical coverage restriction. The selections overlap in [33,144 gain windows](tables/screen_coverage.tsv) under screen 11.

[02](section_56cx02_strand_measurements.R) returns to separate strands. For the main comparison every library covers each side. The other rules are three calls on each side or one in the four P39 pools only, retaining the same screening requirements. Look at chr19 before summing [the chromosome cross-products · plain TSV](../reading/tables/56_cortex/tables/cortical_design.tsv) and [oriented terms · EC2 preview](../index.html#file/56_cortex/tables/cortical_numerators.tsv.gz). The displaced preference class here requires an absolute A difference of two SD with no TET cutoff.

## What changes?

[03](section_56cx03_age_interaction.R) calculates the cKO minus control effect at each age, then P39 minus P0. These are independent cross-sectional samples. The slope is in percentage points per SD of a single oriented DNMT3A score.

| Gain labels | P0 effect | P39 effect | Change [chromosome interval] |
| --- | ---: | ---: | ---: |
| Cortex | −0.473 | −1.190 | −0.717 [−0.749, −0.685] |
| Cerebellum | −0.359 | −0.860 | −0.501 [−0.549, −0.453] |

[04](section_56cx04_label_comparison.R) estimates the difference using matched chromosome omissions. The interaction is 0.216 points more negative on cortex-labeled gains. [05](section_56cx05_individual_libraries.R) checks every selected position on the two complementary assignments and recovers [individual estimates](tables/cortical_libraries.tsv). On the first assignment the two P39 mutant pools have slopes of −0.052 and −0.060. Total modification differs by −45.11 points at P39. This large effect and a nonzero shifted-score interaction limit transfer of the genetic finding to the Bap1 measurements.

[4,032 effects · EC2 preview](../index.html#file/56_cortex/tables/cortical_effects.tsv.gz) · [Separate screens · EC2 preview](../index.html#file/56_cortex/tables/cortical_splits.tsv.gz) · [Label contrasts](tables/cortical_contrasts.tsv) · [Individual base comparison](../56_flanks/README.md) · [Verification](../verification/external/README.md#cortical-selection)

Run 01 and 02 in order. Then run 03, followed by 04 or 05. Step 01 needs the retained EC2 archives because the original allC files are absent. From the saved matrices and tables, 03 and 04 can run locally. The returned chromosomes also support 02 and 05. Changing sample eligibility affects everything downstream. Changing only the age comparison in 03 affects 04 and the group check in 05.
