# 49  Do DNA and nuclear RNA distinguish the same histone groups?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/49_four_dna/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

**At distant parts of 731 genes, the discordant comparison gives +0.99 points for 5mCG and −0.52 points for 5hmCG.** The adult nuclear RNA difference in the eight reserved libraries is −0.158 log₂. Matching on RNA change in six other libraries reduces the DNA differences to +0.36 and −0.08 and the held RNA difference to −0.003. Including a response to the mutation changes the comparison. It cannot tell us whether transcription precedes the DNA change.

Start at [the compact comparison](tables/paired.tsv) with `analysis = remote`, `band = distant_body`, `method = dna`, `contrast = discordant` and `stage = adult`. [The full table · EC2 preview](../index.html#file/49_four_dna/tables/effects.tsv.gz) adds squared terms, H3K36me3 and RNA adjustments, and comparisons of estimates between methods. The calculation is in [49d](section_49d_paired_DNA.R).

## Three choices to inspect

**Which site?** [48a](../48_inside_genes/section_48a_gene_regions.R) defines a summit, its 4,001 bp window, its flanks and its gene. [49a](section_49a_matching_flanks.R) also reconstructs the histone study's 1 kb tiles at offsets −10 to −3 and +3 to +10. Their distances depend on the summit's location within a tile. See [the membership · EC2 preview](../index.html#file/49_four_dna/tables/flank_membership.tsv.gz). Distant sequence excludes all bases within 10 kb of every primary summit. It shares no CpG with the exact 2,001–10,000 bp flanks. The tile-based flanks can extend another 999 bp. [The overlap audit](tables/overlap.tsv) finds 10,746 shared dyads across the full panels. [49b](section_49b_four_populations.R) retains the [eligibility record · EC2 preview](../index.html#file/49_four_dna/tables/eligibility.tsv.gz) for every requested population.

| Population | Eligible units | Comparison |
| --- | ---: | --- |
| main | 4,752 | Active H2AK119ub gain windows |
| genes | 760 | One nominated window per expressed gene |
| sides | 4,738 | Both sets of flanking tiles available |
| remote | 731 | Window, tile flanks and distant gene body |
| body | 638 | Window and whole gene after full-width masking |
| solo and nearby | 2,734 and 2,004 | Refit the sides comparison using a 22 kb isolation rule |

**Which contrast?** [49c](section_49c_refit_weights.R) uses the 288 histone assignments in [29l1](../29_polycomb/section_29l1_four_groups.R). The median cut is made on the full parent panel. `discordant` contrasts relatively lower H3K27me1 and higher H3K36me2 change with the reverse. `concordant` contrasts both higher with both lower. Inspect one nominated group and its [entropy constraints](../29_polycomb/cross_design.R), then follow [one of the 15 fit families](tables/fit_summary.tsv). Each locus belongs to a single arm per nomination. Averaging the weights over nominations can put one locus in more than one arm.

**Which samples?** In [the refit](refit_groups.R), a female and male control at each age provide the matching DNA. Estimate genotype effects in the other suffix or batch, then exchange roles. Compare [the same DNA pools · plain TSV](../reading/tables/49_four_dna/tables/pools.tsv) with the [earlier analysis · plain TSV](../reading/tables/48_inside_genes/tables/four_pools.tsv). The `frozen` groups in this chapter reuse the original histone weights after restricting to shared sites. In [the profile calculation](paired_profiles.R), each omission removes every contribution of one chromosome, then renormalizes within each arm. Pool intervals use four contrasts per age. The difference across ages uses independent-cohort uncertainty. P12 suffixes do not imply two early processing batches.

## What could change the interpretation?

- [49e](section_49e_held_controls.R) separates balance in fitted controls from [balance in the test controls](tables/control_check.tsv). The maximum cumulative gap uses the entire probability mass tied at a common value. [Held mark checks](tables/markers.tsv) assess both histone shifts on libraries outside selection.
- [49f](section_49f_expression.R) recomputes [RNA differences](tables/rna.tsv) and [the library design · EC2 preview](../index.html#file/49_four_dna/tables/rna_designs.rds). Control and mutant libraries 1, 2 and 4 supply the training RNA comparison. Libraries 3, 5, 6 and 7 are reserved per genotype. 
- [49g](section_49g_direction_counts.R) checks if the mean reflects a majority of loci. Among positive-weight genes, 314/361 and 298/355 show observed 5mCG increases in the two discordant arms. Both can increase when their mean changes differ. The [distribution table](tables/distributions.tsv) reports signed counts and weighted positive fractions separately.
- The [restricted S8 comparison · EC2 preview](../index.html#file/49_four_dna/tables/effects.tsv.gz) keeps the 96 assignments using only the control from pair 4 for baseline H3K36me2. In the tile-minus-window contrast this gives +0.91 points for discordant 5mCG and −0.89 for concordant 5hmCG. [Refitting by isolation](tables/subset_effects.tsv) addresses a different issue, the location of another nearby summit. See the [original sensitivity discussion](../../investigations/four_dna/README.md) and [the full checks, including an initial R indexing mistake](../verification/external/README.md).

## Execution

Use chapter 48 through d, [chapter 10](../10_rna/README.md), [chapter 29](../29_polycomb/README.md) and the [45a roster](../45_acquisition/tables/libraries.tsv). Run 49a through g in letter order using the Rscript commands in the headers. The large integer-count reconstruction and all rotations are best run on EC2. The saved [cohorts](../index.html#dir/49_four_dna/tables/cohorts) and [fitted weights](../index.html#dir/49_four_dna/tables/fits) allow direct entry at d on a laptop. By default b uses the frozen H3K36me3 array. The second run uses all 18 regenerated signal arrays. The original [analysis plan](../../investigations/four_dna/plan.md), [methods](../../investigations/four_dna/methods.md) and [earlier interrupted run](../../investigations/four_dna/logs/recovery.txt) are preserved. [The independent reduction](../verification/external/check_49h.R) verifies the sample-named contrasts directly.

## Starting with recounted histone signals

[29l0](../29_polycomb/section_29l0_measurement_inputs.R) builds the panel inputs, [29l1](../29_polycomb/section_29l1_four_groups.R) and [29l2](../29_polycomb/section_29l2_disjoint_weights.R) define the groups and assignments, and [29m1](../29_polycomb/section_29m1_methylation_keys.R) prepares the DNA matching keys. After their connected runs, use the following settings from `research/R` in a fresh shell. Run [48a–d](../48_inside_genes/README.md), followed by 49a–g. A change to just the matching constraints starts at 49c once 49b has saved the eligible sets.

```bash
export BAP1_POLYCOMB_INPUTS=29_polycomb/tables/four_groups/connected
export BAP1_FOUR_GROUPS="$BAP1_POLYCOMB_INPUTS"
export BAP1_METHYL_KEYS=29_polycomb/tables/methyl/connected
export BAP1_FOUR_SIGNALS=29_polycomb/tables/connected
export BAP1_FOUR_REGIONS=48_inside_genes/connected_regions
export BAP1_MATCHED_DIR=49_four_dna/connected
```

The [reconstructed fits](connected/fit_summary.tsv) give the same biological decisions in the [paired comparison](connected/paired.tsv) and [separate RNA calculation](connected/rna.tsv). To see the effect of also requantifying the adult RNA, follow [19p](../19_long_genes/section_19p_four_group_rna.R) and its [24 tests](../verification/rna/19p_rebuilt.tsv). The early RNA still begins at retained counts. The [verification notes](../verification/external/README.md#from-the-new-histone-measurements) separate the two input routes and the earlier translation error.
