# Early H2A.Z sensitivity in chapters 34 and 37

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/contacts/identity.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Two assignments in question](../../02_chromatin_signals/identity/assignments.tsv) · [Library height changes](../../24_offsets/tables/identity/repeat_tracks.tsv) · [Per-library verification](37w.tsv) · [Recalibration check](37x.tsv)

Two mutant records carry uncertain labels. The exchange and exclusion calculations address possible misassignment. They cannot diagnose the identity of either physical library. There are four early controls and four or three early mutants per assay. The shared [identity tests](../../shared/identity_effects.R) use all 70 or 35 label allocations at the original group sizes. Adult batches and genotype assignments stay fixed.

## 25 kb regional effects

[34i](../../34_regional/section_34i_early_identity.R) repeats all 135 tests at each of the two PC1 boundary conventions for all three assignments. Each version retains the original cohort regression, within-comparison BH and full-family BH. Separate Welch and permutation sensitivities use the same site masks. [Independent verification](34i.tsv) includes the original measures at all 88,448 clean bins. The first coordinates test compared R internal pointer attributes. Each ID and both boundaries are now checked directly. No reported direction changes. Four adjusted decisions switch on exchange and five on omission, all for the two affected early marks. This does not imply agreement of individual genomic bins. See [bin-level changes](../../34_regional/identity/changed_bins.tsv).

[34j1](../../34_regional/section_34j1_recalibrated_heights.R) starts from the regenerated 02b native height grids. For each of the eight physical files with a changed height under either version, the recorded remapping exactly recovers every one of 95,394 full 25 kb measurements after 1 kb storage, plus 2,201 nuclear intervals without that transfer. [The re-estimated heights](../../34_regional/identity/scaling_support.tsv) include some controls. [34j2](../../34_regional/section_34j2_recalibrated_effects.R) and [its check](34j.tsv) recover every recorded test and recompute all adjusted families after changing heights. No further interval or adjusted decision changes. The primary switched, marked contrast in early H2A.Zac changes from +0.103485 as recorded to +0.145192 on exchange and +0.145145 after exchange and recalibration. Exclusion gives +0.145965 and +0.145924.

## Regulatory sites and activity groups

[37w1](../../37_nuclear/section_37w1_early_library_means.R) and [37w2](../../37_nuclear/section_37w2_early_effects.R) preserve 1,658 early, 1,658 adult and 1,658 direct age estimates per assignment, with [every comparison · EC2 preview](../../index.html#file/37_nuclear/identity/comparisons.tsv.gz) in the same units as the source effect. [37x](../../37_nuclear/section_37x_recalibrated_profiles.R) measures the additional [height changes · EC2 preview](../../index.html#file/37_nuclear/identity/rescaled/changes.tsv.gz). These comparisons share libraries and often share sites. Their totals are counts of sensitivities.

| Comparison | Early direction switches | Early interval switches | Age direction switches | Age interval switches |
|---|---:|---:|---:|---:|
| Recorded to exchange | 666 | 368 | 463 | 209 |
| Recorded to exclusion | 645 | 254 | 316 | 184 |
| Exchange, additional recalibration | 15 | 24 | 41 | 40 |
| Exclusion, additional recalibration | 0 | 1 | 0 | 4 |

Both independent verifiers repeat the direct early Welch calculation and fixed-size permutations. The age variance and degrees of freedom are checked separately. All adult estimates agree exactly. All original 37w tables remained [byte-identical](37w_after_share.log) after the shared comparison was extracted. The direct Hi-C network comparisons use no signal from these two libraries and need no remeasurement. The later 37r–v histone histories explicitly select other marks. The 36 architecture, 38 gene and 66 non-CG measurements restrict the relevant early arms to other marks or ages. Within 34f and 34g only adult Z signals feed the tested axes.
