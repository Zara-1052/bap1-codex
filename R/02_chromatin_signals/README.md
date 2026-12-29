# 02 · Which chromatin tracks can be compared?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/02_chromatin_signals/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The input is a relative intensity track for one named library or reference. A file used to illustrate a genotype can be a copy of an individual mouse. Do not count it as another replicate. Signal heights also depend on normalization. An increase in a region does not establish a genome-wide abundance increase.

1. [02a](section_02a_tracks.R) rebuilds the [194-track catalog](tables/chromatin_tracks.tsv). Look up `role` before comparing samples. The [identity table](tables/reference_identity.tsv) tests 82 additional files by exact byte content. A blank match means that none of the 194 files had those bytes. It leaves the file's construction unknown.
2. [02b](section_02b_signal_grid.R) checks every original interval before expanding it to a [50 bp grid](tables/tracks_qc.tsv). At an off-grid boundary only covered bases contribute. Compare the [22,116 individual queries](tables/off_grid.tsv) to the exact BigWig means. The original pilot used the first library of each mark and stage. [Pilot results](tables/tracks_pilot.tsv) use this same rule.
3. [02c](section_02c_k36_identity.R) checks the 12 shared donors and follows one discordant label. In H3K36me2, mouse 3193 is mut4 at preparation, ctrl4 at submission, and S8 in the file name. Its [Atoh1 signal](tables/k36_markers.tsv) relative to the flanks is 2.83, above every control. The Bap1 ratio for this mark overlaps across groups. The [two landmarks](figures/k36_identity.pdf) support retaining the historical sensitivity analysis. They cannot independently genotype the tissue.

Inspect the [submitted and planned names](tables/k36_to_pools.tsv). Me3 used different preparation and submission indices. [Elapsed days](tables/K36_age_intervals.tsv) to the preparation date are 129 or 154 for males and 163 for females. Interpreting these as collection ages assumes no storage delay. Use “adult” for the biological group, retaining P60 only where it identifies a release.

Run 02a then 02b on EC2 to create the large grids for [03](../03_regions/README.md). Section 02c needs 02a, [01f](../01_measurements/section_01f_donors.R), the private workbooks, the reported Bap1 exon coordinates and the raw tracks. The saved tables and figure are portable. [Checks on every grid value](../verification/core/signal_bins.tsv) · [Track summaries](tables/individual_tracks.tsv) · [Cohort chronology](../../investigations/cohorts/README.md) · [Fragment-based measurements](../20_fragments/README.md)

## Two early H2A.Z libraries

[Promoter profiles from the original alignments](../63_chromatin_identity/section_63p_antibody_profiles.R) and [plotted BigWigs](../63_chromatin_identity/section_63p2_profile_tracks.R) both place early H2A.Zac mutant 3 closer to H2A.Zub and early H2A.Zub mutant 2 closer to H2A.Zac. The [second test](../../reviews/opus_audit/genotype_sweep_chromatin/verify/README.md) used different chromosomes and promoters. These profiles do not identify the original tubes, animals or antibody labels.

[02d](section_02d_early_Z_identity.R) keeps three [assignment lists](identity/assignments.tsv). The recorded version preserves every label, exchange changes only these two mark assignments, and exclusion keeps all eight controls while dropping one mutant per mark. Filenames and measured tracks stay fixed. The label `early` identifies this particular series and remains distinct from `P12`. Treat the exchange and exclusion as sensitivities until sample identities are independently established.

[02e](section_02e_developmental_labels.R) repeats [41g](../41_development/section_41g_signal.R), [42e](../42_lineage/section_42e_chromatin.R) and [42g](../42_lineage/section_42g_distance_sensitivity.R) at the original heights. [02f](section_02f_rescaled_sites.R) and [02g](section_02g_rescaled_contrasts.R) repeat normalization first using the [24zc measured scale and rounding](../24_offsets/section_24zc_early_percentiles.R). For the log₂ signal ratio at mature P63 versus P14 reference sites in chapter 42, the early mutant-minus-control contrast is sensitive to the assignment.

| Early mark | Recorded | Exchange, fixed scale | Omit, fixed scale | Exchange, repeat scale | Omit, repeat scale |
| --- | ---: | ---: | ---: | ---: | ---: |
| H2A.Zac | +0.012 | −0.134 | −0.127 | −0.134 | −0.127 |
| H2A.Zub | −0.265 | −0.119 | −0.182 | −0.119 | −0.182 |

The [whole-track offsets](../24_offsets/figures/early_offsets.pdf) are more sensitive to scale than the ratios between genomic sets in one library. Inspect the [fixed-scale results · EC2 preview](../index.html#file/02_chromatin_signals/identity/development.tsv.gz) and [normalization effects · EC2 preview](../index.html#file/02_chromatin_signals/identity/rescaled/consequences.tsv.gz). The [uncertainty calculation](../shared/identity_effects.R) preserves 4 versus 3 after exclusion and enumerates all 35 label assignments. Adult measurements stay unchanged. [Direct tests](../verification/core/02de.tsv) and [repeated site checks](../verification/core/02fg.tsv) separate agreement with the original measurements from the effects of each alternative. Also see [long genes](../index.html#dir/19_long_genes/identity), [regions](../34_regional/section_34i_early_identity.R) and [nuclear positions](../index.html#dir/37_nuclear/identity).

Run 02d after 02a. Run 02e after 41g, 42e and 42g using their saved tables. Repeating the scaling in 02f also needs the regenerated 02b signal files and 24zc, then 02g computes the three comparisons again.
