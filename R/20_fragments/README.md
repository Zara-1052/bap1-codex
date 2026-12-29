# 20 • Does Bap1 loss shift the balance between early and late regulatory sites?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/20_fragments/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Open the [figure](figures/age_fragments.pdf), then the [single-library example](section_20e_age_contrasts.R). It starts with a control preparation and counts fragments at 5,524 sites with late H3K27ac peaks and 4,986 with early peaks in the normal Frank reference. A midpoint on the edge of either window counts. A site with no fragment contributes zero. The ratio compares the **mean per site** in each group.

In P12 samples, the mutant minus control difference in the log₂ ratio of late to early signal was +0.355. In adults it was −0.518. The [direct age contrast](tables/ac_interactions.tsv) was −0.873 with a collection-adjusted 95% interval of −1.090 to −0.655. Look for `FrankLate`, `FrankEarly`, `unique`, `core_ratio` and `collection`. This is a contrast between two cohorts. It cannot establish the path taken by a single animal, a change in total histone abundance or a particular developmental delay.

## What would distinguish the alternatives?

If fragment processing drove the reversal, changing the mapping quality, duplicate rule or fragment length filter might erase it. The [P12](tables/H3K27acEarly_effects.tsv) and [adult](tables/H3K27acLate_effects.tsv) estimates retain opposite signs for all six rules. The [adult ATAC estimates](tables/ATAC_effects.tsv) describe accessibility in a different collection.

The sites matter. The mature P63 versus P14 atlas markers give **positive** shifts at both ages. Within the same P14 DNase panel, the adult effect is −0.484 for age-exclusive peaks and −0.010 for the extreme fifths by signal ratio. The [weighted comparisons · EC2 preview](../index.html#file/20_fragments/tables/history_frag.tsv.gz) ask two further questions. How do different normal age scores behave at the same atlas sites? How much of the difference remains when the other score and measured baseline are similar? With all measured control features balanced, the adult Frank minus Zhao difference is −0.495. It ranges from −0.310 to −0.204 when held-out library groups are used. The splits overlap. These ranges describe sensitivity, while the t intervals describe variation between preparations.

## Reading and execution

Select numbered blocks in VS Code from `research/R`, or run the scripts with the commands in their headers. In this chapter EC2 supplies private inputs, the mariner R library and the Python readers from [shared/formats.R](../shared/formats.R). Sections 20e and 20h can run after transfer with the saved inputs and R packages data.table, R.utils, ggplot2 and patchwork. Section 20h reads the saved results of 20g. Table numbers in this guide are independent of any plot limits.

| Section | Trace the decision | Inputs and resulting data |
|---|---|---|
| [20a](section_20a_libraries.R) | Which age, preparation and accession belong together? | [ENA inventory](../../investigations/rna/tables/public_bioproject_ena.tsv), retained XML and headers produce the [public key](tables/public_metadata.tsv), [lab key](tables/local_bams.tsv) and [public realignment list](tables/realignments.tsv). |
| [20b](section_20b_pair_fragments.R) | When do two reads represent one fragment? | Lab BAMs become paired tables with [inspection counts](../index.html#dir/20_fragments/tables/bam_counts). The [decoder](bam_fields.cpp) exposes alignment fields through htslib. The [R calculation](mate_table.R) handles reciprocal coordinates, CIGAR-aware outer endpoints, mapping quality and retained records. |
| [20c](section_20c_public_reads.R) | How many original pairs can we account for after filtering and alignment? | Adult fragment files and trim reports give [depth by preparation](tables/public_depth.tsv) and [chunk records](tables/public_chunks.tsv). |
| [20d](section_20d_sites.R) | Which sites and which positions count? | The [window functions](fragment_windows.R) count midpoints in three window sizes under six filters. See [panel definitions · EC2 preview](../index.html#file/20_fragments/tables/site_counts/panels.rds), [individual matrices](../index.html#dir/20_fragments/tables/site_counts) and [library order](tables/site_counts/libraries.tsv). |
| [20e](section_20e_age_contrasts.R) | What changes with age? | [Assignments · EC2 preview](../index.html#file/20_fragments/tables/site_groups.tsv.gz) identify both the zero-based original panel row and one-based R count row. Follow [P12 · EC2 preview](../index.html#file/20_fragments/tables/H3K27acEarly_ratios.tsv.gz), [adult · EC2 preview](../index.html#file/20_fragments/tables/H3K27acLate_ratios.tsv.gz) or [ATAC · EC2 preview](../index.html#file/20_fragments/tables/ATAC_ratios.tsv.gz) observations through [the model](library_contrasts.R). |
| [20f](section_20f_identity.R) | Is a numbered track really the expected preparation? | Correlate counts with measured profiles after normalizing depth. Inspect the [full matching diagnostic](tables/residual_mapping.tsv) and [differences](tables/identity_consequences.tsv). |
| [20g](section_20g_markers.R) | Is late activity defined by peak calls, signal or cell state? | [Normal history groups and weights](../../investigations/nuclear/history_methods.md) are supplied to isolate their behavior on new counts. Inspect [applied weights · EC2 preview](../index.html#file/20_fragments/tables/marker_weights.rds), [excluded preparations](tables/excluded_libraries.tsv) and [observations · EC2 preview](../index.html#file/20_fragments/tables/history_frag_libraries.tsv.gz). |
| [20h](section_20h_age_figure.R) | Which observation determines each plotted point? | [Point data](tables/ac_age_points.tsv) and [contrast data](tables/ac_age_plot.tsv) redraw the [figure](figures/age_fragments.png). Panel B uses a different vertical range from A. |

Execute [40a](../40_spatial/section_40a_nested_windows.R), [41](../41_development/section_41f_lab_measurements.R) and [42](../42_lineage/section_42d_lab_measurements.R) before 20d–f. These chapters provide [ATAC · EC2 preview](../index.html#file/40_spatial/panels/atac_metadata.rds), [Frank · EC2 preview](../index.html#file/41_development/tables/frank/anchors.rds) and [lineage · EC2 preview](../index.html#file/42_lineage/tables/anchors.rds) anchors as well as the 1,001 bp profiles. The ATAC sets are genotype-selected. Set `BAP1_ANCHOR_SOURCE=retained` to repeat the isolated comparison with the original prepared panels. The [ordered key check](../logs/chromatin/check_anchors.1.log) confirmed every mask and coordinate. The [signal check](../logs/chromatin/check_near.1.log) confirmed all 30 input columns on each panel. For an independent check of the H2A.Z registration, continue to [21a](../21_variant/section_21a_identity.R). For the historical laboratory reference and unmasked-index comparison see [the original paired analysis](../../investigations/masking/paired.md).

## Rerun only what changes

Use an empty local `BAP1_PAIR_DIR` for the large reconstructed fragments. Give 20b and all downstream fragment readers the same value to connect the stages. Without that variable, 20d and 21f read the original retained fragment files. The compact matrices transferred with this chapter already contain the newly counted rows. Binary alignment tools and temporary collator files stay on EC2.

```bash
# From research/R, with the mariner Rscript and the lab files available
export PATH=/data2/codex/work/environments/mariner_env/bin:$PATH
export TMPDIR=/data2/bap1-r/work/chromatin
export BAP1_PAIR_DIR=$(mktemp -d "$TMPDIR/pairs.XXXXXX")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript 20_fragments/section_20a_libraries.R
Rscript 20_fragments/section_20b_pair_fragments.R
Rscript 20_fragments/section_20c_public_reads.R
Rscript 20_fragments/section_20d_sites.R
Rscript 20_fragments/section_20e_age_contrasts.R
Rscript 20_fragments/section_20f_identity.R
Rscript 20_fragments/section_20g_markers.R
Rscript 20_fragments/section_20h_age_figure.R
```

Change an endpoint or mask in 20d and repeat 20e–h. Change only a class definition in 20e and repeat 20e and 20h. Changes to the maps in 20f affect both 20g and the independent arm analysis in 21f. Changes to `library_contrasts.R` affect 20e and 20g before plotting. The unadjusted model uses Welch uncertainty. The adjusted model fits a genotype effect and collection intercepts in a balanced design. The reassignments enumerate balanced labels within the indicated strata and require exchangeability. They do not adjust for the exploratory search across site definitions.

## What could be checked?

The [comparison code](../index.html#dir/verification/chromatin) keeps reference values outside the R calculations. The [public checks](../logs/chromatin/check_20c.1.log) matched all 37 adult records, including fragment hashes, counts and medians. The original FASTQs and normalized SRA objects were absent. [Raw-input instructions and parameters](reprocess_public.R) are provided for an authorized staged copy. No new download, trimming, or alignment is counted as reproduced. This leaves the adult alignment stage unverified upstream of the supplied fragments. The P12 acetylation and adult ATAC counts start from their original BAMs.

All 237,428,820 individual window counts across 30 libraries matched in [P12](../logs/chromatin/check_20d.early.1.log), [adult H3K27ac](../logs/chromatin/check_20d.late.2.log) and [ATAC](../logs/chromatin/check_20d.atac.1.log). The [model checks](../logs/chromatin/check_20e.full.2.log) compare 23,760 ratios, 7,128 fits and 2,376 direct age contrasts, with exact label counts. The [reference score and figure checks](../logs/chromatin/check_20gh.4.log) compare 9,180 weighted library values, 2,160 estimates, 72 plotted observations and 16 intervals. Each field's largest numerical difference is in [the detailed comparisons](../index.html#dir/verification/chromatin/fields).

Three historical issues affect interpretation.

- [The initial model attempt](../../investigations/fragments/history/contrasts_dataframe.py) reached a Python method named `gt` when looking for the genotype column and stopped before fitting. The [corrected source](../../investigations/fragments/contrasts.py) explicitly selects that column. No previous estimates exist for the failed call.
- The initial Frank residual subtracted a site mean only from tracks. It recovered 36 of 60 library and filter combinations. Centering both profiles within genotype recovered all 60, plus all 60 atlas comparisons. The [recorded matches](../logs/chromatin/check_20f.full.1.log) verify this change. The uncentered match already identified all 30 libraries, so the genotype contrasts are unchanged.
- The original [panel D](../../investigations/fragments/figures/age_fragments.pdf) ended at +0.58 while one P12 interval reached +0.623. The [historical axis](figures/historical/peak_axis.pdf) clips [0.043 log₂ units](../verification/chromatin/20h_axis.tsv). The revised figure extends to +0.68. The estimate and uncertainty are unchanged.

The additional historical positive-TLEN filter applied in the Opus analyses is separate from these midpoint counts. Section 20b records its consequences alongside full-pair counts for the later ubiquitin analysis.

The [20b full-record comparison](../logs/chromatin/summarize_20b.1.log) checks all 78 original lab BAMs. The 70 two-mate tables held 949,871,662 fragments. For the overlapping set of 32 files in the read-1 route, the obsolete positive-TLEN rule kept 213,516,694 of 426,809,532 proper autosomal fragments. Counting both orientations restored 213,292,838. The [per-library consequences](../verification/chromatin/20b_halfpair_consequence.tsv) show the depth changes. These totals share files and should not be added together. Each fragment comparison included multiplicities, coordinates and mapping quality. The earlier audit's secondary scratch copy was absent. Both historical releases were readable and the full-file hashes agreed with the prior auditor's receipt.

The [20b check](../verification/chromatin/check_20b.R) reads the fresh files from the same `BAP1_PAIR_DIR` as the analysis. It includes the complete [per-library reconciliation](../verification/chromatin/summarize_20b.R) when all libraries are rerun in one invocation. Use the second script after separately verified subsets. Run [20a](../verification/chromatin/check_20a.R), [20c](../verification/chromatin/check_20c.R), [20d](../verification/chromatin/check_20d.R), [20e](../verification/chromatin/check_20e.R), [20f](../verification/chromatin/check_20f.R) and [20g–h](../verification/chromatin/check_20gh.R) with plain `Rscript` from the same project root to revisit the other comparisons.

A second complete run used the independently rebuilt chapter 40–42 panels and the new 20b pairs. The [count comparison](../logs/chromatin/check_connected.1.log) agreed in all 237,428,820 entries. The [dated contrasts](../logs/chromatin/check_20e.connected.1.log), [identities](../logs/chromatin/check_20f.connected.1.log) and [reweighted comparisons and plotted data](../logs/chromatin/check_20gh.connected.1.log) agreed under the same criteria as the supplied-panel checks. To repeat in separate destinations, set `BAP1_SITE_DIRECTORY` for 20d–g, `BAP1_FRAGMENT_OUTPUT` for 20e–h and `BAP1_FRAGMENT_FIGURES` for 20h. Keep these variables set through the corresponding verification scripts.

### Shared trimmed reads

The [first synthetic check](../verification/chromatin/check_staging.R) covers mate digests and code identity. The [shared-stage check](../verification/external/check_59_staging.R) in [59](../59_masking/README.md) verifies both release orders with and without the two fastp reports. The separate [one-pair collector](../verification/chromatin/check_20_staged_collector.R) now carries the same synthetic input through binary decoding, Parquet output, a deliberate digest rejection and restart. [Both orders](../verification/chromatin/20_collector_fixture.tsv) match the [historical staging log](../../logs/staging_verified.log). They move the five retired paths aside in private storage. This checks which paths remain usable and does not exercise actual deletion. No real read processing is inferred from the fixture. [Run log](../logs/chromatin/staging_complete.1.log)

## Why three realignment attempts stopped before their inputs arrived

[20c2](section_20c2_input_checks.R) evaluates the early and revised file checks on the 20a metadata and the saved EC2 SRA XML. No download is made. Among the [37 selected runs](tables/input_checks/realigned.tsv), 31 would have passed the first source list. Accepting the second listed host for original FASTQs raises that to 36. The last run, H3K27me1LateMut4, used a [mirror on the same normalized archive record](../../investigations/fragments/me1_mirror.py). See [all file decisions](tables/input_checks/files.tsv) and [the three actual rejected attempts](../verification/chromatin/history/check_inputs/first_failures.tsv). Two attempts ran the [earlier version](../verification/chromatin/history/edits/e9d1138f70.diff) and stopped before downloading either original mate. The traceback in [one log](../../logs/k4_progress_part1.log) shows the later line of code. The recorded program hash identifies the running version.

The [81 size and MD5 confirmations](../verification/chromatin/history/check_inputs/file_receipts.tsv) cover all 62 original mates and six normalized archives, including repeats after interrupted jobs. These are checks of the recorded inputs. The raw files are absent. The [same section](tables/input_checks/local_bams.tsv) compares prefilter pair counts with public spots for the original eight P12 acetylation and twelve ATAC libraries. All 34 H2A.Z-family libraries instead have a denominator of two indexed alignments per pair. [All 54 terminal records](../logs/chromatin/check_20c2.1.log) match. Read [the historical interruption note](../../logs/fragment_interruptions.md) for the chronology. Run 20c2 after 20a–c if a public source or local denominator changes.
