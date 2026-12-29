# 29 · Is the H3K27me3 response associated with nearby developmental changes?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_regions/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Normal H3K27me3 change between P7 and P21 correlates more strongly with the adult Bap1 response at the flanks than at the center. In [29i05](section_29i05_spatial_correlations.R) Spearman ρ is +0.226 at 11–50 kb and +0.059 at the central five tiles for 4,752 sites. [The earlier analysis](../29_reference/README.md) first asked about loss of the mark at the center. Looking to the flanks after that test was exploratory.

[29i10](section_29i10_center_and_flanks.R) compares the same laboratory libraries after matching local characteristics. In the group with the larger normal flanking increase, how much more does adult H3K27me3 increase at the center? The difference changes direction with matching. That sensitivity limits the evidence for a simple spreading interpretation.

| Comparison | Center | Outer flanks | Center minus outer, paired 95% interval |
|---|---:|---:|---:|
| Unadjusted | +0.383 | +0.149 | +0.234 [0.144, 0.324] |
| Local match | −0.031 | +0.086 | −0.117 [−0.208, −0.027] |
| Additional regional match | −0.052 | +0.001 | −0.053 [−0.113, 0.008] |

Each entry is mutant minus control for the log2 ratio of the high-group to low-group mean. Use [the estimates · EC2 preview](../index.html#file/29_regions/tables/regional_effects.tsv.gz) with `score=outer_P21mP7`, `stage=adult`, `mark=me3` and `scope=all`, or inspect [the individual libraries · EC2 preview](../index.html#file/29_regions/tables/regional_libraries.tsv.gz). The paired intervals use four laboratory pairs. Other columns show the Welch calculation.

## Are the reference series independent?

[29i01](section_29i01_repeated_inputs.R) compares all 171 pairs among 19 public ChIP inputs. Across 2,290,720 eligible tiles, the P7 inputs GSM6957476 and GSM9722306 correlate at 0.999999 in level and 0.999998 after adjacent-tile differencing. The next-largest differenced correlation is 0.534. Despite the high agreement, [none of the positive tile values is identical](tables/regional_input_agreement.tsv).

[29i02](section_29i02_input_provenance.R) compares the [underlying runs](tables/regional_input_sources.tsv). Two submitted parts in one series add up to the same 28,482,845 spots, 2,164,696,220 bases and 1,357,239,122 compressed bytes as the single file in the other series. These observations suggest shared input material. They do not prove byte identity. Inspect the `no_shared` estimate in [the age checks](tables/regional_age_checks.tsv) before using input-normalized measurements from both studies as independent support.

## Follow a summit through the analysis

1. [29i03](section_29i03_regional_tiles.R) puts every gain or control-active summit on a [1 kb grid · EC2 preview](../index.html#file/29_regions/tables/regional_grid.tsv.gz). A central window contains the summit tile plus two neighbors on each side. The two flanks retain their own denominators. Narrow windows require every tile, broader windows at least 70 percent on each side. [Coverage counts](tables/regional_grid_coverage.tsv) · [41 public tracks and 82 lab tracks](../index.html#dir/29_regions/tables/grid)
2. [29i04](section_29i04_developmental_signals.R) keeps the [public IP-to-input map](tables/public_ip_input.tsv). The first two H3K27me3 IPs at each stage share an input. Average that pair before combining independent input units. The public gap is flank minus center. The laboratory focal signal is center minus flank. [Regional values](../index.html#dir/29_regions/tables/derived) · [Measurement formulas](regional_measurements.R)
3. [29i05](section_29i05_spatial_correlations.R) repeats the matched-location correlation with each response and disjoint replicate series. [29i06](section_29i06_sequence_composition.R) calculates GC fraction and CpGs per usable kb. A CpG crossing a boundary belongs to the tile with its C. [29i07](section_29i07_reference_splits.R) keeps corrected, IP and input estimates separate. The P12-to-P21 correlation between the two original input halves at 11–50 kb is −0.935. Using the same replicate-number grouping at both ages gives +0.105. The corresponding input-corrected estimates are −0.249 and +0.555. [Full split table](tables/regional_age_concordance_corrected.tsv)
4. [29i08](section_29i08_reversed_split_key.R) corrects a specific ordering mistake. The original interval condition listed `123/45`. The loop actually emitted `45/123`. The reversed key omitted six intervals. Restoring them gives a 95% chromosome interval of 0.903–0.930 for the flanking input-corrected P21-minus-P7 agreement of 0.918. No point estimate or membership changes. The [original](tables/regional_age_concordance.tsv) and [six new intervals](tables/regional_added_intervals.tsv) are separate.
5. [29i09](section_29i09_developmental_groups.R) uses 4,746 sites with complete center, near and outer coverage. Upper and lower quartiles come from the training chromosomes alone. [Nineteen of 112 attempted matches](tables/regional_balance.tsv) lacked support. The [held-out failures](../verification/chromatin/fields/29i09_failures.tsv) can have distinct solver warnings. All support decisions match. [29i10](section_29i10_center_and_flanks.R) additionally holds out the half of the adult H3K27me3 panel used for baseline matching, and resamples whole chromosomes for [covariate differences · EC2 preview](../index.html#file/29_regions/tables/regional_covariates.tsv.gz).

## Execution and evidence

Run 29i01–10 in mariner_env from `research/R` after [03b](../03_regions/README.md), [29b1–3](../29_polycomb/MEASUREMENTS.md), [29j01](../29_joint/README.md) and [29f01–04](../29_reference/README.md). Sections 29i01–03 and 29i06 require the EC2 source archives. Four Laas H3K27ac tracks start at their original BigWigs. For the other 37 tracks this comparison starts at retained 1 kb arrays. Use `BAP1_WORKERS=1` interactively. The saved [primary summary · EC2 preview](../index.html#file/29_regions/tables/regional_summary_primary.tsv.gz) and [correlation table](tables/regional_correlations_primary.tsv) support inspection without those archives.

- [Input and grid checks](../logs/chromatin/check_29i01_03.1.log) include the 779 chromosome medians, 30,222,576 individual track means and 1,596 direct interval sums. [All 55,838,052 derived fields](../logs/chromatin/check_29i04.1.log) agree exactly, with identical missingness.
- [29i05–08 checks](../logs/chromatin/check_29i05_08.1.log) cover the primary and three additional populations. Setting `BAP1_REGIONAL_POPULATION` to `gain`, `other` or `public` in 29i05 runs those [optional comparisons](../index.html#dir/29_regions/tables/additional). The [source replay](../verification/chromatin/replay_29i.py) confirms these additional results separately from the historical primary release. Four restored chromosome intervals match the independent 29i05 table. The [other two](../verification/chromatin/fields/29i08_intervals.tsv) use the original half signals directly.
- [29i09–10 checks](../logs/chromatin/check_29i09_10.1.log) verify 144,017 weights and all 29,988 library measurements, 4,464 contrasts and 3,720 covariate outcomes. [The original assignment replay](../verification/chromatin/replay_29i09.py) also recovers [all 50,056 selections](../logs/chromatin/check_29i09_replay.1.log).
- For the two source replays, use astra Python with `BAP1_REGIONAL_REPLAY` and `BAP1_REGIONAL_MATCH` set to separate fresh paths in private `TMPDIR`. Keep these settings to run [check_29i05_08.R](../verification/chromatin/check_29i05_08.R) and [check_29i09_replay.R](../verification/chromatin/check_29i09_replay.R) in mariner_env.


The [paired-flank analysis](../29_sides/README.md) requires complete support across all six segments from 1 to 50 kb. It uses this regional grid, adds the sixth H3K36me2 pair directly and repeats normal development, early and adult comparisons within each summit.
