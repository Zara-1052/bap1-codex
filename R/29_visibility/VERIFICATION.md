# Testing which H3K27me3 reads are visible

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_visibility/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Read the science](README.md) · [Source map](../verification/chromatin/coverage.tsv) · [Software](../documentation/execution.md)

Each numbered script ran from the R project root using the printed command. Sections 10, 12, 13, 16, 17 and 23 used `BAP1_WORKERS=4`. Most result comparisons can run on the corresponding saved tables. The source replays need the original EC2 inputs. Use fresh destinations in private scratch, the mariner R interpreter and the astra Python interpreter.

```bash
export TMPDIR=/data2/bap1-r/work/chromatin
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export BAP1_MASK_REPLAY="$(mktemp -d "$TMPDIR/mapped.XXXXXXXX")/capture"
export BAP1_K36_REPLAY="$(mktemp -d "$TMPDIR/metrics.XXXXXXXX")/capture"
export PATH="/data2/codex/work/environments/mariner_env/bin:$PATH"
python_bin=/data2/codex/work/environments/astra/bin/python
"$python_bin" verification/chromatin/replay_29v12.py
"$python_bin" verification/chromatin/replay_29v16.py
Rscript verification/chromatin/check_29v02_05.R
Rscript verification/chromatin/check_29v02c.R
Rscript verification/chromatin/check_29v06_07.R
Rscript verification/chromatin/check_29v08_09.R
Rscript verification/chromatin/check_29v10_11.R
Rscript verification/chromatin/check_29v12_13.R
Rscript verification/chromatin/check_29v14_15.R
Rscript verification/chromatin/check_29v16_17.R
Rscript verification/chromatin/check_29v18_20.R
Rscript verification/chromatin/check_29v20b.R
Rscript verification/chromatin/check_29v21_23.R
```

## Read and model agreement

- [29v02–05](../verification/chromatin/check_29v02_05.R) compare the original roster fields and digests, all 66 decoded sequences, the adjacent FASTAs and both sets of Bowtie2 components. The original [five short probes](../../investigations/polycomb/logs/reference_mask_probe.txt) omit their command. [Only the start at 4 Mb](../verification/chromatin/29v02_probe_starts.tsv) recovers the five extra-N totals among starts on a 10 kb grid. The [full interval search](section_29v02c_probe_location.R) also checks between those grid points. It uses [27f mask runs](../27_esc/section_27f_fixed_windows.R) and the [04a chromosome lengths](../04_reference/tables/sequence.tsv) and can run from the saved tables on the Mac with data.table and IRanges. See the [candidate calculation](../logs/chromatin/29v02c.1.log). This is a reconstruction. The [independent index and probe checks](../logs/chromatin/check_29v02_05.4.log) compare each whole, split and retained 5,000-pair record. The search used supplied filtered probe mates on the authorized machine. No FASTQ content was copied here. [Bowtie execution](../logs/chromatin/29v04.2.log)
- [29v05](../logs/chromatin/29v05.1.log) recovers the selection intervals and checks all 25,535,078 surviving spot identifiers against their source stratum and recorded post-trim status. Each Parquet links both sets of endpoints. No complete raw archive, selected FASTQ, filtered FASTQ or per-mate SAM remained. Verification of the full selection therefore begins with the actual retained output and its receipts. [The optional local extraction](../logs/chromatin/29v04b.1.log) checked availability only. Three P12 profiles had never been completed, so mask_shares.py and the separate sixteen-profile k36_side_visibility.py plan cannot supply a two-collection comparison. The twelve-profile branch was executed and checked. The [shared SRA sampler](../27_esc/circular_spots.R) also passed the [27d regression](../logs/chromatin/27d.mask_hash.1.log).
- [29v06–07](../verification/chromatin/check_29v06_07.R) independently compare all 6,993 qualifying probe placements with actual bases, then both adult mapping modes. The original NumPy archive sorted keys while 29w03 keeps first occurrence. The [earlier direct row comparison](../logs/chromatin/check_29v06_07.1.log) identified that ordering difference. The [four-field bijection · EC2 preview](../index.html#file/verification/chromatin/29v07_unit_index.tsv.gz) recovers [all 2,430,864 cells exactly](../logs/chromatin/check_29v06_07.2.log), in addition to the [first pilot and all states](../verification/chromatin/29v07_count_cells.tsv).
- [29v08–09](../verification/chromatin/check_29v08_09.R) verified all [33 earlier and revised visibility comparisons and 210 adult contrasts](../logs/chromatin/check_29v08_09.1.log). The archived [first calculation](../../investigations/polycomb/earlier/mask_effects_first.py) left 4,192 excluded summits with zero mass in the held-out comparison. Nine of 3,000 draws failed, starting at zero-based draw 414. The published correction uses all 3,125 ordered five-chromosome draws. Nineteen denominators change but the maximum point shift is 2.78 × 10⁻¹⁶. In [29v10–11](../verification/chromatin/check_29v10_11.R), all [940,672 counts and 80,015 arm assignments](../logs/chromatin/check_29v10_11.4.log) agree. The same joint IDs are carried into the final adult comparison.
- [29v12–13 verification](../verification/chromatin/check_29v12_13.R) uses an [isolated original replay](../verification/chromatin/replay_29v12.py) to compare both the ordered random offset vector and resulting count vector per trial. The [replay](../logs/chromatin/replay_29v12.2.log) used retained positions and counts separately from the R implementation. [All 640 digests of each kind](../logs/chromatin/check_29v12_13.2.log) agree. [29v14–15](../verification/chromatin/check_29v14_15.R) compare each rank matrix after every omission, 1,026 omitted-chromosome estimates, 414 complete correlations, 18 thinning summaries and [all 108 effects](../logs/chromatin/check_29v14_15.2.log). Tied ranks use the original log order and within-gene compensated sum.
- [29v16–17](../verification/chromatin/check_29v16_17.R) checked the assignments before pooling. [The source replay](../verification/chromatin/replay_29v16.py) captured each of [792 model runs](../logs/chromatin/replay_29v16.2.log). Its center covariates start with the retained precomputed panel. Its flank covariates come from raw regional tiles. The R run used 29ms05 and 29s01. [All 1,104,244 selected site and orientation records](../logs/chromatin/check_29v16_17.2.log) and design term names agree. Maximum individual weight difference is 2.10 × 10⁻¹⁵.
- [29v18–20](../verification/chromatin/check_29v18_20.R) compared full and reduced age contrasts, including the [previous K36 age and flank measurements](../logs/chromatin/check_29v18_20.2.log). [29v20b](../verification/chromatin/check_29v20b.R) investigates the [260 sign differences](../verification/chromatin/29v20_roundoff.tsv) on the one unchanged sample. The original used a difference of logs versus the log of a ratio and different summation order around multiplication by 100. R weights fitted with a separate solver can also differ in their final bits. Using independently regenerated historical solver weights and the documented order [recovers all signs](../logs/chromatin/check_29v20b.2.log). [The 400 affected values](../verification/chromatin/29v20_ordered.tsv) have magnitude at most 1.14 × 10⁻¹³ in the historical release. Replacing those numerical residues with exact zero in the R depth calculation changes no direction or interval conclusion. [Refit](../logs/chromatin/29v20b.1.log)
- [29v21–23](../verification/chromatin/check_29v21_23.R) compare the initial sequence probe, nested coverage counts, [135 restriction comparisons, 69,596 matched weights and 76 final event rows](../logs/chromatin/check_29v21_23.1.log). Maximum difference of 1.03 × 10⁻⁹ occurs at the [very uncertain upper limit of 489.25](../verification/chromatin/fields/29v23_events.tsv), with no threshold crossings.

Identity, position, support and counts use exact checks. Continuous tolerances are stated next to each test. Simple proportions permit final-bit division error. Reranking and linear projections use 10⁻¹⁰ absolute after exact rank comparison. Repeated fits and Student intervals use 10⁻⁹ absolute, with a relative term for large effective sizes or exponentiated ratio limits. Numeric field records, the largest affected key and original values are in [fields](../index.html#dir/verification/chromatin/fields).


## Additional endpoint check

[29v24–26](../verification/chromatin/check_29v24_26.R) use [29re08](../29_residue/section_29re08_local_and_distant_marks.R) gene labels and [29r11–14](../29_raw/README.md) counts and models. Run the application sections after those inputs and 29v12. The paired fragment recount needs EC2, the other two use transferred counts. From the project root run `Rscript verification/chromatin/check_29v24_26.R` and then `Rscript verification/chromatin/check_29_report.R`.

[The first comparison](../logs/chromatin/check_29v24_26.1.log) recovers all 387,480 integer cells and 240 library scores. Across the distinct edgeR parameterizations the largest effect discrepancy is 3.35 × 10⁻⁹. All 17,942 probability and direction records were checked with no crossing of the 0.05 adjusted threshold. The 9,132 candidate windows yield 8,971 count-eligible windows and 4,670 tests among the 4,752 primary summits. [The connected report recount](../logs/chromatin/check_29_report.connected.1.log) uses all three regenerated inputs, separately from the earlier supplied-input check.

## Additional flank design, 29v20c–d

The historical standalone program has no original 16-library matrix or result. [29v20c](section_29v20c_proposed_flank_depth.R) uses [29ps16](../29_position/section_29ps16_remapped_counts.R) to tie 26,622 intervals to retained paired alignments. [29v20d](section_29v20d_flank_cohorts.R) uses [29v17](section_29v17_rank_flanks.R) and the available balanced set. [29ps18](../29_position/section_29ps18_expected_share.R) independently supplies 27 checks of observed share. The source program expected this check on all 16. The [recorded stopping point](../../investigations/polycomb/logs/closeout_limits.tsv) allowed only 13.

From `research/R` with the same offline environments as 29v12, run

```sh
BAP1_WORKERS=4 Rscript 29_visibility/section_29v20c_proposed_flank_depth.R
Rscript 29_visibility/section_29v20d_flank_cohorts.R
/data2/codex/work/environments/astra/bin/python verification/chromatin/replay_29v20cd.py
Rscript verification/chromatin/check_29v20cd.R
```

[Draws](../logs/chromatin/29v20c.2.log) · [Balanced contrasts](../logs/chromatin/29v20d.1.log) · [Replay source](../verification/chromatin/replay_29v20cd.py) · [Replay log](../logs/chromatin/replay_29v20cd.2.log) · [Checks](../verification/chromatin/check_29v20cd.R) · [Results](../logs/chromatin/check_29v20cd.1.log). The [first R run](../logs/chromatin/29v20c.1.log) encountered integer overflow only in the expected-sum diagnostic. [Earlier counts](historical/flank_depth_integer/trial_counts.tsv) remain available. The rerun promotes the numerator to double before multiplication, then checks every expected sum. The [first isolated replay](../logs/chromatin/replay_29v20cd.1.log) stopped at a local name collision after reproducing the old shape rejection.

The isolated replay retains original draw code and both shape tests. It supplies 13 actual mappings, checks that the available minimum depth is unchanged on restricting to 12 balanced profiles and uses the second helper for estimates. All 520 pairs of draw and count hashes and 12,778,560 overlapping 29v12 counts matched. The largest absolute error was 8.60 × 10⁻¹² among 648 model rows and 8.30 × 10⁻¹² among 33,372 individual scores, with no sign disagreements. This uses the same 10⁻⁹ absolute solver tolerance and 10⁻¹⁰ relative model tolerance as 29v20. Of these, 594 model rows also match the reported reduced analysis and 54 are new diagnostics. No full-panel estimate was made.

The [independent FASTA check](../verification/chromatin/check_29v02c.R) enumerates all 654,033,515 legal 6 Mb start positions across the five chromosomes. Using the complete recorded counts leaves 569 possible starts on chr1, 208 on chr2, 932 on chr9, 48 on chr13 and 1,449 on chr19. See [each candidate and its extra and background N counts](../verification/chromatin/history/check_probe/candidates.tsv). The [single shared start](../logs/chromatin/check_29v02c.1.log) assumes that one common position was probed. The exact original command remains unknown. This does not affect any full-chromosome comparison.
