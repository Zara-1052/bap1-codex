# Real-data checks for 29pr

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_protocol/VERIFICATION.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Reading guide](README.md) · [Original execution history](../../investigations/polycomb/reproduction.md) · [Original final audit text](../../investigations/polycomb/logs/closed_jobs.txt)

## Inputs and order

Use `mariner_env` and the shared [offline environment settings](../documentation/execution.md) from `research/R`. `BAP1_WORK` defaults to `/data2/codex/work`, `BAP1_REPOS` to `/data2/codex/repos` and `BAP1_BINS` names the regenerated 02b HDF5 directory. Set `TMPDIR` to a private directory on the same volume as the comparisons. No stage below invokes the original workflow or a remote service.

The first inventory needs EC2 and GNU stat. The syntax check needs Bash, the original astra Python and a private temporary directory. Most history and version comparisons can then run against saved R tables and the corresponding transferred research folder, with `data.table`, `digest` and `jsonlite`. The older audit's absolute paths are data. The numerical comparisons against the original programs require retained EC2 products and the astra software versions used in the corresponding chapters.

Run 29pr02 after 29pr01, 29pr03 after 29pr02 and 29pr05 after 29pr03–04. 29pr04c requires 29pr04b. 29pr06–07 also use 29pr02, and 29pr07 uses 29pr04. 29pr09b needs 29pr01–03 and 29pr09. Other chapter inputs are named at each point of use.

```bash
Rscript 29_protocol/section_29pr01_study_inputs.R
Rscript 29_protocol/section_29pr02_execution_records.R
Rscript 29_protocol/section_29pr03_source_versions.R
Rscript 29_protocol/section_29pr04_recorded_plans.R
Rscript 29_protocol/section_29pr04b_driver_changes.R
Rscript 29_protocol/section_29pr04c_sample_boundaries.R
Rscript 29_protocol/section_29pr05_step_evidence.R
Rscript 29_protocol/section_29pr06_nested_stages.R
Rscript 29_protocol/section_29pr06b_completed_inputs.R
Rscript 29_protocol/section_29pr07_checkpoints.R
Rscript 29_protocol/section_29pr08_source_links.R
Rscript 29_protocol/section_29pr08b_program_receipts.R
Rscript 29_protocol/section_29pr09_early_replay_sets.R
Rscript 29_protocol/section_29pr09b_versioned_outputs.R
```

[01](../logs/chromatin/29pr01.1.log) · [02](../logs/chromatin/29pr02.2.log) · [03](../logs/chromatin/29pr03.2.log) · [04](../logs/chromatin/29pr04.1.log) · [04b](../logs/chromatin/29pr04b.1.log) · [04c](../logs/chromatin/29pr04c.1.log) · [05](../logs/chromatin/29pr05.1.log) · [06](../logs/chromatin/29pr06.1.log) · [06b](../logs/chromatin/29pr06b.2.log) · [07](../logs/chromatin/29pr07.1.log) · [08](../logs/chromatin/29pr08.1.log) · [08b](../logs/chromatin/29pr08b.1.log) · [09](../logs/chromatin/29pr09.1.log) · [09b](../logs/chromatin/29pr09b.2.log)

## Verification commands

The isolated print-only shell copies use the historical arguments as strings. The acquisition and execution branches, environment initialization and CPU query are disabled. The independent early numerical checks copy inputs into private storage first, then stage a separate working directory for each requested program, omitting all its expected outputs. Supplied tables are read-only private copies, never links to original research results. Use fresh comparison names on a rerun. The two replays together took about 2.4 GiB in scratch. Their evidence tables remain inside this project.

```bash
Rscript verification/chromatin/check_29pr01_03.R
Rscript verification/chromatin/replay_29pr_plans.R
Rscript verification/chromatin/check_29pr04_05.R
Rscript verification/chromatin/check_29pr06_08.R
export BAP1_CURRENT_COMPARISON="current_$(date -u +%Y%m%d%H%M%S)"
export BAP1_ORIGINAL_COMPARISON="earlier_$(date -u +%Y%m%d%H%M%S)"
BAP1_WORKERS=3 BAP1_EARLY_CHECK="$BAP1_CURRENT_COMPARISON" Rscript verification/chromatin/replay_29pr.R
BAP1_WORKERS=3 BAP1_EARLY_CHECK="$BAP1_ORIGINAL_COMPARISON" Rscript verification/chromatin/replay_29pr_original.R
Rscript verification/chromatin/check_29pr09.R
Rscript verification/chromatin/check_29pr10.R
```

With the two comparison variables unset, the 09 checker reads the saved `pass1` and `archived2` evidence. The 10 check uses the current source and role tables only for navigation. Multiple roles for a source are kept separate in its detailed output.

## Outcomes and exceptions

| Comparison | Evidence and boundary |
|---|---|
| [Original inventory and code](../verification/chromatin/check_29pr01_03.R) | [2,385 study and 1,297 retained files](../logs/chromatin/check_29pr01_03.1.log) match path, component, byte count and SHA-256. [One additional desktop file](../verification/chromatin/fields/29pr01_extra_file.tsv) is recorded separately. The pre-Zic input inventory also matches. Earlier documents remain known by digest where superseded. |
| [Original command and source registers](../../investigations/polycomb/results/records) | All 1,167 invocation rows, 1,165 entry rows, 458 program-version and exit combinations and four shared program hashes match. [The initial reader](../logs/chromatin/29pr03.1.log) conflated two consecutive FASTQ hashes with source headers. [They are now separate](tables/adjacent_hashes.tsv). The revised search checks the independent inventory of the entire research folder for the 13 direct revisions still missing. |
| [Printed plans](../verification/chromatin/replay_29pr_plans.R) | [7,760 actions across 17 editions](../logs/chromatin/replay_29pr_plans.1.log) and 2,230 extra ESC calls were expanded only. Of five transcripts, four exactly match a surviving driver, including the final version. The earlier closeout transcript has 427 steps. Compared with the nearest 429-step copy, 409 match and 16 are renumbered. Two original direct DiffBind calls became wrapper calls and two steps were added. See [differences](../verification/chromatin/driver_history/closeout_steps.tsv). No exact driver is asserted for this transcript. |
| [Requested versus observed](../verification/chromatin/check_29pr04_05.R) | [All 2,054 transcript rows and five derived fields for every final action](../logs/chromatin/check_29pr04_05.1.log) match. The original manual notes in [final_commands.tsv](../../investigations/polycomb/results/records/final_commands.tsv) are explanatory prose. Eighty-eight ESC stop conditions and both the original and revised joint guards were tested. |
| [Grouped calls and completion](../verification/chromatin/check_29pr06_08.R) | [Ten wrapper traces](../logs/chromatin/check_29pr06_08.1.log), 65 sample and series keys, 503 checkpoint attempts, ten H3K27ac accessions and all twelve pilot concurrency settings were checked. Missing exit records remain missing. The two first-profile preparation calls never printed `finished`. The downstream sample check verifies their product only. |
| [Documentation and syntax](../index.html#dir/29_protocol/tables/documents) | The first path-only count was 3,151. The second matched all 3,190 link records including 114 headings. All 365 present Python, R and shell scripts parse. [Directory setup](tables/documents/directory_test.tsv) failed under the older assumption and passed with the corrected initializer. No output was downloaded. |
| [Current program replay](../verification/chromatin/replay_29pr.R) | [All 48 outputs](../logs/chromatin/replay_29pr.1.log) reproduced. The [source hash register](../verification/chromatin/early_protocol/pass1/source_hashes.tsv) distinguishes the unchanged entry programs from four modified import locations or directory checks. The historical fallback of 10⁻⁹ absolute plus 10⁻⁷ relative tolerance was unnecessary. |
| [Earlier version replay](../verification/chromatin/replay_29pr_original.R) | The [first comparison](../logs/chromatin/replay_29pr_original.1.log) found four differing ridge files against the later release. [All seven historical programs](../logs/chromatin/replay_29pr_original.2.log) then matched every file against the appropriate release. Every listed source in these seven launch snapshots was copied without edits and rehashed. The [earlier source-support table](../verification/chromatin/early_protocol/archived2/source_support.tsv) preserves the two unavailable calls as well. |
| [Numerical comparison](../verification/chromatin/check_29pr09.R) | [All 410 shared ridge rows](../logs/chromatin/check_29pr09.1.log) match exactly. [The independent R results](../29_polycomb/tables/prediction/historical_changes.tsv) recover the ten retired records within 6.67 × 10⁻¹⁶ against 29d4's 2 × 10⁻¹¹ limit. An [initial R indexing error](../logs/chromatin/29pr09b.1.log) was corrected before verification. The exercise does not establish independent biological replication. |
| [Navigation](../verification/chromatin/check_29pr10.R) | [Program map](../verification/chromatin/driver_history/programs.tsv) · [Check log](../logs/chromatin/check_29pr10.2.log). A source match can point to several candidate sections. Arguments and study-specific limits still matter. |
