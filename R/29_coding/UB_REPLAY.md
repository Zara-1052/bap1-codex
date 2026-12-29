# Separate check of the H2AK119ub extension

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/29_coding/UB_REPLAY.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [driver](../../investigations/polycomb/code/rebuild.sh) includes an optional H2AK119ub stage outside the [recorded final commands](../../investigations/polycomb/results/records/final_commands.tsv). The estimates here show what the code produces on the retained inputs. They were not part of that release. Use [29c09–13](README.md) with `BAP1_POLYCOMB_MARKS=ub` for the count and gene-body steps. Include [29a6](../29_polycomb/section_29a6_count_identity.R), [29r02](../29_raw/section_29r02_relative_fragment_counts.R), [29gt12](../29_gene_timing/section_29gt12_template_readouts.R), [29c19](section_29c19_population_changes.R) and [29c29](section_29c29_whole_gene_groups.R) for the comparisons.

The independent [Python replay](../verification/chromatin/replay_29ub.py) creates a new destination and reruns the selected original modules inside the private workspace. The [R model replay](../verification/chromatin/replay_29ub_models.R) uses the original two gene rosters with fresh counts and saves the unrounded estimates before the archived text conversion. To repeat these checks from `research/R`, use a new `BAP1_UB_REPLAY` path below an existing private `TMPDIR`. The commands here assume mariner_env Rscript and astra Python on EC2.

```bash
export BAP1_UB_REPLAY="$TMPDIR/ub_check_new"
export MARINER=/data2/codex/work/environments/mariner_env
astra=/data2/codex/work/environments/astra/bin/python
BAP1_UB_STAGE=fragments "$astra" verification/chromatin/replay_29ub.py
BAP1_UB_STAGE=genes "$astra" verification/chromatin/replay_29ub.py
BAP1_UB_STAGE=coding "$astra" verification/chromatin/replay_29ub.py
BAP1_UB_STAGE=sides "$astra" verification/chromatin/replay_29ub.py
BAP1_UB_STAGE=blocks "$astra" verification/chromatin/replay_29ub.py
Rscript verification/chromatin/replay_29ub_models.R
BAP1_UB_STAGE=summaries "$astra" verification/chromatin/replay_29ub.py
Rscript verification/chromatin/check_29ub.R
Rscript verification/chromatin/check_29c29.R
```

[Fragments](../logs/chromatin/replay_29ub.fragments.1.log), [gene interiors](../logs/chromatin/replay_29ub.genes.1.log), [whole genes](../logs/chromatin/replay_29ub.coding.1.log), [flanks](../logs/chromatin/replay_29ub.sides.1.log) and [blocks](../logs/chromatin/replay_29ub.blocks.1.log) start at the 12 retained template archives. The [count comparison](../logs/chromatin/check_29ub.1.log) recovers 30,804,900 site counts, 326,680 gene-region rows, 6,309 positional rows, 4,437 paired summit rows and 42,446 block rows exactly. [The 612 raw estimates · plain TSV](../reading/tables/29_raw/tables/extension/fragment_effects_ub.tsv) also agree. FASTQ-to-fragment regeneration is outside these checks.

The [edgeR fit](../logs/chromatin/replay_29ub.models.1.log) and [group summaries](../logs/chromatin/replay_29ub.summaries.1.log) let [the seven-model comparison](../logs/chromatin/check_29c29.1.log) check 124,870 unrounded fitted rows, 84 offset values and every diagnostic exactly. The primary relative gene-body fit reports 2,658 gains and 9,198 losses among 17,834 fitted genes out of 17,936. These are counts relative to autosomal fragment depth, so the abundance of a mark per nucleus remains undetermined. [Normalization alternatives](tables/extension/coding_ub_overview.tsv)

