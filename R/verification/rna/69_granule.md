# Granule development and age-transfer checks

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/rna/69_granule.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Granule chapter](../../69_granule_dna/README.md) · [Independent age review](../../69_age_transfer/README.md) · [Original protocol](../../../investigations/granule_dna/methods.md) · [Recount protocol](../../../reviews/age_transfer/plan.md) · [Numerical criteria](PRECISION.md#granule-strand-and-age-comparisons)

## Which observations were independently regenerated?

The archived material starts at several different stages. Each statement below applies to its own inputs.

* [The catalogue check](check_69gd01.R) starts at the three retained registry responses. The [run and metadata checksums](69gd01.tsv) are identical. The [first launch](../../../logs/granule_dna_catalog.log) read the complete SRA experiment package twice per lane. Its [failed multiplicity guard](69gd01_initial.tsv) was reproduced from all sixteen rows. The first source text is absent. The successful [lane log](../../../logs/granule_dna_lanes.log) records two exact copies per lane. The [first R export](../../index.html#dir/verification/rna/iterations/granule/quoted) used TSV quoting. The [second](../../logs/rna/69gd01.2.log) preserves the original unquoted manifest and decimal point in the cycle count, so the file matches the mapper receipts byte for byte.
* [69gd02](check_69gd02.R) compares all six [range, counter and input tables](69gd02.tsv). Every stored file was hashed, including the full 155 × 19 event streams. The [origin map](69gd02_origins.tsv) identifies eight pilot, 71 forward and 76 late blocks. The initial [late launch](../../../logs/granule_tail_part1.log) stopped on a missing libc symbol. The [two later jobs](../../../logs/granule_finish_status.tsv) exited 143 and zero respectively. Their logs identify eight and 68 verified transfers. The full [forward job](../../../logs/granule_all_part1.log) checked all eighty-four previously produced blocks. These operations affect the schedule only. No concurrent publication or remote data transfer was needed in R.
* The [original parser replay](replay_69gd_probes.py) compiled the final [build script](../../../investigations/granule_dna/build.sh) in an isolated working directory and matched the stored shared object byte for byte. The earlier [build with a repeated macro](../../../logs/granule_build.log) has a different source and product hash. The [second build](../../../logs/granule_build_single.log) supplied every recorded receipt. All [152 event prefixes](69gd03.tsv) match both the recompiled source and the archived blocks. This checks [the fresh R placements](check_69gd03.R) for all 131,072 surviving raw pairs, 50,689 proposed locations, 119 rejected spots and 50,350 retained events. [Raw replay log](../../logs/rna/replay_69gd_probes.1.log) · [R log](../../logs/rna/69gd03.1.log).
* [Orientation and read checks](check_69gd04.R) reproduce both [BS-only and complete probe diagnostics](69gd04.tsv), including the disagreement at SRR38318579 spot 15138. The [streaming check](69gd04b.tsv) also reproduces all 22 files from that lane's probe in four unequal chunks. None of the eight complete normalized SRA files was available. Raw selection, placement losses and original alignment counters beyond the probes remain unverified. Partial blocks cannot establish the integrity of the remote archive. The former 150 bp protocol description is kept separately from the 151-cycle reads.
* [69gd05](check_69gd05.R) starts at the 644,586,899 retained events. It uses newly calculated R [56c targets](../../56_direction/section_56c_common_sites.R) and [62k Methbase positions](../../62_mixture_critique/section_62k_map_dyads.R). The [source replay](replay_69gd_counts.py) reads the independent original arrays. It reproduced the complete NPZ file hashes and both original summary files from fresh, empty destinations. Every [event and ordered membership fingerprint · plain TSV](../../reading/tables/verification/rna/69gd05_choices.tsv) matched across the two archived phases and one newly run sensitivity. The [57 chromosome checks](69gd05.tsv) include 179,395,216 integer cells per phase and 4,077,164 Methbase cells. The complete primary count is 27,481,336 observations after targeting and deduplication. The six-block option in the source had no retained panel. Agreement there is with a new source run only. [Recount log](../../logs/rna/69gd05.1.log) · [Source log](../../logs/rna/replay_69gd_counts.1.log).
* [69gd13–14](check_69gd13_14.R) remap all surviving sparse control FASTQs with the [54f control functions](../../54_tissue/control_placements.R). All thirteen fields of [769,673 calls](69gd13.tsv) and the recorded hits match. Comparison with the unscreened genomic probes covers only 16,384 of two million pairs per lane. Outside them the absence of missed control hits is unknown. [The independent filter replay](replay_69gd_control.py) reads the original Parquet, exposing the selected rows for 240 comparisons and all 16,196 systematic checks. The [120 pooled rows](69gd14.tsv) match exactly. One lane ratio differs by 1.11 × 10⁻¹⁶ percentage point. [Log](../../logs/rna/check_69gd13_14.1.log).

## Estimation and display

* [Worked examples](check_69gd06_09.R) verify the [seven-column design, support decisions, per-screen gaps, score terms and merged results](69gd06_09.tsv). The largest design difference is 2.67 × 10⁻¹⁵. All four sign definitions agree at every target. The [source capture](replay_69gd_models.py) recomputed the comparisons from its own fresh counts, recording row identities, masked inputs, cross-products and omitted estimates. The original archived comparison files agreed byte for byte after decompression. [Source log](../../logs/rna/replay_69gd_models.1.log).
* [The full checker](check_69gd10_11.R) compares all 33 runs. Across the two archived phases there are 23,022 pooled estimates and 64,344 screen estimates. The additional six-block sensitivity gives 8,109 and 22,524 respectively. All 5,492 selections, including 177 failed support tests, match. [Largest errors by calculation](69gd10_11.tsv) were below 2 × 10⁻¹³ point for the archived results. No sign or interval decision changed. [The model check](69gd10_11_models.tsv) compares 2,352,420 cross-product entries and 2,497,560 full and omitted estimates. The largest cross-product error is 2.18 × 10⁻⁸ in sums and 1.17 × 10⁻¹³ per eligible dyad. An [initial check](../../logs/rna/check_69gd10_11.1.log) converted the lone assay label T to logical TRUE in the shortest long-fragment fit export. The [complete check](../../logs/rna/check_69gd10_11.2.log) explicitly reads that column as character.
* [Neighbor checks](check_69gd12.R) compare all masks and the [4,464 estimates and 357,120 deletion cells](69gd12.tsv) across the three phases. The first screen also passed a direct weighted regression on centered data separately for each depth definition. The largest difference was 2.13 × 10⁻¹². No sign or interval decision changed. [Run](../../logs/rna/69gd12.1.log).
* The [shared-site check](check_69gd15_16.R) starts with [the 58c supplied ZIP](../../58_evoc/section_58c_strand_release.R) and independent aggregation of all retained Laas events. The original genomic evoC stores are absent, so their full extraction cannot be rerun. The [source replay](replay_69gd_age.py) reproduced both primary and review TSVs byte for byte. Compare [chromosome order](69gd15.tsv), [all 17,691,705 response cells and 54,000 fitted values](69gd16_models.tsv) and [675 pooled rows](69gd16.tsv). The maximum difference of 4.99 × 10⁻¹¹ or less in the archived table shrank to 8.18 × 10⁻¹⁴ or less in the unrounded version. The first test compared differently capitalized logical strings. [The corrected reader](../../logs/rna/check_69gd15_16.2.log) tests logical values. [Source log](../../logs/rna/replay_69gd_age.1.log).
* [69gd17](check_69gd17.R) verifies [495 audit rows and three display tables](69gd17.tsv). The source writes eleven significant digits. The maximum difference from those values is 4.97 × 10⁻¹⁰. The original and new PDF and the new PNG were inspected for labels, scales, orientation and grouping. The SVG check covers treatment names, numbers and technical labels. The [first render](iterations/granule/legend/development.pdf) had a text glyph in the legend. [Final render](../../logs/rna/69gd17.2.log).

## Independent audit

[69at01–06](check_69at01_06.R) verifies [all eight lanes, all screening decisions, workbook design, original pool gaps, orientation probes and literal chromosome 18 counts](69at01_06.tsv). The [separate channel check](69at04.tsv) includes all 4,228,400 external raw gaps and 1,057,100 minimum depths. Of 211,420 randomly sampled targets in 56a, 157,214 occur on the full Laas target grid, 4,426 through the background draw alone. There are [1,255–1,331 background-only sites](../../69_age_transfer/tables/coverage.tsv) on the main common gain support.

[69at07–08](check_69at07_08.R) checks [64 screen models](69at07_models.tsv), all 8,607,716 input cells, 57,600 full and omitted estimates and [720 summary rows](69at07.tsv). All 405 shared estimates agree with the R primary path within 5.33 × 10⁻¹⁵. [The sensitivity test](69at08.tsv) reproduced the six printed numbers exactly from the 12-digit export. Using the full precision changed a threshold by at most 7.29 × 10⁻¹³. The [two bias models](../../69_age_transfer/section_69at08_oxidation_sensitivity.R) quantify hypothetical distortions. The evidence does not establish any such bias.

[Direct text extraction](check_69at09.R) locates [275 results](69at09.tsv) in the [prefix](../../../investigations/granule_dna/README.md), [full account](../../../investigations/granule_dna/complete.md) and [audit](../../../reviews/age_transfer/README.md). All 62 audit numbers match. There are [five last-place discrepancies](69at09_rounding.tsv) in the two primary reports. Direct rounding produces [the corrected limits and estimate](69at10.tsv) without changing direction or uncertainty classifications. No original plotted quantity depends on these transcriptions. [Last-place check](check_69at10.R) · [Example log](../../logs/rna/69at10.1.log).

## Repeating checks

The section headers give the scientific commands, with [software paths](README.md#software) and logs under [logs/rna](../../index.html#dir/logs/rna). The supplied checks run directly against saved verification captures. Use the following block from `research/R` only to make independent new captures. The five source programs stop if a destination already exists. Choose empty destinations. Replays of the compiled parser require the original GCC and memory for the reference. No replay supplies any input to a scientific section.

~~~bash
export PATH=/data2/codex/work/environments/mariner_env/bin:"$PATH"
export TMPDIR=/data2/bap1-r/work/rna/granule
mkdir -p "$TMPDIR"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=/data2/codex/work/environments/astra/bin/python
base=verification/rna/iterations/granule_fresh
export GRANULE_REPLAY=$base/probes GRANULE_COUNTS_REPLAY=$base/aggregation
export GRANULE_MODELS_REPLAY=$base/models GRANULE_SHARED_REPLAY=$base/shared
export GRANULE_CONTROLS_REPLAY=$base/lambda
"$py" -B verification/rna/replay_69gd_probes.py
"$py" -B verification/rna/replay_69gd_counts.py
"$py" -B verification/rna/replay_69gd_models.py
"$py" -B verification/rna/replay_69gd_control.py
"$py" -B verification/rna/replay_69gd_age.py
~~~

The R comparisons take their default paths from the returned project unless a new capture directory was selected above. For a fresh 69gd04b scientific run set `BAP1_GRANULE_RECOVERY` to a new directory first and retain the same value for its check.

~~~bash
Rscript verification/rna/check_69gd01.R
Rscript verification/rna/check_69gd02.R
Rscript verification/rna/check_69gd03.R
Rscript verification/rna/check_69gd04.R
Rscript verification/rna/check_69gd05.R
Rscript verification/rna/check_69gd06_09.R
Rscript verification/rna/check_69gd10_11.R
Rscript verification/rna/check_69gd12.R
Rscript verification/rna/check_69gd13_14.R
Rscript verification/rna/check_69gd15_16.R
Rscript verification/rna/check_69gd17.R
Rscript verification/rna/check_69at01_06.R
Rscript verification/rna/check_69at07_08.R
Rscript verification/rna/check_69at09.R
Rscript verification/rna/check_69at10.R
~~~

[Both reading examples](check_69_examples.R) ran from the returned chapter guides ([output](../../logs/rna/check_69_examples.1.log)). The [additional full pass](../../logs/rna/check_69gd10_11.3.log) and related checks after exposing alternate replay paths yielded identical verification tables to the [first saved passes](../../index.html#dir/verification/rna/iterations/granule/check_original).
