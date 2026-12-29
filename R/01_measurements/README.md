# 01 · What did the DNA assays measure?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/01_measurements/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

A library is the measured biological unit. In each of the P12 and adult groups there are four control and four mutant libraries. Each pools tissue from three mice. Two libraries per genotype are male, two female. In adults we can compare pools of the same sex and batch. P12 suffixes distinguish pools and provide no evidence of physical pairing. These bulk preparations are enriched for granule nuclei. Changing cellular composition is one possible contributor to any bulk difference.

## Start with a single cytosine

Run the following in the R project root using the saved outputs. `pos` is the zero-based coordinate of the forward C. The two fraction files from each pool describe different calls made by the same assay.

```r
x <- readRDS("01_measurements/sites/chr19.rds")
i <- which(x$common)[1]
x$pos[i]
x$milli[i, , ] / 1000
a <- readRDS("01_measurements/counts/adult/chr19.rds")
pool <- a[i, , ]
n <- pool[, "num_modC"] + pool[, "num_C"]
cbind(m = pool[, "num_mC"]/n, h = pool[, "num_hmC"]/n,
      total = pool[, "num_modC"]/n,
      unknown = (pool[, "num_modC"] - pool[, "num_mC"] - pool[, "num_hmC"])/n)
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/03_01_measurements_README.log)

**Total modification** includes modified calls that could not be typed. **5hmCG share** is the fraction of typed modified calls that are hydroxymethylated. Its denominator is 5mCG plus 5hmCG. When there are no typed calls, share is undefined. A measured zero and an unmeasured cytosine have different meanings. Each regional calculation states whether it pools counts or averages individual CpG fractions. Differences of percentages are in percentage points.

## Where the measurements come from

| Section | Inspect | What can change |
| --- | --- | --- |
| [01a · Libraries](section_01a_libraries.R) | [Pool metadata](tables/evoc_samples.tsv) and [source file hashes](tables/cpg_sources.tsv) | Sample assignment, upstream version, and order of columns |
| [01b · Common positions](section_01b_common_cpg.R) | [Chromosome summaries](tables/cg_completeness.tsv) and [site matrices](../index.html#dir/01_measurements/sites) | Which sites were observed for both forms in every pool |
| [01c · Counts](section_01c_counts.R) | [P12 audit](tables/counts_P12_by_chr.tsv), [adult discrepancies · EC2 preview](../index.html#file/01_measurements/tables/fraction_mismatch.tsv.gz), [all counts](../index.html#dir/01_measurements/counts) | Read depth, numerator and exact support |
| [01d · Release check](section_01d_release.R) | [Identity by total cytosine count](tables/source_check.tsv) | Whether the input corresponds to the earlier gene or later peak analysis |
| [01e · WGBS](section_01e_pilot_wgbs.R) | [Excluded records · EC2 preview](../index.html#file/01_measurements/tables/wgbs_off_reference.tsv.gz), [per-chromosome counts](tables/wgbs_qc.tsv) | Assignment from the opposite strand, off-reference calls and depth |
| [01f · Contributors](section_01f_donors.R) | [P12 lineup](tables/P12_evoC.tsv), [adult donors](tables/adult_evoC.tsv), [deep EM crosswalk](tables/deep_EM_evoC.tsv) | Whether measurements share tissue, sex and batch |

The [first comparison](../../logs/count_recovery.md) stopped during writing. The next completed all chromosomes before an output path replaced the metadata variable in the summary code. The [printed counts](../verification/core/history/count_restarts.tsv) agree exactly for all 10 available chromosomes of the interrupted run and all 19 in the next attempt. [01c](section_01c_counts.R) uses separate variables for metadata and files. Its [summary](tables/summaries.tsv) covers all eight adult pools.

The [two release checks](tables/source_check_packed.tsv) agree. The new export recovers the later source for all eight adult pools. In batch 1, counts relative to the older gene analysis differ by +178, −365, −684 and −754 calls in female control, male control, female mutant and male mutant respectively. Batch 2 totals agree. An aggregate discrepancy that small can still matter at one locus. The [original discussion](../../investigations/counts/versions.md) records why the cause was left open.

Of 20,383,623 reference CpGs on autosomes, 18,698,755 have complete original fraction data. Adding the requirement of adult count coverage removes 27. Starting from integer counts alone gives a different set of 18,698,757 across both ages. [05](../05_support/README.md) shows where support fails. Never substitute one common mask for another on the strength of a similar count.

The P12 lineup has 21 calendar intervals of 12 days and three of 11. The label P12 is preserved. See the [lineup](../../investigations/cohorts/lineup.png) and [record checks](tables/records.tsv). The 24 tagged adult contributors are shared with deep EM sequencing. Four male contributors also supplied the pilot WGBS observations. The [K36 comparison](../02_chromatin_signals/README.md) uses the 12 donors from the second adult batch. These are links established from records. They cannot validate tube contents or the proportions actually sequenced.

## Rebuild

On EC2 run 01a → 01b → 01c → 01d. Section 01e needs 01b. Section 01f needs 01a and 01e, the private workbooks, the archived lineup transcription, the lab rename script and the released deep EM library key. No FASTQs are needed for these calculations. The issued tracks and count exports are the earliest inputs checked here. The original Zarr base calling is outside this reconstruction. [Execution settings](../documentation/execution.md) · [Whole-array comparisons](../verification/core/count_arrays.tsv) · [Donor checks](../verification/core/donors.tsv) · [Source methods](../../code/core/README.md)
