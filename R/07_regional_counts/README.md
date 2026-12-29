# 07 · Which CpGs determine a region's value?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/07_regional_counts/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[07a](section_07a_depth_and_position.R) tests [40 possible conventions](tables/P12_chr19_schema.tsv) against 672 P12 gene records. Only one reproduces all the site counts, coverages and both modification differences on chromosome 19. Use the zero-based forward C and an exclusive right boundary. Require a mean of at least ten usable cytosine observations across the eight pools at that age. For a worked example see [Mrpl21](tables/worked_example.tsv). A library below ten can still contribute.

## A missing base

The [original release](../06_reported_regions/README.md) copied the one-based left peak coordinate directly into BED. The assay gene file instead lost the terminal base. [07b](section_07b_boundaries.R) reconstructs the intended intervals and checks the classes against DiffBind. Keep the [duplicate P12 summit](tables/P12_duplicated_summit.tsv) once, retaining the shared label. The [17 adult full peaks](tables/omitted_adult_peaks.tsv) outside the input lists stay outside this correction. Use [BED4 files or header-bearing tables](../index.html#dir/07_regional_counts/bed) for the restored definitions.

[07c](section_07c_recount.R) sums counts, then divides within each library. The historical keys `start` and `end` persist in the RDS files so each result can be traced back. Use `zero_based_start` and `exclusive_end` for new intersections. The [added positions · plain TSV](../reading/tables/07_regional_counts/tables/edge_sites.tsv) contain the exact contribution of each additional CpG. A change in the measured set and a change at a fixed interval have different effects on the statistical family.

| Population | Measured originally | Previously tested intervals gaining a site | Additional measured intervals |
| --- | ---: | ---: | ---: |
| P12 genes | 20,098 | 207 | 0 |
| Adult genes | 20,109 | 234 | 0 |
| P12 summit windows | 31,561 | 379 | 22 |
| Adult full peaks | 40,497 | 14 | 0 |

The [age-specific count ledgers](tables/flow.tsv) retain regions with no coverage. The [adult release check](tables/adult_release_check.tsv) separately compares the new counts to the earlier assay. With boundaries fixed, 60 adult gene records have a different number of sites. The adult peak release matches the newer export. See the [count release evidence](../01_measurements/section_01d_release.R).

**Execution.** 07a uses [01b/c](../01_measurements/README.md) and [06a](../06_reported_regions/section_06a_release_rows.R). 07b requires the EC2 input BEDs and [03a](../03_regions/section_03a_genes_and_peaks.R). 07c uses the resulting [keys](../index.html#dir/07_regional_counts/tables) and site arrays. The NumPy generator supplies the exact historical sampling procedure for [760 direct-sum checks](tables/direct_checks.tsv). The original sampled indices were not saved. Every regional count was also compared, independently of that diagnostic sample. [All count checks](../verification/dna/recount.tsv) · [Independent BED import](../verification/dna/bed.tsv) · [Original correction](../../reviews/final/coordinates/README.md)

## Why the first attempts stopped

[07h](historical/section_07h_endpoint_attempts.R) is a historical check. Input rows 13,321 and 25,417 in the P12 list below cutoff refer to [one chr8 summit](historical/endpoint_attempts/repeated_input.tsv) and two distinct full peaks. Both labels agree. The first run stopped before P12 counting. After the duplicate fix a second attempt still requested the [wrong case](historical/endpoint_attempts/manifest_keys.tsv) for the P12 digest column. The next version completed with a gene symbol in BED field five. None of the 20,593 symbols is a BED score. Use the [07b exports](../index.html#dir/07_regional_counts/bed) to keep the ID and a separate annotation. All four count tables are [byte-identical across this format change](../verification/external/07h_hashes.tsv). See [the isolated attempts](../verification/external/README.md#earlier-coordinate-exports).
