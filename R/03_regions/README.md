# 03 · Where do DNA and chromatin measurements meet?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/03_regions/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[03a](section_03a_genes_and_peaks.R) starts with GENCODE vM25 and the supplied assay annotation. Use the [crosswalk · EC2 preview](../index.html#file/03_regions/tables/annotation_crosswalk.tsv.gz) before selecting a symbol. A versioned gene ID identifies one span. A symbol can point to more than one. The gene start becomes zero-based by subtracting one. The excluded right endpoint equals the GTF end. For a minus-strand gene the TSS is one base to its left. The assay gene BED lost this terminal base. Chapter [07](../07_regional_counts/README.md) quantifies the consequence.

The [adult H2AK119ub table · EC2 preview](../index.html#file/03_regions/tables/ub.tsv.gz) preserves every autosomal source row. A full peak can be measured even if no unique summit fits inside it. A valid core is the 401 bp interval from 200 bases before the center through 200 bases after it. The 1,001 and 4,001 bp intervals are nested. Core overlaps and distances to TSS refer to valid centers. Whole-feature flags use the entire peak. We use “other” for a peak below the H2AK119ub FDR cutoff. A small effect can still be present in this set.

[03b](section_03b_measure_intervals.R) averages a common set of CpGs within a region, giving each position equal weight. Chromatin intensities are instead weighted by the number of covered bases. Each [panel](tables/panel_summary.tsv) has a separate row key. Overlapping windows can reuse the same positions. Only the [1 kb tiles](tables/tile_summary.tsv) count every genomic position once.

```r
source("shared/measurements.R")
a <- read_panel("ub", "core")
b <- read_panel("ub", "local")
i <- which(a$source_row == 1)
j <- match(a$row[i], b$row)
a[i, c("chrom", "start", "end", "center", "nref", "ncg", "direction")]
b[j, c("chrom", "start", "end", "center", "nref", "ncg", "direction")]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/04_03_regions_README.log)

Use the [saved region matrices](../index.html#dir/03_regions/panels) and [tiles](../index.html#dir/03_regions/tiles) on a laptop. Regeneration of 03a needs the [source files](tables/region_sources.tsv) on EC2. Run 03b after 03a, [01b](../01_measurements/section_01b_common_cpg.R) and [02b](../02_chromatin_signals/section_02b_signal_grid.R). [Numerical checks](../verification/core/matrices.tsv) compare all 732,199,094 DNA and signal entries. Peak Fold and FDR inputs have a [decimal parsing difference](../verification/core/region_precision.tsv). Replaying the historical parser recovers its values. The full-precision branch changes no sign, rank or 5% FDR decision. [Original methods](../../code/core/README.md)
