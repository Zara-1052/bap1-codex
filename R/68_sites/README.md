# 68ns · Which CpGs support the comparison between mice?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/68_sites/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The laboratory experiment measured both strands together. The two reference cerebella have four [nanopore libraries](../68_nanopore/README.md) in which we can distinguish the two strands. We first ask where we would have been able to measure both. Restricting the laboratory data to those sites is a separate analysis of how the comparison changes with coverage.

1. [68ns01](section_68ns01_count_links.R) joins the [53g labels](../53_sequence/section_53g_populations.R) and [01 counts](../01_measurements/README.md) to [68b maps](../68_nanopore/section_68b_reciprocal_contexts.R) and the [68d strand counts](../68_nanopore/section_68d_bed_counts.R). Check the [held-out pools](tables/held.tsv), indexed from zero in that table. A screen of 11 uses the first control pair at each age to classify regions. The second pair and the corresponding mutants supply the response. Screen 00 has no age selection and retains all four pools per group.
2. [68ns02](section_68ns02_common_observations.R) follows [every screen](tables/coverage.tsv) from its laboratory windows through assembly transfer, repeat masking, observed depth and the two-CpG minimum. Of 11,838,557 possible sites, 7,372,145 have at least five valid calls on both strands in every technical library. Another 95,782 are the only qualifying site in a window. This leaves 7,276,363 sites in 1,154,295 windows. The [compact age panel · EC2 preview](../index.html#file/68_sites/tables/age_sites.rds) contains the 785,495 distinct positions in at least one normal gain or loss group. The [32 totals](tables/age_support.tsv) overlap.
3. [68ns03](section_68ns03_strand_examples.R) selects up to six illustrations per group, chromosome and preference class, by position in the eligible list. [Draws](tables/example_draws.tsv) use the same NumPy generator as the public study. The [7,200 rows · plain TSV](../reading/tables/68_sites/tables/example_counts.tsv) include the matching mm39 base, every failure category and the preferred strand. The 900 draws represent 898 distinct CpGs. These examples never enter the fits.

The first draw is the C at 107,496,686 on chr5 in mm10. C coordinates here start at zero. Both scores favor the minus side. Look at the valid calls separately before summing technical replicates.

```r
source("68_sites/linked_counts.R")
d <- tail_sites()
j <- which(d$chrom==5 & d$pos==107496686)
d$masks[j,]
d$raw[j,,,]
y <- mouse_counts(d$raw[j,,,,drop=FALSE])
valid <- y[1,,,"H"]+y[1,,,"M"]+y[1,,,"C"]
100 * (y[1,,,"H"]+y[1,,,"M"]) / valid
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/49_68_sites_README.log)

## Which windows sit on a boundary?

[68ns04](section_68ns04_boundary_arithmetic.R) is an optional precision check. [The 151 candidates](tables/boundary_arithmetic.tsv) include every screen close enough to a 5 or 20 percentage point cutoff to be sensitive to stored precision. Recomputing the original controls directly from counts changes 13 assignments in the historical arithmetic. A sequential sum also changes 13, but exchanges the stable-screen examples at **chr1 183,522,500** and **chr11 22,918,000**. The [original labels](../53_sequence/tables/populations.tsv) use the saved single-precision pool means throughout. Neither recalculation changes the assignments used by this chapter.

## Running and checking the chapter

From `research/R`, execute 01 and 02 in order with the plain commands in their headers. Use EC2 for the full sets and allow about 1 GiB for these outputs. The saved example TSV and the RDS panel work offline on the Mac. For 03 and 04 the [pinned NumPy installation](../documentation/execution.md) reproduces sampling and the earlier reduction order. [Array and export comparisons](../verification/external/README.md#same-site-coverage-in-the-nanopore-study) give evidence on all sites and examples. Continue to the [amount and share calculation](../68_amount/README.md). For the independent check with other DNA assays, see [56](../56_direction/README.md).
