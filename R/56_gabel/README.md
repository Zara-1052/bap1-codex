# 56ga · Which observations in the Gabel release belong to one strand?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/56_gabel/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The [cortical deletion](../56_cortex/README.md) motivated a check in whole cerebellum. These releases use mm9. Four sparse cerebellar libraries at 10–11 weeks compare two floxed controls with two Nestin-Cre Dnmt3a deletions. A second, younger series provides a normal cerebellum and a normal cortex pooled across contributors. Only the pooled cerebellum enters the primary cerebellar analysis.

[01](section_56ga01_release.R) links the source tables in [GSE67292 and GSE60062](tables/gabel_inputs.tsv) to the [workbook rows](tables/workbook_rates.tsv). Its summary sheet [lists GSE60077](tables/dataset_summary.tsv) for both groups. The supplied series records establish the actual files and genotypes. In particular the older control titles say WT, while their genotype fields specify floxed animals. Read [the source notes](../../investigations/cerebellar_dnmt/methods.md) before inferring animal or pooling information from the template text.

[02](section_56ga02_reciprocal_profiles.R) checks each C/G entry against mm9. Subtract one from the reported C and two from the reported G to find the zero-based forward C of its dyad. Require an identical eight-base context under the [46d reciprocal lift](../46_ring_dna/section_46d_reciprocal_dyads.R) and [53f](../53_sequence/README.md). Reverse the strand label on an inversion. The displayed source fractions use all original rows, including sex chromosomes. [The autosomal count table](tables/gabel_support.tsv) distinguishes mapped positions with one measured side from positions with both sides.

The older controls have whole-source CG fractions of 70.145% and 68.986%. The deletion libraries have 62.568% and 63.158%. [These ratios](tables/placement_checks.tsv) count calls rather than equal-weighted dyads. A younger normal source can have four rows at one coordinate. At one-based chr10 C 3,000,924 the first two such rows have zero of two and one of one protected calls. Pooling makes one of three. Individual mouse identities are unavailable.

**Optional history.** [03](section_56ga03_earlier_stops.R) shows the [first repeat in each file](historical/repeats.tsv) and the [flag vector originally mistaken for a dimension](historical/registry_dimensions.tsv). The two failures stopped before creating the younger series. The four older libraries retained their numbers.

Run 01 then 02 from `research/R` with readxl and the archived EC2 inputs. Use the study registry for the six locations, bytes and checksums. A later change to the map starts at 02 and propagates into every analysis using those mapped counts. [Counts and hashes](tables/gabel_files.tsv) · [Verification and original errors](../verification/external/README.md#gabel-releases)
