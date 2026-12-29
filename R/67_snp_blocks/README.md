# 67 • Which genomic differences travel with the mutant label?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/67_snp_blocks/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Start with [the dosage image](figures/dosage_heatmap.pdf). Blue windows indicate evidence for one or two non-B6 copies. Many blue runs occur in controls too. The relevant question for a mutant–control contrast is **where carriers are unequally distributed between the two groups**.

Only chr8 passes the genome-wide screens on the retained data. The linked region contains the Math1-Cre insertion, so a local difference in RNA or chromatin could reflect the effects of Bap1, genetic background or Cre. This information complements the [Bap1 retention and direct Cre evidence](../63_chromatin_identity/README.md).

## Follow one observation

1. Locate `H2AK119ubLateCtrl3` and `RNAseqLateCtrl6` in [the library table](tables/libraries.tsv). The two assays have a genetic match and compatible collection metadata. [67h](section_67h_animals.R) links them as [one putative animal](tables/animals.tsv), A19. Treating them as two mice would count some control observations twice.
2. Open the [animal dosage matrix · plain TSV](../reading/tables/67_snp_blocks/tables/animal_dosage.tsv). At chr8 Mb 57 and 61, A19 is the only carrier control. [67i](section_67i_genotype_scan.R) tests **22 of 25 mutants versus 1 of 25 controls** at both positions. It permutes the animal labels once per genome scan. These animals are related, so the permutation calibration is approximate.
3. [67p3](section_67p3_animal_tables.R) uses independently counted allele ratios and a stricter depth floor. At Mb 61 it gives 21 of 25 versus 1 of 24 when ambiguous calls count as noncarriers. At Mb 57 four mutants and five controls lack sufficient coverage. [Both tests and sample choices](regional/k6/chr8_carrier_tables.tsv) preserve the smaller denominators.
4. Read [the three selected runs in each scan](genome/selected_ranges.tsv). The audit found 33 significant windows. The independent review found 28, in chr8 **[33,44), [50,51), [56,72) Mb**. The intervening windows are not all measured. [Lower-frequency variants](regional/gap_tests.tsv) suggest tight linkage from about 47.5 Mb, an exploratory inference made after inspecting the data.

To inspect this example on a laptop, start in `research/R` and use the saved tables.

```r
animal <- read.delim("67_snp_blocks/tables/animal_dosage.tsv.gz")
subset(animal,chrom=="chr8" & mb %in% c(57,61,62,63),select=c(chrom,mb,A19,A51,A52,A53))
choices <- read.delim("67_snp_blocks/regional/k6/animal_choices.tsv")
subset(choices,mb==61 & animal=="A19",select=c(lib,nn,r,call,chosen))
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/43_67_snp_blocks_README.log)

## What does the linked chromosome change?

| Question | Where to continue |
|---|---|
| How do read filters, variant panels, missing sites, fingerprinting and permutations affect the calls? | [From alignments to genotypes](measurements.md) and [the independent check](independent.md) |
| Do the RNA calls depend on the boundary? | [Adult RNA figure](figures/rna_boundary.pdf), [gene assignments](regional/adult_local_genes.tsv) and [downstream consequences](consequences.md) |
| Does ATACmut1 resemble the other mutants? | [Genetic and chromatin comparisons](figures/atac_mut1.pdf) and [the individual measurements](libraries.md) |
| What can the observations at Bap1, RING1B and H3K27me1 establish? | [Library-level checks](libraries.md), [RING1B exceptions](tables/ring_exceptions.tsv) and [the Bap1 interval](tables/bap1_resolution.tsv) |
| What prompted the search for strain blocks? | [The earlier mismatch-rate analysis](redteam/README.md) and its [comparison with the later dosage model](redteam/run_policy.tsv) |

The **adult RNA comparison is boundary-sensitive**. The original [49,69) Mb midpoint test includes 11 differential genes of 84. Applying the later [47.5,69) Mb wording adds three differential genes among eight additional genes. The nominal P value falls from 0.165 to 0.036. Requiring complete containment gives 0.058. The exploratory four-interval Holm sensitivity gives 0.145 for the wider midpoint comparison. See [the estimates](regional/adult_boundary_tests.tsv) before interpreting enrichment or absence of enrichment.

The 62 alignments and many downstream tables survived. **All 13 REL-1505 strain VCFs, the two original site catalogs and their per-library allele counts are absent.** The R reconstruction of primary dosage starts with retained log-likelihood differences. The second genome scan starts with separately retained window sums. These comparisons test the scoring, identity, coverage and inference steps while leaving genome-wide SNP ascertainment unverified. Direct BAM tests cover the original read filters and several smaller questions.

## Running the chapter

The [input and execution guide](measurements.md#execution-order) separates EC2 calculations from analyses that use saved results. Each script starts with a plain command from `research/R`. See the [verification record](../verification/rna/67.md) for independent replays, numerical differences, missing inputs and historical versions. The two historical reports are [the strain audit](../../reviews/opus_audit/snp_blocks/README.md) and [the independent review](../../reviews/opus_audit/snp_blocks/verify/README.md). Their original directories are preserved.
