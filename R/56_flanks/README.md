# 56fl · Is the DNMT3A association carried by individual bases?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/56_flanks/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

A large score difference between the two sides of a CpG can reflect a few particular bases. The [independent review](../../reviews/strand_audit/README.md) raised this alternative after the [pilot](../56_pilot/README.md). [The prediction record](../../investigations/direction/predictions.md) shows what was known before the full comparisons.

Start with [56g](../56_direction/section_56g_flank_partition.R). It fits the two directional DNMT3B and TET scores, the DNMT1 score and nine base indicators to the DNMT3A score over all 4,096 possible words. The two new components are the contribution of the nine indicators and the remaining residual. Both are left in units of the original oriented DNMT3A score SD. The effects of these components come from two columns of the same regression. Their slopes do not have to add to the original slope.

## From a strand measurement to a coefficient

[01](section_56fl01_site_weights.R) reads [56h](../56_direction/section_56h_assemble_assays.R). At chr1, position 3,400,005 (zero-based), the first young WGBS mouse has 60% modified forward and 50% reverse. Draw one call independently from each side. The forward-only probability is 0.6 × 0.5 = 0.3, reverse-only is 0.4 × 0.5 = 0.2. The marginal difference is 10 points. Of discordant draws, the expected forward fraction is 0.3 / (0.3 + 0.2) = 60%. These weights cannot identify whether the calls came from the same duplex.

[02](section_56fl02_known_preference.R) checks how the two fits respond to known simulated probabilities. [03](section_56fl03_animal_models.R) uses each observed animal. The linear model weights a word by its site count. In the binomial model the weight is its sum of discordant probabilities. [The fitting functions](flank_fits.R) show the actual score equations.

[04](section_56fl04_flank_effects.R) computes the contrasts. He reports 79 minus 7 weeks. Li compares cortical Dnmt3a cKO with control at P39 using the **cerebellar** normal trajectory labels. Pilot estimates are Bap1 mutant minus control in the same batch. The nanopore value averages two normal mice. The four screens change the set of regions. The interval holds the mice fixed and omits chromosomes together.

| Normal gains, points per SD | Original A | Additive | Residual | A adjusted for nine indicators |
|---|---:|---:|---:|---:|
| He WGBS age change | −3.67 | −4.76 | −1.14 | −1.30 |
| He TAB age change | −0.49 | −0.64 | −0.14 | −0.15 |
| Li P39 cKO effect | −0.88 | −1.16 | −0.21 | −0.30 |
| Bap1 pilot | −1.80 | −2.40 | −0.49 | −0.51 |

The pilot residual has a genomic interval of −1.78 to +0.80 points per SD. Its imprecision leaves the residual unresolved. The additive component also changes after Dnmt3a deletion, so an association with individual bases alone cannot identify or exclude a specific enzyme. The original model here omits the two +21 adjustment terms of [56pi04](../56_pilot/section_56pi04_paired_response.R), explaining the slightly different pilot estimate.

[Support · plain TSV](../reading/tables/56_flanks/tables/flank_basis_support.tsv) · [Per-mouse estimates · plain TSV](../reading/tables/56_flanks/tables/flank_basis_samples.tsv) · [Every effect · plain TSV](../reading/tables/56_flanks/tables/flank_basis.tsv) · [Omissions · EC2 preview](../index.html#file/56_flanks/tables/flank_basis_jackknife.rds) · [Verification](../verification/external/README.md#flanking-bases)

From `research/R` run 01, 03, 04 in sequence after 56g and 56h. Section 02 uses NumPy for the PCG64 draws only. All sections use saved chapter inputs. A laptop can start at 03 with the seven `words_*.rds` files. To inspect an individual cell and the original positions behind it, open the following from the project root.

```r
source("56_flanks/flank_inputs.R")
w <- read_flanks("WGBS")
w$support[1, ]
i <- w$sites[[1]]
p <- paired_panel()
z <- i[p$chrom[i] == 1L & p$code[i] == 3549L]
head(p$pos[z])
w$histograms[[1]]["3549", ]
```

[Saved console output · example 1](../verification/core/reading/walk_bf3jrf6f/27_56_flanks_README.log)
