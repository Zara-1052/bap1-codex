# 68od · Is a constant odds multiplier enough?

> [Mac reading edition](../MAC.md) · [View this page in the book](../index.html#read/68_odds/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

An identical multiplier on strand odds could produce different percentage-point gaps at different average levels. A post-pilot [follow-up](../../investigations/nanopore/odds_plan.md) asked a narrower question. Within one written sequence, is that multiplier the same across normal gains and losses?

For one mouse, compare a modified draw on the favored side in one technical preparation with a canonical draw on the other side in the second preparation. Call the probability of that discordance P and the reversed outcome Q. A fixed odds multiplier predicts equality of P in gain times Q in loss and Q in gain times P in loss. Products use sites on **different chromosomes**. Reverse which preparation supplies the favored side and repeat.

| Exact bases | Minimum shared words | Minimum distinct-chromosome pairs | Total versus C ratio | H versus M ratio |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 777 | 3,199,655 | 1.741 | 1.109 |
| 10 | 7,457 | 246,169 | 1.742 | 1.107 |
| 12 | 8,156 | 20,015 | 1.777 | 1.100 |

These comparisons use both technical assignments in the same-preference class on all autosomes. The apparent persistence comes with greatly reduced pair support. They do not require equal assay levels. Read [the remaining alternatives](../68_rank/README.md) before interpreting a ratio above one.

1. [68od01](section_68od01_extended_flanks.R) checks [the additional sequence](tables/extended.tsv) base by base in mm10 and mm39, including 1,808 inverted sites. There are 785,495 eligible CpGs. Two fail the extended agreement. More are masked in the outer bases. The broader mask is recorded separately. The [original odds comparison](../../investigations/nanopore/strand.md#a-fixed-sequence-effect-on-the-odds-of-modification) requires agreement of the longer sequence.
2. [68od02](section_68od02_product_check.R) enumerates the possible pairs for [3,600 synthetic sites · EC2 preview](../index.html#file/68_odds/tables/validation_sites.tsv.gz) and [144 checks](tables/validation_products.tsv). The [earlier 96-word fixture](historical/first_fixture.tsv) had no qualifying TM word.
3. [68od03](section_68od03_chromosome_pairs.R) calculates [the cross-products](discordant_products.R) and [the actual support](tables/length_support.tsv). Subtract the within-chromosome products before applying the lower of the two site counts as the weight. The reversal of preparation and strand must travel together. The sum of numerators divided by the sum of denominators is the estimate.
4. [68od04](section_68od04_disagreement_ratios.R) uses the [omissions · EC2 preview](../index.html#file/68_odds/tables/odds_omissions.tsv.gz) to obtain intervals on the log scale and returns [ratios](tables/odds.tsv). [Separate preparations](tables/technical_comparisons.tsv) remain visible. One printed 10-mer lower endpoint in the [reported table](historical/strand_table.tsv) rounds to 1.705 directly, compared with the printed 1.706. All intervals retain the same relation to one.

Rebuild 01 on EC2 from [68b](../68_nanopore/section_68b_reciprocal_contexts.R), [04a](../04_reference/README.md) and [68ns02](../68_sites/README.md). The saved [outer codes · EC2 preview](../index.html#file/68_odds/tables/outer.rds), [tail panel · EC2 preview](../index.html#file/68_sites/tables/age_sites.rds) and [53d scores · EC2 preview](../index.html#file/53_sequence/tables/profiles.rds) let a Mac start at 03. The simulation uses the study's NumPy generator. Run the commands printed in the headers. [Evidence and historical failure logs](../verification/external/README.md#nanopore-direction-and-alternatives).
