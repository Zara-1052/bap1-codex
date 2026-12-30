# What did we learn about BAP1?

The lab expected extra H2AK119ub after Bap1 deletion to bring more DNA methylation. That often happens. Averages can hide where it happens. Within the same genes, **5hmCG rises on average inside ubiquitin-gain peaks and falls outside them**. A region can gain modified DNA overall while falling seven percentage points short at its center.

I’d tell the lab that Bap1 loss changes both **where DNA acquires or loses modification during development** and **which chemical form it carries in adulthood**. Local chromatin helps predict the first. The second often follows gene activity. Distant Polycomb sites also lose contact preference early. Which enzymes connect these observations remains open.

[What should I say differently?](changes.md) covers slide and manuscript corrections. [Where can I go deeper?](evidence.md) follows the measurements, including ideas we set aside.

Astra led the [first investigation](../../FINDINGS.md) and [later synthesis](../../SYNTHESIS.md). Opus revisited [chromatin and the lab analyses](../../OPUS_REPORT.md). Fable [challenged the interpretations](../../reviews/FABLE_FINAL.md). The [R reproduction](../../R/README.md) checked calculations on much of the same material.

## The adult DNA comparison rests on four pairs of pools

We’re comparing cerebellar Bap1 conditional mutants (Math1/Atoh1-Cre) with controls. Granule-enriched preparations still mix cell types and stages. The [Emx1 forebrain physiology](../../manifests/grant_scope.md) comes from another experiment.

| Measurement | Who contributes |
|---|---|
| evoC, separating 5mCG and 5hmCG | Separate P12 and adult cohorts. At each age, two female and two male pools per genotype, three mice each. Match adults by sex and batch. |
| Deep EM-seq, plus pilot EM-seq and WGBS | Deep EM uses the **same 24 adults in the same eight pools**. The four pilot males also contribute to those pools. This checks assay agreement on shared tissue. |
| CUT&RUN and ATAC | Per genotype in adults, six H2AK119ub libraries across four dates, five H3K27ac, four H3K27me3 and six ATAC. The 12 H3K36 donors also supply evoC batch 2. |
| [MeCP2–GST probe](../../R/65_gst_scale/tables/heldout_libraries.tsv) | Two libraries per genotype at P12, five at P13 and eight in adults. The adult peak releases used a subset. |
| Nuclear RNA and Hi-C | RNA has five mice per genotype at P11–12 and seven at P50–126. Hi-C has three libraries per genotype per age. The analyses label the early maps P13. |

I use “adult” because [batch-2 donors](evidence.md#0-experiment) may be substantially older than the P60 label suggests. Processing also differs by age. Below, changes are mutant minus control at the same age unless specified. DNA differences are percentage points.

## Most of the adult change can disappear in the sum

Look at [the four adult pairs](../../R/65_gst_genes/figures/paired_totals.pdf). Across autosomal CGs, **5mCG (M)** rises by 0.32 points on average and **5hmCG (H)** falls by 0.39. All four pairs agree on both directions. Even so, the [paired Wilcoxon P value](../../R/65_gst_genes/tables/global_statistics.tsv) is .125 for each. Total modification changes by just −0.08 points and the pairs disagree on its sign. Gene and peak changes can be much larger.

**Amount** is the percentage of measured CGs carrying a modification. Total includes a small untyped fraction. **Share** is the hydroxymethylated fraction of typed modifications, H/(M + H). H can rise while its share falls if M rises enough. Neither measures a reaction rate.

The [lab’s early analysis](../../astra-bap1/CONTEXT.md#adult-cg-methylation-observations) already showed how often M rises as H falls. Those signs occur in [79% of genes called for both forms, 52% of all tested intervals](changes.md#conference-panels). Thousands of CpGs can make one pool mean precise without telling us how much mice vary.

Once we allow for pool variation and correct interval boundaries, 5,559 adult gene intervals have evidence for higher M and lower H. Only [179 support a total change within one point of zero](../../R/09_endpoint_effects/figures/equivalence.pdf). Most are unresolved at that margin. At a single CpG, the same read can’t count as both forms, which can [create an apparent trade-off](changes.md#same-cpg).

CA changes recur across assays in long genes. For all non-CG contexts (CH), [conversion adjustment](changes.md#calibration-changes-the-global-ch-story) moves the estimate across 19,600 genes from +.034 to −.161 points. EM-seq and WGBS measure protected cytosines without separating the two forms. [DNA evidence](evidence.md#1-dna)

## Control development tells us where to expect a difference

The lab saw opposite tendencies in early and adult lists. They persist when each tested autosomal gene interval gets one vote. At [P12](../../R/09_endpoint_effects/tables/P12_genes_calls.tsv) M is .56 points lower and H .17 higher. In [adults](../../R/09_endpoint_effects/tables/adult_genes_calls.tsv) M is .87 higher and H .99 lower. Short genes now carry more weight than in the whole sample.

Cole asked whether the adult effect opposes normal maturation. By chance alone, a high adult control can inflate the estimated developmental rise and push the estimated mutant effect down.

With separate controls, normal development still predicts about 40% of the variation across 25 kb regions in the adult change in H share, mostly in the opposite direction. The same linear comparison predicts almost none of the change in M + H.

Now look at [500 bp windows](../../R/45_acquisition/figures/age_response.pdf). Pick sites that normally lose or gain at least 20 points, then measure them in other pools. Where controls lose 30.5 points, mutants lose 22.3. Where controls gain 30.0, mutants gain 28.1. The larger shortfall is on the loss side. Even at similar adult control levels, the path there matters.

Among genes with less M and more H early, stronger normal P20 acetylation predicts more reversals. A stringent test requiring all four directions at both ages resolved no individual gene after multiple testing. [Developmental comparisons](evidence.md#2-development)

## H2AK119ub shifts toward active elements early

[The histone draft](../../astra-bap1/astra-sources/research/bap1-paper.md) already described H2AK119ub (Ub) gains at active sites, frequent H3K27ac loss and variable H3K27me3 increases. Opus asked what **lost** ubiquitin in a measurement that divides by all the fragments recovered.

In [the fragment counts](../../R/92_provenance/figures/ubiquitin/ub_composition_main.pdf), compare active and quiet territory within each adult library. Their ratio shifts toward active sites on all four dates, by 0.49 log₂ on average. Any library-wide multiplier cancels. Equalizing the 99th percentile across tracks can make an unchanged locus look depleted if the strongest regions got stronger. [One bivalent-state comparison even changes sign](changes.md#chromatin).

Among sites selected for adult Ub gain and acetylation loss, P12 already shows about 45% and 34% of the respective adult contrasts. Either process could have started first. RING1B, part of the complex that deposits Ub, is relatively enriched at Ub gains. The proposal that it moved out of Hox remains unproven.

A rise in H3K27me3 rarely creates a newly called peak. Of 4,752 selected active Ub gain summits, 1,897 have evidence of increased H3K27me3 and just 54 newly overlap a peak. Acetylation loss and Ub gain both help predict the increase. It’s smaller where H3K36me2 rises more. The PRC2 occupancy panel failed its control check. Recruitment remains open. I’d also [flag the two early H2A.Z libraries](changes.md#histone-identity-and-the-choice-of-controls) before interpreting their apparent timing. [Chromatin evidence](evidence.md#3-chromatin)

## Similar ubiquitin gains can surround opposite DNA responses

[Cole recalled roughly threefold enrichment. Jai asked how many peaks actually move together.](../../astra-bap1/astra-sources/research/12-17-transcript.md) The [updated comparison](../../R/09_endpoint_effects/figures/peak_changes.pdf) gives 3.24 times the odds of a supported M increase at adult Ub gains versus peaks below cutoff. Among 16,471 gains, **30% show a supported M increase, 8% a decrease and 62% no resolved direction**. By sign alone, 65% go up. [The original panels](changes.md#how-often-does-5mcg-follow-ubiquitin) used different tests.

Fix the [early Ub calls and the same CpGs](../../R/09_endpoint_effects/figures/same_peak.pdf) at both ages. The extra total response at gains relative to peaks below cutoff grows from +.90 to +2.30 points. Where does the prediction fail?

**I’d show [this figure](../../R/84_spatial_recount/figures/position.pdf) first.** Read panel A from the center out. Both sets of windows normally gain substantial modification. They have similar control DNA at both ages and similar average adult Ub gains. They differ in other mutant responses.

| Selected adult response | Total at the 500 bp center | Total 3–12.5 kb away |
|---|---:|---:|
| H3K4me3 and RING1B rise (KR) | −7.52 | +1.24 |
| H3K27ac falls (Ac) | +7.29 | +2.88 |

[All four adult pool pairs](../../R/96_matched_centers/tables/individual_pairs.tsv) give the same signs, both centrally and farther out. The minus sign is a shortfall relative to adult controls. Both groups gain modification with age in mutants. Averaging across 25 kb makes the KR response **+0.27**. Almost the entire separation at the centers comes from M. H falls in both.

Panel B starts over at accessible positions in control acetylation peaks. Relative to little change in either mark, acetylation loss alone accompanies 3.45 extra points centrally. Ub gain alone adds little there and more farther out. Astra predicted Ub would dominate farther out, yet acetylation still mattered.

Fable initially proposed that Polycomb captured the centers that fell short. Both groups gain H3K27me3. The central K36me2 shortage predicted by one version of that model didn’t appear. What distinguishes KR is that the center remains relatively accessible and gains H3K4me3. Bound factors might hinder methylation there. Persistently unmodified DNA might also favor their binding.

We selected these groups partly by their mutant chromatin responses. Matching on more of those responses can put both DNA estimates below control. I’d defend the spatial pattern and leave the causal direction open. [Selection, counterexamples and the different matched sets](evidence.md#4-regulatory-elements)

A CpG’s two strands often present different flanking sequences to an enzyme. A biochemical assay predicts which strand DNMT3A would favor. In an earlier KR/Ac selection, [Astra predicted](../../investigations/evoc_strands/predictions.md) that modification would track that preference less closely in **both** groups despite opposite changes in total. [evoC and EM saw that pattern at shared sites](../../R/79_same_sites/figures/same_sites.pdf). That doesn’t identify the enzyme or tell us what happened on a single molecule.

## The 5hmCG gap narrows between genes and widens within them

In [the gene figure](../../R/38_gene_contacts/figures/scale_contrast.pdf), rank 2,922 well-covered genes by normal granule-cell H3K27ac near P20. The adult H difference between the highest and lowest fifths shrinks from 17.15 points in controls to 14.47 in mutants.

Now take the top 584 genes. Within **each** one, rank its measured 5 kb positions by that same external acetylation signal. Compare the highest and lowest fifths, then give each gene equal weight. The differences below use [unrounded means](../../R/97_gene_discussion/tables/fifth_levels.tsv).

| Adult 5hmCG | Control | Mutant | Difference |
|---|---:|---:|---:|
| Higher local acetylation | 26.33% | 25.47% | −.87 points |
| Lower local acetylation | 20.08% | 17.42% | −2.66 points |
| Gap within genes | 6.25 points | 8.04 points | **+1.79 points** |

H falls less at the more acetylated positions even though **its share falls more** (−4.47 versus −3.01 points). Total modification rises 4.55 points there. That larger pool of modified CGs offsets much of the loss in share. [Follow both ages](../../R/96_gene_development/figures/age_effects.pdf) and you’ll see that even the adult 5mCG excess can arise while both genotypes lose 5mCG with age. Mutants lose less.

I wouldn’t make the top fifth a special biological class. Those genes span an unusual range of local acetylation. Requiring comparable high and low values leaves 134 top genes and 219 others, and most of the extra widening disappears before any weighting. The question about that fifth also followed inspection of the broader result.

Another comparison starts from full Ub gain peaks. In 2,351 genes, H rises .36 points inside peaks and falls 1.36 elsewhere in the same genes. [Restrict both sides to accessible sites](../astra-lab-meeting/BAP1.pdf#page=28) and most of the difference disappears because the comparison sites change. The [age comparison](../../R/97_gene_discussion/tables/peak_age.tsv) shows where the contrast developed. The mutant response became 1.52 points more negative outside. Its change inside was small and uncertain. [Gene evidence and a worked example](evidence.md#5-gene-bodies)

## The MeCP2 probe picks up a signal we missed by looking only at CG

The lab’s recombinant MeCP2–GST CUT&RUN assay asks where an added probe binds and yields recoverable fragments. Its changes track **protected CAC**, a non-CG signal. In [the distributions](../../R/66_noncg/figures/readout.pdf), 7,395 of 7,518 adult GST gain intervals have higher CAC protection. Of 1,194 losses, 1,099 have lower CAC. These counts use the sign of the CAC change, without testing each for significance.

Adding CAC to sequence, CG and chromatin predictors raises held-out R² from .281 to .521. Even comparing nearby pieces of DNA with the same number of CpGs, the probe shifts toward the CAC-rich piece in neighborhoods gaining other CA modification.

At sites losing accessibility, the probe gains less centrally than in the flanks. Matching chemistry reduces that difference. Matching accessibility change nearly removes it. Endogenous MeCP2 reinforcing acetylation loss through a corepressor remains a hypothesis. [One older GST result reverses](changes.md#gst). The CAC result survives. [Probe evidence](evidence.md#6-mecp2)

## Adult RNA argues against a general drop in Tet expression

The methylation outline proposed lower adult Tet expression. [The workbook and adjusted refit](../astra-lab-meeting/BAP1.pdf#page=19) show small positive estimates for all three genes, each compatible with zero. *Dnmt1* RNA rises at both ages. We don’t know the enzyme activities.

The stronger lead came from asking whether genes sensitive to Etv1 depletion also respond to Bap1 loss. Much of that resemblance weakened after matching normal maturation and granule specificity. Genes sensitive to **Brd4** depletion stood out more consistently.

Compare [65 Brd4-sensitive and 33 Etv1-sensitive long genes](../astra-lab-meeting/BAP1.pdf#page=15). Their average Ub responses differ by just .002 log₂. The Brd4 group loses more H3K27ac and nuclear RNA and shifts farther toward M at the expense of H. The [difference in M + H](../../R/97_rna_discussion/tables/long_contrasts.tsv) is only .09 points. Genome-wide the resemblance is modest. These experiments also sample different RNA pools. The resemblance suggests a shared transcriptional vulnerability. We haven’t measured a BRD4 defect.

Two appealing explanations lost support. Long genes show [little general extra depletion at their 3′ ends](../../R/19_long_genes/figures/19o_relative.pdf). And promoter-like chromatin gains at distal DNA deficits often occur [without detectable local nuclear RNA](../../R/18_local_rna/figures/18w_tile_rna.pdf). A simple block in elongation or widespread new initiation would have predicted more. [Transcription evidence](evidence.md#7-transcription)

## Genome folding adds a distinct early observation

Across 25 kb bins, larger Ub gains tend to accompany larger increases in total modification. [Compare two predictors in different donors](../../R/85_region_review/figures/profiles.pdf). Male pilot CAC tracks female adult total much better than H share. Movement toward the active compartment (more positive P13 Hi-C score, PC1) does the reverse. A single perturbation could have different local consequences. A fixed ratio between the two responses fits poorly.

Do contacts explain where the changes go? Give a position two equally distant partners. Even when P13 Hi-C favors the partner in another gene, [H-share changes resemble the same-gene partner more closely](../../R/39_contact_reviews/figures/contact_choice.pdf). Much of that distinction is predictable from normal activity. At promoters, contact adds little to RNA prediction beyond local chromatin, candidate activity and distance.

The clearest contribution of Hi-C is elsewhere. Rank regions by **adult control H3K27me3**, then include every eligible pair among the strongest 430 windows, even pairs with zero contacts. Account for distance and how many contacts each endpoint makes. [Preference for other strong sites](../../R/39_contact_reviews/figures/preference.pdf) at least 3 Mb away falls about 21% at P13 and 24% in adults. Across chromosomes the declines are 23% and 25%.

Only seven of 231 eligible strengthened Polycomb loops connect two top windows. Yet seven of the nine eligible loops between top windows strengthen, all at short range. The [loop and network audits](changes.md#hi-c) change which individual pairs qualify. The aggregate distant result uses a separate selection. [Genome organization evidence](evidence.md#8-genome-organization)

## How much could come from a different mix of cells?

Return to the two regulatory groups. [Seven normal profiles](../../R/88_maturation/figures/normal_gap.pdf) spanning precursors through aged cerebellum keep their centers within about .64 points of each other. In adult mutants the gap exceeds 15. After subtracting both the control gap and the corresponding change outside, 13.36 points remain. Exchanging even all the material among those references and the lab controls permits only 2.35 points of change if each sample uses the same mixture across loci.

That’s a strong objection to one uniform delay. It weakens when more cell classes are included and few sites remain measured in all of them. A new mutant state, selective recovery or altered cell proportions can still contribute. *Eomes* is a warning against reading cell counts off marker RNA. The normal adult reference assigns [93% of detected Eomes molecules to granule nuclei](../../R/15_cell_identity/figures/15l_identity.pdf), despite much higher expression per unit RNA in rare unipolar brush cells.

Deletion evidence supports the broad genotype separation. Residual DNA at the floxed interval doesn’t count recombined cells. Cre and a linked chromosome 8 haplotype travel with genotype in key comparisons. The DNA and Hi-C cohorts lack a Cre-positive, Bap1-intact control. [Sample and background checks](evidence.md#9-alternatives)

## What I think still fits

I’d keep two routes to the local DNA changes open. Extra H2AK119ub could favor DNMT3A1 binding. Whether binding yields methylation could depend on access to the DNA and the other marks already present. Or changes in activity and factor occupancy could alter both the Ub profile and methylation. DNA state could then feed back on chromatin.

The routes predict different outcomes if ubiquitin recognition is selectively impaired. Loss of extra DNMT3A1 occupancy followed by loss of the DNA excess at sites with similar activity would favor recognition. Persistent excess following early activity loss would favor the second route. Removing the whole enzyme could suppress either. And neither result by itself explains the gene-wide H-share loss. [Competing explanations and predictions](evidence.md#10-synthesis)

### What I’d master first

1. **Should the methylation paper lead with the two spatial responses?** [Astra’s later advice](../../synthesis/papers.md#methylation-outline) starts with the gene result. I’d start at the centers because they test the lab’s prediction most directly. The strongest objection is selection on mutant chromatin. Compare [the five versions of the match](../../R/95_lab_review/figures/adult_effects.pdf) with [the center and flanks](../../R/84_spatial_recount/figures/position.pdf). Decide which claim you’d still make if both adjusted groups fell below control.
2. **Does the top fifth deserve a name in the paper?** Many of the most active genes lack counterparts with a similar range of local acetylation. Compare [*Kirrel3*](../../R/38_gene_contacts/figures/Kirrel3.pdf) with [*Ank3*](../../R/38_gene_contacts/figures/Ank3.pdf), then [restrict the acetylation range](../astra-lab-meeting/BAP1.pdf#page=6). You can judge how much belongs to the gene and how much to the positions it contains.
3. **Is the early distant-contact deficit worth its own argument?** Three libraries per group and selection on the same contact maps limit individual loop claims. Inspect [the library-level preference comparison](../../R/39_contact_reviews/figures/preference.pdf) beside [the detection split](../astra-lab-meeting/BAP1.pdf#page=29). See which result survives a change in how the network is called.
4. **Does the strand prediction deserve a figure?** I’d rescue this from the first investigation. At sites with strong sequence preference, [the strand gap narrows by 3.11 points in evoC and 3.06 in EM](../../R/79_same_sites/tables/agreement.tsv) on the same mice, yet site-by-site changes correlate only .072. Compare [the chemical contributions](../../R/58_evoc/figures/chemistry.pdf) with [the alternatives](evidence.md#what-did-the-sequence-and-strand-investigation-actually-predict). Decide how much the average says about targeting.
