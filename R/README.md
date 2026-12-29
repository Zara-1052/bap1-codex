# How does Bap1 loss change the developing cerebellum?

> **Mac reading edition** · [Open the offline book](index.html) · [Which data are here?](MAC.md) · Run analyses on EC2.

[Search the source and evidence map](verification/map.html) · [What matched and what remains uncertain](verification/README.md) · [Change a decision](documentation/changes.md) · [Full-project tests](verification/core/reading/README.md) · [Working in VS Code](#working-in-vs-code)

**Start with [the main results, corrections and limits](documentation/results-and-limits.md).** The R comparisons reach the available measurement boundary in each study. The [source table](verification/coverage.tsv) links 6,336 responsibilities to their outputs and evidence. Some earlier inputs were removed and some exploratory tests were never completed. The [execution index](verification/commands.tsv) distinguishes command records from results that could only be checked downstream.

The central comparison is between mutant and control cerebellar preparations enriched for the granule lineage. Start with one measured quantity, such as the fraction of CpGs carrying 5hmC. The answer depends on the genomic positions, on which pools cover them and on whether we compare the amount of modified DNA or its composition.

## A short reading path

1. **Who contributes to a point?** Start with [the DNA libraries and donors](01_measurements/README.md). The eight adult DNA pools each contain tissue from three animals. All 24 contributors appear in deep EM-seq too. Different chemistries can check a measurement on the same tissue.
2. **Where can we make the comparison?** Inspect [Rims1 and Auts2](05_support/figures/patches.pdf). A gene can have thousands of reference CpGs and almost no usable evoC calls. The [coverage audit](05_support/README.md) explains why.
3. **Which result depends on the statistical unit?** Compare [gene calls under different models](08_pool_models/figures/dispersion.pdf) with [the model code](08_pool_models/README.md). Each group still has four observed pools when a gene has thousands of sites.
4. **Does total modification stay constant when 5mCG rises and 5hmCG falls?** Inspect [the corrected comparison](09_endpoint_effects/figures/equivalence.pdf) and [its one-point test](09_endpoint_effects/section_09c_equivalence.R). An estimate can lie well inside the margin without being precise enough to establish equivalence.
5. **How much does the peak definition matter?** Compare [full peaks with their summits](09_endpoint_effects/figures/same_peak.pdf). The analysis uses the same CpGs across ages within each geometry. The [paired calculation](09_endpoint_effects/section_09b_matched_geometry.R) keeps selection age separate from measurement age.
6. **Can two groups with similar adult DNA show different responses?** The [age comparison](45_acquisition/figures/age_response.pdf) follows normally gaining and losing windows. [45p](45_acquisition/section_45p_matched_windows.R) gives every weight. [45r](45_acquisition/section_45r_recount_effects.R) starts from a separate count reconstruction.
7. **Can two parts of one gene move differently?** Follow [the 584 highly acetylated genes](97_gene_discussion/README.md) from [the opening plot](38_gene_contacts/figures/scale_contrast.pdf) through the decision to match local signal. Then compare [equidistant contact partners](97_contact_discussion/README.md).
8. **Can one normal developmental mixture explain the changes?** Compare the [centers and flanks](96_matched_centers/figures/centers.pdf), the [shared-position check](97_meeting/section_97mt05_shared_positions.R) and the [alternative chemical paths](89_kinetics/README.md). Use [the meeting guide](97_meeting/README.md) to return to the figure or specific slide that motivated a question.

In the complete EC2 project, [79h](79_same_sites/README.md#run-a-smaller-check). It recovers the window and paired-strand estimates from 12 data files. The [individual-CpG analysis](79_same_sites/section_79c_agreement.R) explains why the two assays can agree on their average and disagree on many individual loci.

For a worked example with the actual CpG denominators, [follow Kirrel3](documentation/changes.md#from-40-cpgs-to-one-point). You can inspect why a position left the analysis, change the ranking fraction, or see what happens to the Brd4 comparison when control expression must reach 50. The [tested input list](verification/core/reading/reader_j90dj9tn/inputs.tsv) identifies the data files for six small reruns.

## Find a question

| Question | Where to start |
| --- | --- |
| What are the numerator, denominator, sample unit and count release? | [01 DNA chemistry](01_measurements/README.md) |
| Which chromatin signal tracks belong to which animals? | [02 Chromatin libraries](02_chromatin_signals/README.md) |
| Which extra submissions and pilot assays can support a comparison? | [02lm Other lab materials](02_lab_materials/README.md) |
| How are genomic coordinates, overlaps and regional means defined? | [03 Regions](03_regions/README.md) |
| How much of the assembly was visible during alignment? | [04 Reference genomes](04_reference/README.md) |
| Why is a particular gene missing? | [05 Coverage](05_support/README.md) |
| What did the original differential tests compare? | [06 Reported regions](06_reported_regions/README.md) |
| Where does an extra base enter the calculation? | [07 Recounting](07_regional_counts/README.md) |
| How much do uncertainty and covariates matter? | [08 Pool models](08_pool_models/README.md) |
| Which conclusions change after the correction? | [09 Endpoint effects](09_endpoint_effects/README.md) |
| How were RNA quantities and earlier workbooks reconciled? | [10 RNA](10_rna/README.md) · [11 Workbooks](11_workbooks/README.md) |
| Which transcript signal survives strand and cell-state checks? | [12 Splicing](12_splicing/README.md) · [13 Cell state](13_cell_state/README.md) |
| What changes when assigning published Brd4 transcripts to genes? | [14 Crosswalk](14_perturbations/section_14b_crosswalk.R) · [Effect estimates](14_perturbations/tables/brd4_adult_versions.tsv) |
| Could cell type or recent perturbation explain the RNA results? | [15 Cell identity](15_cell_identity/README.md) · [16 External samples](16_external_rna/README.md) |
| How far into a gene or window does RNA change? | [17 Introns](17_introns/README.md) · [18 Local RNA](18_local_rna/README.md) · [19 Long genes](19_long_genes/README.md) |
| How does fragment counting affect inferred chromatin changes? | [20 Fragment measurements](20_fragments/README.md) |
| Do opposite sides of a site change together? | [21 Variant histones](21_variant/README.md) |
| What accounts for the distribution of H2AK119ub? | [22 Composition](22_ubiquitin/README.md) · [23 Active domains](23_active_domains/README.md) · [Workbook coordinates through the models](23_peak_coordinates/README.md) · [24 Scaling](24_scale/README.md) |
| Which normalizations hold up across assays? | [24n Calibration](24_normalization/README.md) · [Shared scales](24_offsets/README.md) · [Consequences for downstream results](24_consumers/README.md) |
| What does an IgG control measure? | [26 Matched masks and background](26_igg/README.md) |
| What does the external histone reference establish? | [25 Assays](25_assays/README.md) · [26 Background](26_background/README.md) · [27 ESC comparison](27_esc/README.md) · [Thirteen-profile sensitivity](27_esc/THIRTEEN.md) |
| Which histone groups are compared in the DNA analysis? | [29 Polycomb](29_polycomb/README.md) · [Bivalent-state heatmaps and panel 1L](29_chromhmm/README.md) · [Shipman reference](29_shipman/README.md) · [Antibody evidence](29_reagents/README.md) · [Versions and restarts](29_protocol/README.md) · [Coding genes and blocks](29_coding/README.md) · [Summit to gene](29_gene_links/README.md) · [Gene timing](29_gene_timing/README.md) |
| Which H2AK119ub gains acquire H3K27me3, and what else changes there? | [29 Joint responses](29_joint/README.md) · [H3K36 replicates](29_k36/README.md) · [RING1B and raw count tests](29_raw/README.md) |
| How does the normal reference affect the developmental comparison? | [29 Prior H3K27me3](29_reference/README.md) · [Normal supplements and thresholds](29_normal_reference/README.md) · [Tally and scaling choices](29_parmar_method/README.md) · [Nuclear features](29_takei/README.md) · [Age](29_timing/README.md) · [Nearby changes](29_regions/README.md) |
| Are the two sides of a summit equally observable? | [29 Visibility](29_visibility/README.md) · [Paired flanks](29_sides/README.md) · [Paired positions within genes](29_position/README.md) · [Corrected DNA counts](29_dna_counts/README.md) · [H3K27me1](29_marker_signals/README.md) |
| What does the RING1B comparison measure and how sensitive is the H2AK119ub scale to its reference bins? | [25 RING1B](25_ring1b/README.md) · [28 Independent tests](28_redteam/README.md) |
| Do peak changes exceed those in matched quiet windows? | [28 Specificity](28_specificity/README.md) · [Spike controls](28_spike/README.md) · [PRC2](28_prc2/README.md) |
| Do histone changes predict RNA at the same gene? | [29 Two responses](29_methyl/README.md) · [Three marks](29_residue/README.md) · [Within-gene RNA](29_within_rna/README.md) · [Contact evidence](29_contacts/README.md) |
| Which comparisons depend on another histone mark? | [29 H3K36 specificity](29_specificity/README.md) · [Trimethylation](29_trimethyl/README.md) · [H3K36 context](29_k36_context/README.md) · [Ubiquitin dependence](29_ub_dependence/README.md) |
| How do active gene-body H3K27me1 changes enter Figure S5? | [29 Marker comparisons](29_marker/README.md) · [Merged genes](29_merged_genes/README.md) · [Prediction](29_me1_prediction/README.md) · [Design](29_me1_design/README.md) |
| What is the unit of a loop test, and how was a representative chosen? | [30 Loop measurements](30_loops/README.md) · [Peak widths](31_panels/section_31h_full_peaks.R) |
| How are contacts assigned to promoters and then summarized over compartments? | [32 Promoters](32_promoters/README.md) · [33 Compartments](33_compartments/README.md) |
| Which chromatin features predict differences across broad regions? | [34 Regional measurements and models](34_regional/README.md) |
| How does partner choice vary across regions? | [35 Partners](35_partners/README.md) |
| Is DNA modification related to age-dependent contact structure? | [36 Developmental architecture](36_architecture/README.md) |
| What can normal nuclear organization predict? | [37 Nuclear measurements](37_nuclear/README.md) · [39 Contact reviews](39_contact_reviews/README.md) |
| What changes when the maps that select a contact also measure its strength? | [39 Polycomb endpoints](39_contact_reviews/polycomb.md) · [Trans networks and the FitHiC2 correction](39_trans/README.md) |
| Can a gene-level comparison conceal local differences? | [38 Gene contacts](38_gene_contacts/README.md) · [Follow Kirrel3](38_gene_contacts/section_38g1_follow_Kirrel3.R) |
| Why can a peak center and its flanks show opposite changes? | [40 Spatial comparisons](40_spatial/README.md) |
| How does normal developmental history predict chromatin and DNA changes? | [41 Early and late sites](41_development/README.md) |
| Which transition in the granule lineage is involved? | [42 Cell states](42_lineage/README.md) |
| Can a second collection reproduce the spatial ranking? | [43 Specificity](43_specificity/README.md) |
| How are regions of low modification identified? | [44 Control segments](44_valleys/README.md) |
| Is normal gain or loss more attenuated? | [45 Normal trajectories](45_acquisition/README.md) |
| Do RING1B and H2AK119ub gains occur together? | [46 Summit measurements and direct checks](46_ring_dna/README.md) |
| Which early responders reverse direction, and how much does a normal profile predict? | [47 Age and activity](47_progression/README.md) |
| Which parts of a gene contribute to a DNA comparison? | [48 Region definitions](48_inside_genes/README.md) |
| Does more H3K36me2 gain within a gene predict more modified CG? | [48e–h Within-gene contrasts](48_inside_genes/section_48g_within_gene_DNA.R) · [48i–m Nsd1 score audit](48_nsd/README.md) |
| How does a DNA contrast change after matching gene expression? | [49 Four histone groups](49_four_dna/README.md) |
| Why do two methylation controls track genotype in opposite directions? | [50 Assay controls](50_assay_controls/README.md) |
| Do 5mCG and 5hmCG shift at the same CpG? | [51 Cross-pool measurements](51_dyads/README.md) · [52 Neighbors and exact counts](52_neighbors/README.md) |
| Why can a higher oxidation score go with less 5hmCG? | [53 Sequence preferences](53_sequence/README.md) · [Amount and composition](53_sequence/figures/composition.pdf) |
| How specific are the enzyme scores? | [54e Cellular induction and paired reactions](54_enzyme_controls/README.md) · [Self-complement correction](54_enzyme_controls/tables/hairpin/palindrome_changes.tsv) |
| What does a strand preference establish about a reaction? | [54b Biochemical evidence](54_biochemical_review/README.md) · [Verification](54_biochemical_review/VERIFICATION.md) |
| Is the sequence trend in mouse DNA also present on the methylated spike? | [54 Gu cortex and controls](54_tissue/README.md) · [All 16 libraries](54_tissue/figures/gu_controls.pdf) |
| Do two regulatory groups with similar normal DNA respond in opposite directions? | [55 Matched chromatin groups](55_regulatory/README.md) · [Whole-pool reassignment](55_pool_review/README.md) · [Five-panel figure](55_regulatory/figures/matched.pdf) |
| What changes when a writer is deleted in another study? | [Li cortical controls and assignments](56_cortex/README.md) · [Gabel source and coverage](56_gabel/README.md) · [Cerebellar Dnmt3a deletion](59_cerebellar_dnmt/README.md) · [Library effects](59_cerebellar_dnmt/figures/gabel.pdf) |
| Can we recover the two strand measurements for a CpG? | [56 Oriented positions](56_direction/README.md) · [Four WGBS pilot mice](56_pilot/README.md) · [Pilot figure](56_pilot/figures/pilot.pdf) · [Independent WGBS review](56_strand_audit/README.md) · [Individual flanking bases](56_flanks/README.md) · [Mature-cell mixture bounds](56_mixtures/README.md) · [Normal strands](56_direction/figures/orientation.pdf) · [Aging](56_direction/figures/chemistry_age.pdf) · [57 Deep EM-seq](57_em/README.md) · [Strand changes](57_em/figures/strand_change.pdf) · [Effect of ties](57_em/README.md#what-if-the-two-contexts-are-identical) |
| Can one local dilution or a mixture explain the strand change? | [57x Alternative models](57_alternatives/README.md) · [Two tests](57_alternatives/figures/alternatives.pdf) |
| Does a smaller strand difference come from 5mCG or 5hmCG? | [58 Paired evoC assays](58_evoc/README.md) · [Four comparisons at each age](58_evoc/figures/chemistry.pdf) |
| What if two mm10 references expose different sequences? | [59 DNA and chromatin masks](59_masking/README.md) |
| Do opposite DNA changes persist at similar increases in H2AK119ub reads? | [59i–m Matched raw counts](59_masking/README.md#select-matched-h2ak119ub-increases-using-the-reads) · [Figure](59_masking/figures/matched_reads.pdf) |
| Can cell composition account for the mark distribution? | [60 Composition](60_composition/README.md) · [61 State mixtures](61_state_mixture/README.md) · [62 Limits of the mixture comparison](62_mixture_critique/README.md) |
| Which library identities can be verified from the data? | [63 Chromatin identity](63_chromatin_identity/README.md) · [Two uncertain early marks](02_chromatin_signals/README.md#two-early-h2az-libraries) |
| How robust are the adult accessibility and histone comparisons? | [64 ATAC](64_atac/README.md) · [65 Histone comparisons](65_histones/README.md) · [H2AK119ub counting units](65_histones/01_runs/README.md) · [Cross-mark tests](65_histones/02_crossmark/README.md) · [SEACR checks](65_histones/03_adult/README.md) |
| Which apparent peak overlaps survive a valid spatial comparison? | [65 Overlap definitions](65_histones/04_overlap/README.md) · [Where peaks can land](65_histones/05_placement/README.md) · [Direct adult counts](65_histones/06_development/README.md) |
| What does the genomic context of a significant DNA call tell us? | [65m Context, coverage and sex](65_methylation_context/README.md) · [Result 4](65_methylation_context/figures/result4_audit.pdf) |
| Do peak definitions or gene assignments change the GST panels? | [65p Selection and labeling](65_methylation_panels/README.md) · [Result 5](65_methylation_panels/figures/secondary_panels.pdf) · [Recovered heatmap](65_methylation_panels/figures/gst_control.pdf) |
| Which GST libraries and peak boundaries determine the result? | [65g GST measurements](65_gst_runs/README.md) · [Age comparisons](65_gst_young/README.md) · [Signal scales](65_gst_scale/README.md) · [Gene assignments](65_gst_genes/README.md) · [Raw exposure and corrected DNA](65_gst_exposure/README.md) |
| How much does modified CAC add to predictions of GST binding? | [66 Non-CG measurements and controls](66_noncg/README.md) |
| Can strain and dosage explain the apparent response at a locus? | [67 Genotypes and read evidence](67_snp_blocks/README.md) |
| Which observations are comparable in mm10 and mm39? | [68 Nanopore counts](68_nanopore/README.md) · [Which CpGs are comparable?](68_sites/README.md) |
| Can less 5hmCG accompany a larger H share? | [68 Amount and share](68_amount/README.md) · [Direct pairs and error models](68_pairs/README.md) |
| Does the preference of one strand change with normal development? | [68 Orientation](68_orientation/README.md) · [Fixed odds](68_odds/README.md) · [Word-specific calling](68_rank/README.md) |
| Does the association follow the tissue? | [68 Cortex, cerebellum and endpoint matching](68_tissues/README.md) · [Tissue comparison](68_tissues/figures/tissues.pdf) |
| Can a normal strand measurement predict the Bap1 effect within a window? | [68 Genotype response](68_response/README.md) · [Held-out prediction](68_response/tables/predictive_value.tsv) |
| How does strand preference change in an independent granule series? | [69 Granule DNA](69_granule_dna/README.md) · [Age transfer](69_age_transfer/README.md) |
| Can a converted 40-mer identify an individual CpG strand? | [69 Reference specificity and read support](69_strand_index/README.md) |
| Did Tet deletion remove nearly all 5hmCG, or did fewer measured bases trigger an old cutoff? | [70 Purkinje tracks and the adult Bap1 comparison](70_purkinje/README.md) |
| Which CpGs and active genes are comparable across lineages? | [71 RNA and common strands](71_purkinje_sites/README.md) · [Follow one center](71_purkinje_sites/tables/example_dyads.tsv) |
| Does the same developmental history predict both responses? | [72 Spatial and gene-level comparisons](72_tet_changes/README.md) · [Matched 5hmCG figure](72_tet_changes/figures/spatial.pdf) |
| Why can balancing coverage reverse the apparent 5hmCG response? | [73 Read prefixes and matched genes](73_prefix_comparisons/README.md) · [Quality by read order](73_prefix_comparisons/figures/quality.pdf) |
| Do all six Tet assays agree at the same genomic positions? | [74 Matched cytosines and effective counts](74_tet_reads/README.md) |
| What changes between a typical gene, a dyad and a read? | [75 Common positions and regional means](75_shared_regions/README.md) |
| Why can the control change the direction of the TKO result? | [76 Control choice and clipping](76_tet_controls/README.md) · [Figure](76_tet_controls/figures/technical.pdf) |
| Does the developmental pattern persist after matching P7 state? | [77 Matched histories](77_matched_histories/README.md) · [Figure](77_matched_histories/figures/history.pdf) |
| Do Bap1-sensitive CpGs respond to cortical Tet1 loss? | [78 Array identity, filtering and transfer](78_cortical_tet/README.md) · [Held-out results](78_cortical_tet/documented/transfer.pdf) |
| Do both assays show a smaller strand difference even where total modification rises? | [79 Same-site audit](79_same_sites/README.md) · [Figure](79_same_sites/figures/same_sites.pdf) · [Laptop calculation](79_same_sites/section_79h_laptop.R) |
| Do the same chromatin and RNA measurements predict total CG, 5hmCG share and protected CAC? | [80 The 25 kb analysis](80_discordance/README.md) · [Prediction gains](80_discordance/figures/prediction.pdf) |
| Which observations support an anchored CG and non-CG profile? | [81 Common cytosines](81_joint_sites/README.md) |
| What changes where H3K27ac and H2AK119ub responses separate? | [82 Matching across collection dates](82_spatial_matches/README.md) · [All 52,528 estimates · EC2 preview](index.html#file/82_spatial_matches/tables/effects.tsv.gz) |
| How often do the same windows lose modified CG at the center and gain it farther out? | [83 Local comparisons](83_local_chemistry/README.md) · [Counts before calibration](83_local_chemistry/tables/counts.tsv) |
| Does the central versus flanking change survive direct recounting and matching activity? | [84 Independent spatial checks](84_spatial_recount/README.md) · [Position figure](84_spatial_recount/figures/position.pdf) · [Residual intervals](84_spatial_recount/tables/residual_intervals.tsv) |
| Can control tissue predict the response at individual 500 bp windows? | [85 Window prediction](85_window_prediction/README.md) · [Scores by batch](85_window_prediction/tables/by_batch.tsv) · [Overlap correction](85_window_prediction/tables/change_in_opportunities.tsv) |
| Can the amount and 5hmCG share of modified CG vary in fixed proportions? | [85r Independent regional review](85_region_review/README.md) · [Female DNA, male pilot and P13 contacts](85_region_review/figures/profiles.pdf) |
| Does more 5mCG mean more total modification or a different composition? | [86 Chemical accounting](86_chemical_balance/README.md) · [Group means](86_chemical_balance/tables/composition.tsv) · [CA and CG in the same gene](86_chemical_balance/tables/gene_associations.tsv) |
| Can noisy activity measurements explain the H2AK119ub association? | [87 Activity and precision](87_activity_precision/README.md) · [Band predictions](87_activity_precision/tables/transfer_scores.tsv) · [Failed corrections](87_activity_precision/tables/correction_support.tsv) |
| Does a sign reversal imply a different mechanism in adults? | [87t Age and reference history](87_activity_history/README.md) · [Age effects](87_activity_history/tables/history_effects.tsv) · [Background sensitivity](87_activity_history/tables/kappa.tsv) |
| Can any order-preserving compression of measured activity explain the adult gap? | [87u Response limits](87_activity_limits/README.md) · [Reference history](87_activity_limits/figures/history.pdf) · [Independent rankings](87_activity_limits/figures/curves.pdf) |
| How much could replacing mature DNA with younger profiles explain? | [88 Developmental replacement](88_maturation/README.md) · [Core and outer differences](88_maturation/figures/normal_gap.pdf) · [Portable base R calculation](88_maturation/section_88m18_portable_checks.R) |
| Which developmental paths fit the observed chemical endpoints? | [89 Kinetics](89_kinetics/README.md) |
| How well do the DNA, contact and RNA measurements support the genotype labels? | [90 Genotype checks](90_genotype/README.md) |
| Which reads survive the alignment filters? | [91 Counting units and filters](91_alignment/README.md) |
| How do upstream processing choices affect chromatin evidence? | [92 Provenance](92_provenance/README.md) |
| What can be checked directly from the measurements? | [93 Independent recalculations](93_rechecks/README.md) · [94 Reported claims and revisions](94_claims/README.md) · [Normalization and evidence](94_scale_review/README.md) |
| Which parts of the explanation come from observations, examples or hypotheses? | [97ex Interpreting the three notes](97_explanations/README.md) · [Quantitative comparisons](verification/rna/97_explanations.md) |
| How do the two versions of the lab talk map to the experiments? | [97mt Slide guide](97_meeting/README.md) · [Released panels](97_meeting/figures/slide_panels.pdf) · [Slide index](97_meeting/tables/slides.tsv) |
| Why do the between-gene and within-gene results differ? | [97g Opening comparison and site selection](97_gene_discussion/README.md) |
| Which chromatin conclusions depend on normalization or joint selection? | [97c Chromatin in the talk and notes](97_chromatin_discussion/README.md) |
| Which contact claims survive changes in distance and detection? | [97d Contact panels and denominators](97_contact_discussion/README.md) |
| Which comparisons are embedded in the older conference PDF? | [97cf Fourteen panels](97_conference/README.md) · [RNA and accessibility](97_conference/figures/relationships.png) |
| How do the GST, RNA and Tet measurements compare across the two talks? | [97 RNA, expression and GST](97_rna_discussion/README.md) |
| How do summit definitions alter promoter assignments? | [94 Peak annotations](94_chipseeker/README.md) · [Locations and composition](94_chipseeker/figures/promoters_and_composition.pdf) |
| What is measured in the molecular model and film? | [96mc Matched centers and the GST width correction](96_matched_centers/README.md) · [Centers and flanks](96_matched_centers/figures/centers.pdf) |
| When does the adult 5mCG difference emerge along high-activity genes? | [96gd Gene development](96_gene_development/README.md) · [Two ages and four outcomes](96_gene_development/figures/age_effects.pdf) |
| How do the two-page review and the updated denominators fit together? | [95 Lab review](95_lab_review/README.md) · [Five matched comparisons](95_lab_review/figures/adult_effects.pdf) |

## Working in VS Code

Open the existing `research/R` folder on your Mac. Read scripts and tables here. Use `/data2/codex/research/R` on EC2 for execution. The example below selects the two peak decisions in the [changed calls](09_endpoint_effects/tables/changed_calls.tsv) table.

```r
changed <- read.delim("09_endpoint_effects/tables/changed_calls.tsv")
changed[changed$unit == "peaks", c("chrom","zero_based_start","exclusive_end",
                                  "mark","original_pp","effect","original_q","q")]
```

[Saved console output · example 1](verification/core/reading/walk_bf3jrf6f/01__README.log)

The first line of a section gives its relative path. Keep the sibling directories of the original research tree together. Paths beginning `../` point to those records. For full reruns see [software and execution notes](documentation/execution.md). The [verification guide](verification/README.md) explains what each comparison can establish and where earlier mistakes affected a result.

The [handoff](HANDOFF.md) records what was run, what is still unavailable and where to find the checksums. See [the Mac guide](MAC.md) for local file availability.
