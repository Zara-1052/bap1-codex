# Verification guide for chromosome contacts, non-CG measurements and independent checks

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/contacts/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

[Project contents](../../README.md) · [Full source index](../coverage.tsv) · [Local source and calculation map](coverage.tsv) · [Commands and logs](../../index.html#dir/logs/contacts) · [Software and data locations](../../documentation/execution.md)

For checks affected by the retirement of large intermediates, start with the [native replays and verified comparison files](restored.md).

For earlier Git objects with no surviving byte-identical path, see the [20-version comparison](history_review.tsv), [hashes and edit counts](history_versions.tsv) and [all 233 inserted and removed lines](history_differences.tsv). The [comparison script](check_history.py) verifies the original blobs without executing them. It also checks the [67-item review](94.md#the-earlier-issue-list) against the 70-item release. [Log](../../logs/contacts/check_history_1.log).

The [log index](log_review.tsv) identifies the source calculation, a linked R section and evidence for 863 scoped logs and stored inserts. [The inventory check](check_log_review.py) verifies source digests, detects 66 records with explicit failure markers and resolves every link. A successful exit applies to the named run. Use the numerical comparisons to judge each result. [Outcomes by area](log_groups.tsv) · [check log](../../logs/contacts/check_log_review_2.log). The [standalone transcript check](check_log_subsets.R) also verifies all 21 fields in the [bias, contact fraction, PC1 and junction extracts](log_subsets.tsv). See [the short-insert test](91.md#short-s1-fragments) for the MeCP2 control and [the post-freeze selection](39w.md#thirty-selected-preferences) for the enhancer and gene effects.

To verify an estimate, first find the exact analysis and release in the middle column. Read the corresponding verification note separately. It states where independent reconstruction begins, which inputs had to be supplied, how much precision survives and how to find any differing records. The verification of a historical calculation does not endorse its scientific interpretation.

| Question | Scientific section | Measurement and result checks |
|---|---|---|
| Which nearby promoter or enhancer is best supported? | [29 Contacts, equidistant regions and P7 promoter capture](../../29_contacts/README.md) · [Zic1 and Zic4](../../29_contacts/zic.md) | [Region coordinates, partner assignments and RNA](29.md) |
| Which loops change after accounting for competing positions? | [30 Loop coordinates](../../30_loops/README.md) | [Original counts](30ab_vc_and_candidates.tsv) · [raw refits](30ce_native_and_refits.tsv) · [anchor tests](30ij_class_and_acetylation.tsv) · [release history](37y.md) |
| How were compartments, domains and overlaps defined? | [31 Overlap tests](../../31_panels/README.md) · [single-library to plot](../../31_panels/compartments.md) | [HOMER, ChIP and RNA inputs](31_models.md) · [panel releases](31q.md) · [older bidirectional comparisons](../../31_panels/historical/crosswise.md) |
| Which contact features predict gene-level responses? | [32 Promoter models](../../32_promoters/README.md) | [ABC links and controls](32.md) |
| Is normal compartment movement preserved? | [33 Compartment transitions](../../33_compartments/README.md) | [PC1 assignments and direction reversal](33.md) |
| Which chemical changes track regional contact shifts? | [34 Regional effects](../../34_regional/README.md) | [Samples, chromatin and RNA models](34.md) · [early H2A.Z sensitivity](identity.md) |
| How much does a preferred partner add to prediction? | [35 Partners](../../35_partners/README.md) | [Assigned bins, held-out predictions and residuals](35.md) |
| Can an independent developmental reference support the same pattern? | [36 Reference architecture](../../36_architecture/README.md) | [Public coverage, original boundary order and alternatives](36.md) · [earlier log checks](embedded.tsv) |
| Do external nuclear neighborhoods track the Bap1 response? | [37 Nuclear profiles](../../37_nuclear/README.md) | [Map counts, perturbations and history](37.md) · [independent checks](37y.md) |
| Within a gene, how much does the position matter? | [38 Follow Kirrel3](../../38_gene_contacts/README.md) · [gene viewer](../../38_gene_contacts/genes.html) | [Chemistry and selection](38.md) · [figures and interactive export](38_synthesis.md) |
| Are the competing contacts measured comparably? | [39 Independent partner checks](../../39_contact_reviews/README.md) | [Membership and alternative fits](39.md) |
| Which between-chromosome networks change? | [39 Polycomb networks](../../39_trans/README.md) · [enhancer windows](../../39_trans/zhao.md) | [Bias, thinning, selection, masks and figures](39_trans.md) · [Zhao windows and dilution](39w.md) |
| Can a slower trajectory explain the adult 5hmCG excess? | [89 Kinetics](../../89_kinetics/README.md) | [Assignments, transfer matrices, numerical checks and release corrections](89.md) |
| What do independent marker measurements establish about genotype? | [90 Genotype](../../90_genotype/README.md) | [Sequencing, DNA and read-pair checks](90.md) |
| What changes under mapping, quality and duplicate filters? | [91 Alignment](../../91_alignment/README.md) | [Mapped records, duplicate fractions and native DiffBind](91.md) |
| Where did the chromatin measurements and peak lists come from? | [92 Provenance](../../92_provenance/README.md) | [Support, origins and controls](92.md) · [Coordinate correction](92_coordinates.md) |
| Which additional measurements were independently rechecked? | [93 Independent reductions](../../93_rechecks/README.md) | [Source and sample checks](93.md) |
| How did the reported claims change? | [94q Claim checks](../../94_claims/README.md) | [Numerical and document versions](94.md) |
| Why do whole genes and their active positions change differently? | [97g Gene discussion](../../97_gene_discussion/README.md) | [Meeting statements, pool intervals and matched sites](97g.md) |
| Which meeting claims use the same contact population? | [97d Contact discussion](../../97_contact_discussion/README.md) | [Slide and note values, eligibility and changes](97d.md) |
| What does the non-CG evidence establish? | [66 Pilot and legacy studies](../../66_noncg/README.md) | [Raw input limits, CH, CA, GST and dose-response checks](66.md) |

## Embedded calculations

The [original document map](embedded_review.tsv) classifies the flagged code excerpts in this area, including historical versions. [Line and digest checks](embedded_lines.tsv) distinguish launch commands, package and path tests, study calculations and failed imports. The [extra numerical comparison](check_embedded_review.R) checks all seven printed DiffBind scenarios, 28 per-mate Cre totals, 15 nonempty placement groups and the eight older 4G summaries. [Fields](embedded_claims.tsv) · [Log](../../logs/contacts/check_embedded_review_1.log). [92a3](../../92_provenance/section_92a3_chr19_mates.R) counts each of the three embedded chromosome 19 retention rules directly from the indexed BAMs. The [separate synthetic and empirical checks](embedded.tsv) recover interrupted architecture and historical plot results.

## Where agreement stops

- **Missing raw data.** [36](36.md) has only a prefix of the streamed Dip-C archive and two CHD4 header probes. The six complete CHD4 files are absent. Missing raw libraries, earlier source HIC files and missing ABC exports are itemized in [37](37.md) and [32](32.md). [66](66.md) separates retained BigWig and fragment evidence from absent FASTQs, methylKit and Bismark extracts. Counting retained candidates alone cannot identify unknown misses.
- **Historical releases.** [The October TAD inputs](../../31_panels/README.md#what-survived-the-earlier-runs) cannot be recovered from the replacement beds by dropping two chromosomes. [The earlier mariner fit](31o.md) now reconstructs all 15 October target counts and all 51 surviving July target counts. The inferred exclusion rule is not uniquely identified. [Earlier directed comparisons](../../31_panels/historical/crosswise.md) also separate known memberships from inferred randomization choices. Some old plots and their unrounded inputs were overwritten. [31q](31q.md) and [38](38_synthesis.md) identify exact copies and the versions for which only logs survive.
- **Direction and selection.** [31](31_models.md) distinguishes label changes, chromosome masks, exact zeroes and the 110 absent domains. [33](33.md) recovers the reversed 4G direction. [39](39_trans.md) separates coverage, bias validity and the duplicated cis family in FitHiC2. [39w](39w.md) distinguishes the displacement and addition assumptions in the random-ligation scenario. The earlier [H2A.Z alternatives](identity.md) remain separate because the numerical fits cannot establish the physical labels.
- **Precision and randomization.** The [local map](coverage.tsv) separates numerical differences from missing inputs, version changes and deliberately regenerated draws. Inspect the linked table and log for each flagged comparison. For example, the original unseeded median-regression bootstrap in 66 cannot be paired draw for draw. All reported point estimates were tested separately.

## Integrity checks

From `research/R` run `Rscript verification/contacts/check_release.R` with mariner R. [The script](check_release.R) checks the numbered chapters against the [source inventory](../source_inventory.tsv) and the [broader reference record](../reference_files.tsv). The complete-study scope and selected roles from shared files are distinguished explicitly. The [assignment map](coverage.tsv) gives each calculation its own row. [The audit check](release_audits.tsv) also records sources already measured in other chapters. Each numerical analysis has its own scientific checks in the table above.

- [Release hashes](release_sources.tsv) verify every source byte against the original inventory. [Target locations](release_targets.tsv) check the section, result and evidence paths. [Status counts](release_status.tsv) count responsibilities, so a multi-role file can appear in several rows.
- [Current programs](release_programs.tsv) include numbered sections and the additional files that supply named calculations. Every numbered script has a successful execution log carrying its exact current SHA-256. The [imports](release_imports.tsv) map script-to-helper dependencies. Re-running this integrity check alone does not rerun the models.
- [Guide targets](release_links.tsv) cover local links to scripts, measurements, evidence and source material. [PDF checks](release_figures.tsv) record page counts and hashes. Individual plot comparisons appear in their study-specific evidence notes.
