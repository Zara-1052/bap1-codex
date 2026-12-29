# 16 · Earlier public RNA calculations

> [Mac reading edition](../../MAC.md) · [View this page in the book](../../index.html#read/verification/rna/16_records.md) · Run code on EC2. Laptop instructions assume the complete dataset.

The archived [checkpoint](../../../investigations/perturbation_rna/checkpoint.md) records a sequence of tests and pilot runs before the full models. This page distinguishes the artificial columns from the deposited RNA libraries. The [chapter](../../16_external_rna/README.md) explains the biological comparisons.

## What the retained reads can establish

[16c](../../16_external_rna/section_16c_exon_counts.R) and [16d](../../16_external_rna/section_16d_body_counts.R) use the count products and alignment summaries. [The log check](check_16_receipts.R) independently reads [371 decode records](16_decode_receipts.tsv), including 213 legacy ranges, 55 initial samples, eight single-stream records and 95 completed or reused summaries. These are repeated records for 44 libraries. Each matches the corresponding earlier measurement in the preserved STAR records. The four early accessions SRR39685810, SRR39685811, SRR39685816 and SRR39685817 have rounded Q30 fractions without saved whole-file integer numerators. No logged record restores the missing numerators. A 10,000-pair sample cannot determine the full value.

For all 26 FANS libraries the logged [pair totals](16_pair_receipts.tsv) equal sense plus opposite intronic counts. [266 body measures](16_body_receipts.tsv), including the pilot exon comparisons, agree with the independent sums from the retained products. The cross-filesystem move that interrupted the [body pilot](../../../investigations/perturbation_rna/logs/body_pilot.log) preceded later completion on the same SRR39685817. The counts from that library are 12,877,840 for body, 5,065,900 for the exon diagnostic and 6,435,794 plus 108,954 for the two intronic orientations. Alignment, base calling and original FASTQ identity remain outside these checks.

The earlier intronic analysis referred to `library_size_after_filter`. The actual body normalizations use `filtered_assigned_fragments`. Across [122 model and library records](16_depth_names.tsv) that count equals the sum over tested genes. The prior name is absent throughout. The mismatch was caught before estimation. [17h](../../17_introns/section_17h_external_gradients.R) reads the model library sizes directly. [Receipt checks](../../logs/rna/check_16_receipts.2.log).

## Why the first control assignment stopped

[16j2](../../16_external_rna/section_16j2_control_disagreement.R) recovers the Top1/Top2b stopping condition using the tables produced by 16e. [The verifier](check_16j2.R) checks all 144 membership decisions against the original pre-Slc8a1 versions and recomputes [nine comparisons](16j2.tsv) with separate eligibility, signs, likelihood-ratio calls and quasi-likelihood calls using the original model outputs. These summaries quantify the alternatives already fitted by the authors of the BAP1 investigation. The 14-gene assignment was a warning about sensitivity. No extra count model is implied for it. [Analysis log](../../logs/rna/16j2.1.log) · [Verification log](../../logs/rna/check_16j2.2.log).

## Programming tests

- [A counted 400-row example](../../index.html#dir/verification/rna/inputs/16_synthetic) survives under `$BAP1_WORK/scratch/perturbation_rna/synthetic_edgeR/results` on EC2. The two synthetic inputs were preserved here so the [refit](refit_16_training_counts.R) can run locally. The [reference check](check_16_training_counts.R) uses the EC2 directory for the older fits. The script verifies the input hashes and all four fitted R objects bit for bit, then compares [34 fields](16_synthetic.tsv) across [three tables](../../index.html#dir/verification/rna/16_synthetic). The two tests both call 30 of 400 genes at 1% FDR. The [directions · plain TSV](../../reading/tables/verification/rna/16_synthetic/synthetic_effects.tsv) are positive for rows 000–014 and negative for rows 015–029. The generator assigning simulated effects was not retained. [Refit log](../../logs/rna/16_synthetic.1.log) · [Verification log](../../logs/rna/check_16_synthetic.1.log).
- [The fingerprint test](check_16e_embedded.R) embeds the real published expression table in artificial columns. All 924 six-control subsets are considered. The correct columns have correlation 1. The [failed assertion](../../../investigations/perturbation_rna/logs/implementation_checks.log) concerned a different correlation. Across 773 genes the mean logCPM shift and published edgeR log fold change have [correlation 0.999346](16e_earlier_guard.tsv). They differ by as much as 0.2402 log2 units. The test now compares the recovered arithmetic shift with its actual input. It differs by at most 2.67 × 10⁻¹⁵. The later separate correlation requirement above 0.95 passes.
- For the [Welch test with shared controls](../../../investigations/perturbation_rna/logs/shared_control_implementation_check.log), only the sample sizes, estimate, degrees of freedom and endpoints survive. The [implied standard error and common weight](16_shared_record.tsv) verify the interval is centered and the common coefficient cancels. There is no saved score vector to regenerate that artificial estimate. [A separate check](check_17h_examples.R) derives cancellation and Satterthwaite variance from the actual six-by-six comparisons.
- A separate four-library demonstration used actual raw RNA counts. Its two controls and two Etv1 knockdowns are isolated under [implementation_check](../../index.html#dir/16_external_rna/stages/implementation_check). See [16k](../../16_external_rna/section_16k_count_models.R), [16m](../../16_external_rna/section_16m_unselected_genes.R) and [17h](../../17_introns/section_17h_external_gradients.R). No additional biological replicates enter any estimate.

From `research/R` the historical checks run in mariner_env after the indicated chapter outputs are present.

```sh
Rscript verification/rna/refit_16_training_counts.R
Rscript verification/rna/check_16_training_counts.R
Rscript verification/rna/check_16_receipts.R
Rscript 16_external_rna/section_16j2_control_disagreement.R
Rscript verification/rna/check_16j2.R
```
