# Which software was used?

> [Mac reading edition](../../../MAC.md) · [View this page in the book](../../../index.html#read/verification/core/infrastructure/README.md) · Run code on EC2. Laptop instructions assume the complete dataset.

Use the [execution notes](../../../documentation/execution.md) for the R sections. This comparison reads local metadata and recorded responses. It does not install packages, contact a service, run a preflight test or launch another investigation. The machine setup, authentication, permission tests, prompts, hooks and logging utilities in [the responsibility table](programs.tsv) do not select biological observations or fit models.

## R environments

All **1,513** [EC2 package records](R_versions.tsv) match by library location, package name, version and R build. The first historical inventory stopped because the Mariner prefix lacked DESeq2. The [first log](../../../../logs/analysis_versions.log) and [completed log](../../../../logs/analysis_versions_all.log) record the two different script hashes. The second queries separate installations. Use cleave for DESeq2 1.50.2 and tximport 1.38.2. The separate segmentation library supplies MethylSeekR 1.46.0.

The [earlier SDSC inventory](../../../../environments/mariner_env-packed/R-active.tsv) and [EC2 installation](../../../../environments/mariner_env-packed/ec2/R-active.tsv) differ at **11 of 119 active packages**. This reproduces the failed check documented in the [preflight notes](../../../../astra-bap1/setup/verification/preflight.md) at lines 1529–1546. [All 11](preflight_differences.tsv) agree with the saved Conda YAML and the EC2 versions found now. For instance, the source lists edgeR 4.4.2 and limma 3.62.2. The EC2 analysis used 4.4.0 and 3.62.1. The [full comparison](relocation.tsv) preserves the source discrepancy. The R checks compare to the EC2 calculations and cannot establish the estimates that would follow a refit on SDSC. The [verification code](R_versions.R) and [log](../../../logs/core/infrastructure_R_2.log) check the identity of the differences and their direction. The [initial equality test](../../../logs/core/infrastructure_R_1.log) preserves the mismatch.

## Python, archives and document rendering

| Environment | Python | Imported NumPy | Use |
|---|---|---|---|
| astra | 3.12.16 | 2.3.5 | General decoding and historical comparisons |
| evoc_strands | 3.12.16 | 1.26.4 | Zarr extraction tests |
| mariner_env | 3.13.5 | 2.4.1 | Earlier Chd4 matrix extraction and the synthesis reader |

[Interpreter probe](numpy_runtime.tsv) · [All distribution entries](distributions.tsv) · [Version comparison](python_versions.tsv). All 120 Python package entries and 247 Conda build records in the completed lists and document pins match. The original Astra list predates pip and packaging appearing as two more rows. The Mariner prefix has **two** NumPy metadata directories. The first reports 2.3.4. The module imported from that interpreter reports 2.4.1, as recorded by Conda. The saved checker in [check_python.py](../../../../astra-bap1/setup/environments/check_python.py) printed the distribution version. Its output alone cannot resolve which implementation ran in a past session. See [36k1](../../../36_architecture/section_36k1_chd4_maps.R) for the actual retained contact matrices. The R decoder path points to Astra Python.

[Software receipts](software_files.tsv) cover twelve archived environment files and six local segmentation package archives. The full former transport tarball is unavailable. The [installation test](packaging.tsv) contains 22 vendored Python modules, each identical to the retained wheel content and its distribution record. There is no BAP1 analysis in those modules.

## Historical records

- The [preparation trees](preparation.tsv) agree on all 175 files compared after omitting Finder metadata. All 26 [packaged reference inputs](source_bundle.tsv) match their recorded hashes. The earlier manuscript attachment's identity was unresolved when the July draft was archived. Equality to the packaged draft cannot establish that it was the missing attachment.
- For [13 saved consultations](consultations.tsv), the exact Markdown response can be recovered from the archived JSON. The older wrapper checked for a requested model key. Eight receipts include that key with zero output from that model. The later wrapper examines positive output counts. Four receipts have two contributing models. Neither presence in the metadata nor a review supplies independent measurements.
- The five staged [translation documents](../../../index.html#dir/documentation/assignment) agree with their archived reference versions. The operational launch configuration is outside the deliverable.

From research/R, use the astra interpreter with `-B verification/core/infrastructure/offline_check.py`, then `Rscript verification/core/infrastructure/R_versions.R`. [Code](offline_check.py) · [log](../../../logs/core/infrastructure_3.log) · [first relative path check](../../../logs/core/infrastructure_1.log) · [first package comparison](../../../logs/core/infrastructure_2.log). The first package comparison retained just the last NumPy distribution encountered. The current table keeps both, alongside the direct import probe.
