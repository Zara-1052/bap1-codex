# Executing the R sections

> **Full EC2 project record.** Paths, size and execution tests below describe the complete project. [Mac edition](../MAC.md) · [Open in the reader](../index.html#read/documentation/execution.md)

Open `research/R` as the working directory. Run the command printed in a section's header, or run its blocks interactively in a fresh R session. Use separate output copies for comparison if changing definitions. Analysis scripts read the inputs they specify and write their own outputs. Verification scripts also read the original record. The original [reproduction guide](../../REPRODUCE.md), [sample inventories](../../manifests) and [large product descriptions](../../manifests/retained_files.tsv) document the source tree.

[Software comparison](../verification/core/infrastructure/README.md) lists the interpreter versions, all 1,513 R package records, the eleven differences between SDSC and the installed EC2 prefix, and the two NumPy metadata records in Mariner. Use the EC2 versions for the historical numerical checks. The independent Astra Python decoder imports NumPy 2.3.5. Mariner Python imports 2.4.1 even though its default distribution record reports 2.3.4.

## EC2 settings for chapters 01–09

The shared calculations ran in the existing mariner R 4.4.2 prefix with limma 3.62.1 and edgeR 4.4.0. The decoder environment is the existing astra Python prefix. Use a fresh writable work directory outside the original research record for temporary data. The following is an example for a separate run. Choose an unused directory on the volume with adequate space. No packages are installed by these commands.

```bash
cd /data2/codex/research/R
export PATH=/data2/codex/work/environments/mariner_env/bin:$PATH
export RETICULATE_PYTHON=/data2/codex/work/environments/astra/bin/python
export TMPDIR=/data2/bap1-r/work/replay
mkdir -p "$TMPDIR"
export XDG_CACHE_HOME="$TMPDIR/cache"
export PYTHONDONTWRITEBYTECODE=1 JOBLIB_MULTIPROCESSING=0 UV_OFFLINE=1
export RETICULATE_USE_MANAGED_VENV=no
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export BAP1_BINS="$TMPDIR/signal" BAP1_FASTA_DIR="$TMPDIR/fasta"
export BAP1_WORKERS=3
Rscript 01_measurements/section_01a_libraries.R
```

Set these variables per run. `BAP1_BINS` holds the fresh 02b grids needed only to rerun integrations. `BAP1_FASTA_DIR` holds the fresh FASTA exports needed for the independent hash comparison. Without those settings both default to subdirectories of their producing chapter. The grids occupy about 11 GiB and the two FASTA exports about 5.2 GiB. Reserve space for the 04b index decodes too. Saved downstream outputs are fully materialized. No scratch file is needed to open them.

- The [format readers](../shared/formats.R) decode HDF5, Parquet, NumPy and BigWig files. They are used for compressed binary input and separately for comparisons. A few historical calculations use the old floating-point parser, random number generator or matrix routines explicitly so rounded inputs, assignments or numerical signs can be checked.
- [Interval functions](../shared/intervals.R) specify the overlap, site and partial-bin conventions. [Measurement functions](../shared/measurements.R) load the R objects and show where single precision was used in the historical panels. [Pool contrasts](../shared/pools.R) keep age, sex and batch ordering explicit.
- Large inputs live under `/data2/codex/repos`, `/data2/codex/work`, `/data2/rs_256`, `/data/rs_256`, `/media/rs_256` and the installed lab reference directories. The scripts expose editable locations at the top. See the [original input map](../../manifests/inputs.tsv) for provenance. Later chapters identify their own R versions and specialist tools.
- On a Mac the tables, RDS objects and PDFs can be read without EC2. Models using only those objects can run with the appropriate R packages, though numerical equality is established on EC2. Use one worker on systems without process forking. Rebuilding raw inputs requires the corresponding lab data, software and reference versions.
## Start locally or rebuild on EC2

The [tested local examples](../verification/core/reading/README.md) include the exact input lists and logs for 12 sections. For a first check, run `Rscript 88_maturation/section_88m18_portable_checks.R` from `research/R` with base R. The next example is `Rscript 79_same_sites/section_79h_laptop.R`. It needs data.table, digest, jsonlite and the two original strand ZIPs at their relative paths. Rebuilding BAM-, FASTA-, BigWig-, original workbook- or cluster-derived measurements still requires the recorded inputs. The [branch guides](../verification/README.md) identify the software used beyond chapters 01–09.

- **Raw material and software.** Start with the [data map](../../manifests/inputs.tsv), [original reproduction notes](../../REPRODUCE.md), [installed versions](../verification/core/infrastructure/README.md) and the relevant chapter. With lab inputs available, the EC2 chapters use tools such as Salmon, STAR, samtools, Bowtie2, DiffBind and cooler for native operations. Individual R sections show their settings and subsequent transformations. [The retained-tool list](../verification/tools.tsv) distinguishes reference readers, rendered documents and operational records. Do not run a historical launcher to read the analysis.
- **Regenerated temporary data.** [02b](../02_chromatin_signals/section_02b_signal_grid.R) produces the 50 bp grids. Before rerunning 21, choose a separate `BAP1_ARM_DIR` for the 21b files. See [21](../21_variant/REPLAY.md), [41–42 and 80–85](../verification/external/recovered_inputs.md) and [the 5 kb to 25 kb contact rebuild](../verification/contacts/restored.md) for the exact input order and original filenames that were retired. The [conditional path list](../verification/core/conditional_paths.tsv) explains why some branches have no file at their default location.
- **Software boundary.** A reticulate environment probe downloaded NumPy 2.6.0 into the private cache. No research data were uploaded. That copy did not enter the analysis. Use RETICULATE_PYTHON and the offline settings above. Historical branch comparisons can use other recorded prefixes. The tested Mac-sized examples were run on Linux. Local rendering, binary formats and numerical libraries on another platform may differ.
- **Historical references.** Two original Parquets under `investigations/discordance/results` are Git LFS pointers, `context_input.parquet` and `regional.parquet`. Checks against those specific originals use [local objects](../shared/retained_file.R) with the recorded size and hash. A transfer without those objects still includes the new R measurements and saved comparisons. Earlier Git objects are needed for fresh reconstruction of the older releases. No analysis in this project fetches a missing LFS object.

## Checking a returned copy

The R folder uses approximately **103 GiB** on disk. Keep the parent research folders in their relative locations. The file list `verification/contents.sha256` covers the files inside this R project except the list itself. From the R project root, the following standard-library command reads the listed files and reports missing, changed or additional files. It does not update the list. A reanalysis that replaces saved outputs will change this comparison.

```bash
python3 -B verification/core/file_inventory.py
```

An equivalent content check on a Mac is `shasum -a 256 -c verification/contents.sha256`. The [inventory code](../verification/core/file_inventory.py) rejects links and case or Unicode normalization collisions when recording the release. For this large tree the [first pass](../logs/core/release_read_1.log) read the largest stable files. The final pass reused a digest only when the file identity, length and nanosecond modification and change times still agreed. It read every other file and confirmed the final list and metadata. A separate new release in a fresh destination without a prior manifest can be recorded with `python3 -B -c 'from verification.core.file_inventory import record; record()'`. This form reads all bytes without a first-pass cache.

## Rebuilding the evidence index

From `research/R`, [combine.py](../verification/core/combine.py) reads the six study ledgers and the reference inventory, [build_index.R](../verification/core/build_index.R) writes the five views and offline map, and [check_map.py](../verification/core/check_map.py) verifies the map and its controls with local Firefox. Use astra for the Python checks. Set TMPDIR to a private writable location in `/data2/bap1-r` for checks that create isolated replays. Run these only on a working copy when changing a ledger.

```bash
python3 -B verification/core/combine.py
Rscript verification/core/build_index.R
Rscript verification/core/parse_sections.R
Rscript verification/core/file_calls.R
Rscript verification/core/conditional_paths.R
"$RETICULATE_PYTHON" -B verification/core/command_index.py
"$RETICULATE_PYTHON" -B verification/core/history/resolve.py
"$RETICULATE_PYTHON" -B verification/core/reading_paths.py
"$RETICULATE_PYTHON" -B verification/core/check_map.py
```

The [earlier-version record](../verification/core/history/README.md) explains the additional input checks for a new historical census. Neither static links nor a zero process exit replace the scientific comparisons. The [section map](../verification/sections.tsv) leads to the scripts, and [the ledger](../verification/coverage.tsv) leads to the original paths, observed results and evidence.
