# Rscript verification/contacts/replay_38_failed.R
# Two archived Python invocations failed at table assembly or the final
# numerical assertion. Execute private copies to locate the first failed
# operation. The calculation and output checks are independent R sections.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
root <- normalizePath("../investigations/gene_contacts")
python <- Sys.getenv("RETICULATE_PYTHON")
scratch <- file.path(tempdir(), "prior", "research", "investigations", "gene_contacts")
code <- file.path(scratch, "code")
tables <- file.path(scratch, "results")
dir.create(code, recursive = TRUE)
dir.create(tables)
destination <- tempfile("38_replay_", tmpdir = normalizePath("logs/contacts"))
dir.create(destination)
# Only the observed input tables are copied. All writable targets resolve
# inside the temporary tree. Force one worker by invoking each assay alone.
dependencies <- c("inputs.py", "strength.py", "local_contrasts.py", "resolution.py",
                  "residuals.py", "rna.py", "similarity.py")
paths <- file.path(root, "code", dependencies)
stopifnot(all(file.copy(paths, code)))
inputs <- c("grid.parquet", "triples.parquet", "peak_contacts.parquet", "scale_input.parquet",
            "selection_pairs.parquet", "local_effects.tsv")
stopifnot(all(file.copy(file.path(root, "results", inputs), tables)))
old_summary <- file.path(code, "old_summary.py")
old_types <- file.path(code, "old_types.py")
stopifnot(file.copy(file.path(root, "logs", "missing_column.py.txt"), old_summary),
          file.copy(file.path(root, "logs", "qualification_types.py.txt"), old_types))
environment <- c(paste0("TMPDIR=", tempdir()), "PYTHONDONTWRITEBYTECODE=1",
    "OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1", "MKL_NUM_THREADS=1", "NUMEXPR_NUM_THREADS=1")
rerun <- function(script, args, label) {
    work <- setwd(scratch)
    on.exit(setwd(work))
    path <- file.path(destination, paste0("38_", label, ".log"))
    stopifnot(!file.exists(path))
    status <- system2(python, c("-B", "-u", script, args), env = environment, stdout = path, stderr = path)
    cat(label, status, "in", path, "\n")
    list(status = status, lines = readLines(path))
}
report <- list()
for (tag in c("grid", "peak")) for (assay in c("ice_area", "raw_area", "ice_one", "raw_one")) {
    label <- paste("old", tag, assay, sep = "_")
    run <- rerun(old_summary, c(tag, assay), label)
    failed <- assay != "ice_area"
    reason <- "18 columns passed, passed data had 17 columns"
    stopifnot((run$status != 0L) == failed)
    if (failed) stopifnot(any(grepl(reason, run$lines, fixed = TRUE)))
    report[[label]] <- data.table(label, status = run$status,
        error = if (failed) reason else "Primary ICE area has held-library records and assembled successfully.")
    if (!failed) {
        historical <- read_parquet(file.path(tempdir(), paste0(tag, "_", assay, "_0.parquet")))
        current <- fread(file.path(gene_table_dir, "estimates.tsv.gz"))[population == tag & assay == "ice_area"]
        checked <- check_columns(current, historical, label,
            c("selection", "condition", "target", "split"), tolerance = 1e-9,
            relative = 1e-11, exact = c("triples", "genes", "chromosomes"))
        write_precise(checked, file.path("verification/contacts", paste0("38_", label, ".tsv")))
        stopifnot(!any(checked$failures))
    }
}
legacy <- rerun(old_types, character(), "old_mixed_types")
stopifnot(legacy$status != 0L, any(grepl("ufunc 'isnan' not supported", legacy$lines, fixed = TRUE)))
report$types <- data.table(label = "old_mixed_types", status = legacy$status, error = "Comparison passed a mixed-type row to isnan.")
old <- fread(file.path(tables, "local_checks.tsv"))
current <- fread(file.path("38_gene_contacts/tables", "local_checks.tsv"))
checks <- check_columns(current, old, "written before the old type failure",
                         c("screen", "group", "feature"), tolerance = 1e-9, relative = 1e-11,
                         exact = c("positive", "negative", "genes"))
write_precise(rbindlist(report), "verification/contacts/38_older_invocations.tsv")
write_comparisons(list(checks), "38_older_local.tsv")
