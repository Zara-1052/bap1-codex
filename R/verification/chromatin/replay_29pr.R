# verification/chromatin/replay_29pr.R
# Can the current source still produce all 48 early tables byte for byte?
# Unit    one original filename inside one of nine independent comparisons
# Inputs  29pr09, retained Polycomb inputs, reference programs and Python environment
# Outputs verification/chromatin/early_protocol, individual program logs, private copy in TMPDIR
# From research/R in mariner_env run
# Rscript verification/chromatin/replay_29pr.R
#
# Verification only. Independent scientific R calculations are linked in
# 29_protocol/tables/early_tables.tsv and its chapter guide.
library(data.table)
setDTthreads(1L)
project <- getwd()
study <- normalizePath("../investigations/polycomb")
research <- normalizePath("..")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
python <- file.path(work, "environments/astra/bin/python")
temporary <- Sys.getenv("TMPDIR")
if (!nzchar(temporary)) stop("Set TMPDIR to private storage")
copy <- tempfile("protocol_", tmpdir = temporary)
stage <- file.path(copy, "programs")
base <- file.path(copy, "original_inputs")
dir.create(stage, recursive = TRUE)
dir.create(base)
jobs <- fread("29_protocol/tables/early_tables.tsv", na.strings = NULL)
label <- Sys.getenv("BAP1_EARLY_CHECK", format(Sys.time(), "%Y%m%d_%H%M%S", tz = "UTC"))
stopifnot(grepl("^[0-9a-zA-Z_]+$", label))
destination <- file.path("verification/chromatin/early_protocol", label)
if (!dir.create(destination, recursive = TRUE)) stop("Supply a fresh label for the comparison")
cat("Independent private input copies", basename(copy), "tables and logs", destination, "\n")

# 1. Copy only the selected programs and dependencies. Redirect the
# common input location for the replacement 02b signal, and prevent
# three harmless import-time mkdir calls from touching shared storage.
core <- c("common", "measure", "regions", "track_catalog")
modules <- c("helpers", "anchors", "neighborhood", "screen", "models", "branches", "forecast",
             "k36split", "gene_units", "genes_link", "external_response", "joint", "regional_grid",
             "regional_measures", "events", "fragment_quant", "raw_stats", "age_scores",
             "age_interaction", "k36_six", "side_evidence", "specificity", "specificity_panel",
             "laas_windows", "gene_timing", "side_response", "window_rna", "side_noncg",
             "side_noncg_test", "count_validation")
files <- c(file.path(research, "code/core", paste0(core, ".py")),
           file.path(study, "code", paste0(modules, ".py")))
sha <- function(x) digest::digest(file = x, algo = "sha256")
stopifnot(all(file.copy(files, stage)), !anyDuplicated(basename(files)))
replace_one <- function(module, from, to) {
  path <- file.path(stage, paste0(module, ".py"))
  lines <- readLines(path)
  i <- which(lines == from)
  if (length(i) != 1) stop("Inspect import in ", module)
  lines[i] <- to
  writeLines(lines, path)
}
for (k in list(c("fragment_quant", "DEST"), c("specificity_panel", "FOLDER"), c("side_noncg", "OUTDIR")))
  replace_one(k[1], paste0(k[2], ".mkdir(exist_ok=True)"), paste0("assert ", k[2], ".is_dir()"))
replace_one("common", 'S = W / "retained/signal"', 'S = Path(os.environ["BAP1_BINS"])')
signatures <- data.table(file = basename(files), original = vapply(files, sha, ""),
                         isolated = vapply(file.path(stage, basename(files)), sha, ""))
stopifnot(all(jobs$current_code == signatures$isolated[match(jobs$script, signatures$file)]))
fwrite(signatures, file.path(destination, "source_hashes.tsv"), sep = "\t")
Sys.setenv(PYTHONDONTWRITEBYTECODE = "1", PYTHONNOUSERSITE = "1", PYTHONPATH = stage,
           OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           NUMEXPR_NUM_THREADS = "1", POLARS_MAX_THREADS = "1",
           RESEARCH = research, WORK = work, REPOS = repos, PCWORK = file.path(work, "retained/polycomb"),
           MARINER = file.path(work, "environments/mariner_env"))
stopifnot(dir.exists(Sys.getenv("BAP1_BINS")))

# 2. The original audit copied the top-level tables and removed each
# test's outputs from that copy. Here each job starts with its own view
# of private read-only input copies. It never has its expected answers.
original <- file.path(study, "results")
all_names <- list.files(original, all.files = TRUE, no.. = TRUE)
all_names <- all_names[!dir.exists(file.path(original, all_names))]
paths <- file.path(original, all_names)
stopifnot(!any(nzchar(Sys.readlink(paths))), all(file.copy(paths, base)))
inputs <- file.path(base, all_names)
stopifnot(all(file.size(inputs) == file.size(paths)), all(Sys.chmod(inputs, "0444")))
cat(length(inputs), "top-level files staged once,", sum(file.size(inputs)), "bytes\n")
setup <- function(name, outputs) {
  folder <- file.path(copy, name)
  result <- file.path(folder, "results")
  stopifnot(dir.create(result, recursive = TRUE))
  sources <- setdiff(all_names, outputs)
  stopifnot(all(file.link(file.path(base, sources), file.path(result, sources))),
            !any(file.exists(file.path(result, outputs))))
  folder
}

# 3. Compare the exact uncompressed bytes first. The historical fallback
# compared columns without reordering rows, allowed paired missingness
# and used 1e-9 + 1e-7 * abs(new) for numeric fields. That is a record
# of the old test, not the tolerance for independent R models.
text_hash <- function(path) {
  if (!endsWith(path, ".gz")) return(sha(path))
  cmd <- paste("gzip -cd --", shQuote(path), "| sha256sum")
  lines <- system2("bash", c("-o", "pipefail", "-c", shQuote(cmd)), stdout = TRUE)
  if (!is.null(attr(lines, "status")) || length(lines) != 1L) stop("Cannot decode ", path)
  substr(lines, 1, 64)
}
compare_output <- function(x, y) {
  a <- text_hash(x)
  b <- text_hash(y)
  verdict <- data.table(recorded = a, reproduced = b, status = "identical_text",
                        max_difference = 0, details = "")
  if (a == b) return(verdict)
  first <- fread(x, na.strings = c("NA", ""))
  second <- fread(y, na.strings = c("NA", ""))
  if (!setequal(names(first), names(second)) || nrow(first) != nrow(second)) {
    verdict[, c("status", "max_difference", "details") := list("structure_changed", NA_real_,
             sprintf("missing %s, added %s, rows %d to %d",
             paste(setdiff(names(first), names(second)), collapse = ","),
             paste(setdiff(names(second), names(first)), collapse = ","), nrow(first), nrow(second)))]
    return(verdict)
  }
  different <- character()
  worst <- 0
  for (field in names(first)) {
    before <- first[[field]]
    after <- second[[field]]
    if (identical(before, after)) next
    if (is.numeric(before) && is.numeric(after)) {
      finite <- is.finite(before) & is.finite(after)
      delta <- abs(as.numeric(before[finite]) - as.numeric(after[finite]))
      worst <- max(worst, delta)
      if (all(delta <= 1e-9 + 1e-7 * abs(after[finite])) &&
          identical(as.numeric(before[!finite]), as.numeric(after[!finite]))) next
    }
    different <- c(different, field)
  }
  verdict[, c("status", "max_difference", "details") :=
          list(if (length(different)) "different" else "same_within_tolerance",
               worst, paste(different, collapse = ","))]
  verdict
}

# 4. The private job has only its own result directory and the selected
# source copies. Log every call separately and check inputs after it.
one_job <- function(name) {
  files <- jobs[command == name]
  folder <- setup(name, files$file)
  result <- file.path(folder, "results")
  supplied <- list.files(result, full.names = TRUE)
  before <- file.mtime(supplied)
  script <- unique(files$script)
  args <- strsplit(unique(files$arguments), " ", fixed = TRUE)[[1]]
  logfile <- file.path(destination, paste0(name, ".log"))
  Sys.setenv(PC = folder)
  cat("Running", name, script, args, "\n")
  exit <- system2(python, c("-u", file.path(stage, script), args),
                  stdout = logfile, stderr = logfile)
  if (exit != 0L) stop("Original program returned ", exit, " in ", logfile)
  stopifnot(identical(list.files(result), sort(all_names)), identical(file.mtime(supplied), before))
  comparisons <- rbindlist(lapply(files$file, function(f)
    compare_output(file.path(original, f), file.path(result, f))))
  summary <- cbind(files[, .(command, script, recorded_code, current_code, file)], comparisons)
  fwrite(summary, file.path(destination, paste0("replay_", name, ".tsv")), sep = "\t", na = "NA")
  cat(name, sum(summary$status == "identical_text"), "of", nrow(summary), "outputs identical\n")
  if (any(summary$status %in% c("different", "structure_changed"))) stop("Review changes in ", name)
  summary
}
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "2"))
run <- parallel::mclapply(unique(jobs$command), one_job, mc.cores = workers, mc.preschedule = FALSE)
if (any(vapply(run, inherits, TRUE, "try-error"))) {
  print(run[vapply(run, inherits, TRUE, "try-error")])
  stop("Review each stopped comparison above")
}
summary <- rbindlist(run)
print(summary[, .(outputs = .N, identical = sum(status == "identical_text"),
                  largest_difference = max(max_difference)), by = command])
fwrite(summary, file.path(destination, "all_tables.tsv"), sep = "\t", na = "NA")
