# verification/chromatin/replay_29pr_original.R
# Does the preserved launch version reproduce the same early measurements?
# Unit    a file in a recorded source snapshot or an expected numerical output
# Inputs  29pr01–03 and 29pr09, EC2 study files, retained data and astra interpreter
# Outputs independent comparison records in verification/chromatin/early_protocol
# From research/R in mariner_env run
# Rscript verification/chromatin/replay_29pr_original.R
#
# The entry scripts and all their listed sources are copied without edits.
# Only their data directories and result destinations are redirected.
library(data.table)
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
python <- file.path(work, "environments/astra/bin/python")
study <- normalizePath("../investigations/polycomb")
original <- file.path(study, "results")
tables <- "29_protocol/tables"
temporary <- Sys.getenv("TMPDIR")
if (!nzchar(temporary)) stop("Set TMPDIR to private storage")
private <- tempfile("recovered_", tmpdir = temporary)
inputs <- file.path(private, "inputs")
retained <- file.path(private, "retained")
label <- Sys.getenv("BAP1_EARLY_CHECK", format(Sys.time(), "%Y%m%d_%H%M%S", tz = "UTC"))
stopifnot(grepl("^[0-9a-zA-Z_]+$", label))
out <- file.path("verification/chromatin/early_protocol", label)
if (!dir.create(out, recursive = TRUE)) stop("Supply a fresh comparison label")
stopifnot(dir.create(inputs, recursive = TRUE), dir.create(retained))
sha <- function(path) digest::digest(file = path, algo = "sha256")

# 1. Require the exact launch set in full, even for programs which may
# have been present without being imported. Do not fill gaps with newer
# files. The paired non-CG commands remain in the current-version replay.
jobs <- fread(file.path(tables, "early_tables.tsv"), na.strings = NULL)
stamps <- fread(file.path(tables, "launch_hashes.tsv.gz"))[label %in% jobs$command & (study | core)]
sources <- fread(file.path(tables, "expanded/launch_versions.tsv"))
stamps[sources, on = c("program", "sha", "study"), source := i.path]
eligibility <- stamps[, .(programs = .N, missing = sum(is.na(source)),
                          missing_entry = sum(direct & is.na(source))), by = label]
print(eligibility)
fwrite(eligibility, file.path(out, "source_support.tsv"), sep = "\t")
fwrite(stamps, file.path(out, "versions.tsv"), sep = "\t", na = "NA")

# 2. Keep retained inputs used by the target analyses in private
# directories too. This covers modules that initialize directories
# on import. The original source paths themselves remain untouched.
inventory <- fread(file.path(tables, "retained.tsv"))
required <- inventory[grepl("^(ub_|genes_).*parquet$|^(assigned|external_me3|count_positions)[.]parquet$", path) |
                      startsWith(path, "rings/k11_50_") | startsWith(path, "regional/") |
                      startsWith(path, "specificity/GSE223486_RNAseq_counts")]
for (folder in unique(c("raw_counts", dirname(required$path))))
  dir.create(file.path(retained, folder), recursive = TRUE, showWarnings = FALSE)
copied <- file.path(retained, required$path)
stopifnot(all(file.copy(file.path(work, "retained/polycomb", required$path), copied)),
          all(file.size(copied) == required$nbytes), all(Sys.chmod(copied, "0444")))
names_all <- list.files(original, all.files = TRUE, no.. = TRUE)
names_all <- names_all[!dir.exists(file.path(original, names_all))]
paths <- file.path(original, names_all)
stopifnot(all(file.copy(paths, inputs)), all(Sys.chmod(file.path(inputs, names_all), "0444")))
cat(length(copied), "retained inputs and", length(names_all), "result files staged in", basename(private), "\n")
fwrite(required, file.path(out, "supplied.tsv"), sep = "\t")
Sys.setenv(PYTHONDONTWRITEBYTECODE = "1", PYTHONNOUSERSITE = "1", RESEARCH = normalizePath(".."),
           WORK = work, REPOS = repos, PCWORK = retained, MARINER = file.path(work, "environments/mariner_env"),
           OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           NUMEXPR_NUM_THREADS = "1", POLARS_MAX_THREADS = "1")

# 3. For each version use a new program and result directory, with no
# historical output for that job present. Check the SHA of every source
# and the absence of the expected answers before invoking Python.
text_sha <- function(file) {
  if (!endsWith(file, ".gz")) return(sha(file))
  cmd <- paste("gzip -cd --", shQuote(file), "| sha256sum")
  row <- system2("bash", c("-o", "pipefail", "-c", shQuote(cmd)), stdout = TRUE)
  if (length(row) != 1 || !is.null(attr(row, "status"))) stop("Cannot read ", file)
  substr(row, 1L, 64L)
}
early_program <- function(name) {
  items <- jobs[command == name]
  files <- stamps[label == name]
  stopifnot(!anyNA(files$source), !anyDuplicated(files$program))
  folder <- file.path(private, name)
  result <- file.path(folder, "results")
  code <- file.path(folder, "code")
  stopifnot(dir.create(result, recursive = TRUE), dir.create(code))
  current <- file.path(code, files$program)
  stopifnot(all(file.copy(file.path(study, files$source), current)),
            all(vapply(current, sha, "") == files$sha))
  supplied <- setdiff(names_all, items$file)
  stopifnot(all(file.link(file.path(inputs, supplied), file.path(result, supplied))),
            !any(file.exists(file.path(result, items$file))))
  before <- file.mtime(file.path(result, supplied))
  program <- unique(items$script)
  entry <- file.path(code, program)
  stopifnot(length(entry) == 1L, unique(items$recorded_code) == sha(entry))
  args <- strsplit(unique(items$arguments), " ", fixed = TRUE)[[1]]
  Sys.setenv(PYTHONPATH = code, PC = folder)
  cat("Checking", name, program, args, "with", nrow(files), "verified files\n")
  logfile <- file.path(out, paste0(name, ".log"))
  status <- system2(python, c("-u", entry, args), stdout = logfile, stderr = logfile)
  if (status != 0) stop("Inspect ", logfile)
  stopifnot(setequal(list.files(result), names_all), identical(before, file.mtime(file.path(result, supplied))))
  comparison <- items[, .(command, script, recorded_code, file)]
  # The first ridge run is archived under screen_first. Its top-level
  # names were reused after removing two ill-defined model contrasts.
  comparison[, target := if (name == "ridge") file.path("screen_first", file) else file]
  comparison[, recorded := vapply(file.path(original, target), text_sha, "")]
  comparison[, top_level := vapply(file.path(original, file), text_sha, "")]
  comparison[, reproduced := vapply(file.path(result, file), text_sha, "")]
  comparison[, c("agrees", "matches_top_level") :=
               list(recorded == reproduced, top_level == reproduced)]
  fwrite(comparison, file.path(out, paste0("recovered_", name, ".tsv")), sep = "\t")
  cat(name, sum(comparison$agrees), "of", nrow(comparison), "outputs identical\n")
  comparison
}
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "2"))
fit <- parallel::mclapply(eligibility[missing == 0L, label], early_program,
                          mc.cores = workers, mc.preschedule = FALSE)
errors <- vapply(fit, inherits, TRUE, "try-error")
if (any(errors)) {
  print(fit[errors])
  stop("Review the affected calls")
}
all_files <- rbindlist(fit)
fwrite(all_files, file.path(out, "recovered.tsv"), sep = "\t")
stopifnot(all(all_files$agrees))
print(all_files[, .(outputs = .N, identical = sum(agrees)), by = command])
