# Rscript verification/chromatin/check_20b.R from research/R
# Exact row multisets including repeated endpoints, orientation and map quality.
# No numeric tolerance applies to integer counts or fragment fields.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
retained <- file.path(work, "retained")
pair_dir <- Sys.getenv("BAP1_PAIR_DIR", file.path(Sys.getenv("TMPDIR", tempdir()), "bap1_pairs"))
out <- "20_fragments/tables"
checks <- "verification/chromatin/paired"
dir.create(checks, recursive = TRUE, showWarnings = FALSE)
labs <- fread(file.path(out, "local_bams.tsv"))
jobs <- fread("../reviews/opus_audit/fix_rerun/results/jobs_all.txt", header = FALSE,
              col.names = c("bam", "library"))
focus <- Sys.getenv("BAP1_BAM_SAMPLES")
if (nzchar(focus)) labs <- labs[sample %in% strsplit(focus, ",", fixed = TRUE)[[1L]]]
stopifnot(nrow(labs) > 0L)

verify_records <- function(fresh, path, type) {
  archived <- as.data.table(read_parquet(path, names(fresh)))
  cols <- names(fresh)
  if (nrow(archived) != nrow(fresh)) stop("Count mismatch in ", path)
  setorderv(archived, cols)
  setorderv(fresh, cols)
  for (field in cols) {
    if (!all(fresh[[field]] == archived[[field]])) {
      i <- which(fresh[[field]] != archived[[field]])[1]
      print(rbind(fresh[i], archived[i]))
      stop("Mismatched ", field, " at sorted row ", i, " in ", path)
    }
  }
  data.table(version = type, reference = basename(path), rows = nrow(fresh),
             fields = paste(cols, collapse = ","), records_different = 0L,
             md5 = unname(tools::md5sum(path)))
}
verify_library <- function(meta) {
  name <- meta$sample
  path <- file.path(pair_dir, paste0(name, ".parquet"))
  fresh <- as.data.table(read_parquet(path))
  stopifnot(all(fresh$ch %in% 1:19), all(fresh$span > 0))
  paired <- file.path(retained, if (meta$assay %in% c("Ring1B","H3K27me3")) "polycomb/bam_fragments"
                      else "fragments/original", basename(path))
  checksums <- list()
  if (meta$assay != "H2AK119ub") {
    checksums$both <- verify_records(fresh[, .(ch, left, span, mapq, fwd_r1)], paired, "both_mates")
  }
  targets <- jobs[bam == meta$bam, library]
  if (length(targets)) {
    stopifnot(length(targets) == 1L)
    full <- fresh[span < 65535L, .(ch, left, span, mapq = q1, tlen_pos)]
    original <- full[tlen_pos == 1L, .(ch, left, span, mapq)]
    checksums$old <- verify_records(original, file.path(retained, "opus/fragments_halfpair_superseded", targets),
                                   "historical_positive_tlen")
    checksums$new <- verify_records(full, file.path(retained, "opus/fragments", targets), "corrected_all")
    # A second archived conversion of the same BAM was retained separately.
    # Examine it if present. The full and historical files are mandatory.
    audit <- file.path(work, "scratch/opus_audit/code_main/fragments_fixed", targets)
    if (file.exists(audit)) {
      checksums$audit <- verify_records(full, audit, "audit_copy")
    }
  }
  result <- rbindlist(checksums)
  result[, sample := name]
  result[, regenerated_md5 := unname(tools::md5sum(path))]
  fwrite(result, file.path(checks, paste0(name, ".tsv")), sep = "\t")
  cat(format(Sys.time()), name, nrow(fresh), paste(result$version, collapse = ", "), "all rows exact\n")
  result
}

verified <- rbindlist(lapply(seq_len(nrow(labs)), function(i) verify_library(labs[i])))
if (!nzchar(focus)) source("verification/chromatin/summarize_20b.R")
