# Rscript verification/contacts/check_66p12.R
# Exact read numbering, per-mate flags, matched positions, flank digests
# and counts. For removed FASTQs one can verify retained read pairs only.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
prior <- "../investigations/noncg"
candidate_cache <- Sys.getenv("NONCG_CANDIDATES", file.path(Sys.getenv("WORK", "/data2/codex/work"), "scratch/noncg/hits"))
private <- Sys.getenv("NONCG_READS", file.path(Sys.getenv("TMPDIR"), "noncg_read_pairs"))
variants <- c(corrected = "results", historical = "records/control_prescreen")
paths <- list.files(file.path(out, "control"), pattern = "[.]rds$", full.names = TRUE)
stopifnot(length(paths) == 21L)
checks <- list()
files <- records <- list()
for (path in paths) {
    id <- sub("[.]rds$", "", basename(path))
    x <- readRDS(path)
    files[[id]] <- x$source
    for (variant in names(variants)) {
        stem <- file.path(prior, variants[[variant]], "control", id)
        info <- fread(paste0(stem, ".summary.tsv"), integer64 = "double")
        fields <- if (x$origin == "retained_candidates") c("R1","R2","both","any") else names(info)
        tag <- paste(id, variant)
        checks[[paste(tag, "totals")]] <- check_columns(x[[variant]]$summary, info,
                    paste(tag, "totals"), fields = fields)
        checks[[paste(tag, "words")]] <- check_columns(x[[variant]]$matches, fread(paste0(stem, ".matches.tsv")),
                    paste(tag, "words"), "start")
        if (x$origin == "bam") {
            checks[[paste(tag, "mates")]] <- check_columns(x$mates[[variant]], fread(paste0(stem, ".mates.tsv")),
                        paste(tag, "mates"), "pair_num")
        }
    }
    if (x$origin == "bam") {
        # Compare sequences privately. Do not put either sequence in the log.
        saved <- fread(file.path(candidate_cache, paste0(id, ".tsv")), header = FALSE)
        fresh <- readRDS(file.path(private, paste0(id, ".rds")))
        stopifnot(all(saved$V1 == fresh$record), all(saved$V4 == fresh$read1), all(saved$V5 == fresh$read2))
    }
    records[[id]] <- data.table(sample = id, origin = x$origin, raw_pairs = x$corrected$summary$pairs,
       old_hits = x$historical$summary$any, corrected = x$corrected$summary$any,
       extra_words = sum(x$events$offset < 0L), windows = x$corrected$summary$valid_words,
       old_windows = x$historical$summary$valid_words)
}
support <- rbindlist(records)
write_precise(support, "verification/contacts/66p1_boundaries.tsv")
write_precise(rbindlist(files), "verification/contacts/66p1_sources.tsv")
print(support[, .(samples = .N, pairs = sum(raw_pairs), removed = sum(old_hits - corrected),
            cross_read_windows = sum(extra_words)), by = origin])
inputs <- fread("50_assay_controls/tables/clip_hashes.tsv")
checks$consensus <- check_columns(inputs, fread("../investigations/assay_qc/clip_hashes.tsv"),
                                 "evoC consensus", c("side","k"))
for (variant in names(variants)) {
    here <- if (variant == "corrected") "puc19_summary.tsv" else "puc19_summary_previous.tsv"
    estimates <- fread(file.path(out, here))
    previous <- fread(file.path(prior, variants[[variant]], "puc19_summary.tsv"))
    checks[[variant]] <- check_columns(estimates, previous, paste(variant, "support"), "sample")
}
keys <- list(puc19_matching_pairs.tsv = "start", puc19_fragments.tsv = c("sample","pair_num"),
             puc19_flank_hashes.tsv = c("sample","pair_num","side","length","sha256","reference"),
             puc19_flank_counts.tsv = c("assay","genotype","side","length","sha256","reference"))
for (file in names(keys)) {
    old <- fread(file.path(prior, "results", file))
    now <- fread(file.path(out, file))
    checks[[file]] <- check_columns(now, old, file, keys[[file]])
}
old <- fread(file.path(prior, "records/control_prescreen/puc19_flank_counts.tsv"))
checks$old <- check_columns(fread(file.path(out, "puc19_flank_counts.tsv")), old,
                            "previous flank counts", keys$puc19_flank_counts.tsv)
write_comparisons(checks, "66p12.tsv")
