# 29_protocol/section_29pr07_checkpoints.R
# Does a successful checkpoint prove that the target cohort was completed?
# Unit    one invocation in each repeated stage, with the measured profile as the final unit
# Inputs  29pr02 and 29pr04 commands, stage logs, paired and independent source receipts
# Outputs invocation-level status, stopping evidence and available sample keys
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr07_checkpoints.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source("29_protocol/command_words.R")
jobs <- read_history(file.path(out, "executions.tsv"))
actions <- read_history(file.path(out, "planned_calls.tsv"))
repeat_steps <- actions[proposal == "rebuild_plan_final.txt" & !is.na(repeat_rule)]
series <- data.table(
  name = c("adult", "prepare", "paired", "normal", "rna", "shipman", "depleted", "esc_pilot", "esc_full"),
  pattern = c("^chunk_[0-9]+$", "^mask_first_(archive|trim)$", "^mask_step_[0-9]+$",
              "^parmar_step_[0-9]+$", "^within_rna_(step_[0-9]+|collect)$",
              "^archive_step_[0-9]+$", "^depletion_(step_[0-9]+|restart)$",
              "^esc_step_[0-9]+$", "^esc_full_step_[0-9]+$"),
  step = c("check_raw_adult_3_one_chunk", "check_mask_design_9_mask_compare",
           "check_mask_reads_1_mask_compare", "check_parmar_9_parmar_align",
           "check_within_rna_2_within_rna_counts", "check_shipman_reads_4_shipman_archive",
           "check_shipman_reads_7_shipman_full", "check_conway_pilot_14_conway_align",
           "check_conway_reads_1_conway_align"))
stopifnot(setequal(repeat_steps$step, series$step))
series[repeat_steps, on = "step", repeat_rule := i.repeat_rule]

# 1. A zero exit can request another iteration. Keep the literal state
# marker before the terminal line, preserving failed and interrupted
# calls as distinct cases. A later deferral is not an extra accession.
checkpoints <- function(id) {
  family <- series[id]
  x <- jobs[grepl(family$pattern, label)]
  x[, name := family$name]
  x[, signal := NA_character_]
  x[state == "completed", signal := vapply(relative_path, function(path)
     tail(readLines(file.path(original, path), warn = FALSE), 2L)[1L], "")]
  x[, c("threads", "block_size") := lapply(c("--threads", "--portion"), function(s) {
    z <- grep(s, normalized, fixed = TRUE)
    value <- rep(NA_integer_, .N)
    value[z] <- as.integer(sub(paste0("^.*", s, " ([0-9]+).*"), "\\1", normalized[z]))
    value
  })]
  x[, .(name, label, started, ended, state, signal, normalized, threads, block_size)]
}
calls <- rbindlist(lapply(seq_len(nrow(series)), checkpoints))
print(calls[name == "prepare" | label %in% c("mask_step_91", "esc_full_step_123", "esc_full_step_124"),
            .(name, label, state, signal)])
codes <- c("more", "finished", "deferred at collection boundary")
if (any(!is.na(calls$signal) & !calls$signal %in% codes)) {
  print(calls[!is.na(signal) & !signal %in% codes])
  stop("Inspect unfamiliar checkpoint response")
}
fwrite(calls, file.path(out, "checkpoint_calls.tsv"), sep = "\t", na = "NA")

# 2. Ask the downstream measurements which subjects actually exist.
# The adult measurement includes two samples completed before the
# per-chunk loop. The depletion-control and pilot series have their
# own reference-specific endpoints and no extra biological samples.
adult <- fread("29_raw/tables/adult_sources/raw_me3_summary.tsv")
ready <- fread("29_visibility/tables/trim_receipts.tsv")
paired <- fread("29_visibility/tables/mapping_receipts.tsv")
normal <- fread("29_normal_reference/tables/alignment/parmar_complete.tsv")
rna <- fread("29_within_rna/tables/within_rna_validation.tsv")
depletion <- fread("29_shipman/tables/six_run_design.tsv")
esc <- fread("27_esc/tables/species/assignment_totals.tsv")
profile_ids <- list(adult = adult$accession, prepare = ready$run[1L], paired = paired$run,
                    normal = normal$accession, rna = rna$sample,
                    shipman = depletion[reference == "hard" & retained == TRUE, accession],
                    depleted = depletion[reference == "full" & retained == TRUE, accession],
                    esc_pilot = esc[reference == "hard", run], esc_full = esc[reference == "full", run])
profiles <- rbindlist(lapply(profile_ids, function(x) data.table(sample = x)), idcol = "name")
stopifnot(!anyDuplicated(profiles, by = c("name", "sample")))
fwrite(profiles, file.path(out, "checkpoint_profiles.tsv"), sep = "\t")

# 3. Four series reached a printed finish. The preparation test requested
# another call but the original work instead verified 5,000 pairs of the
# actual first sample. Keep that distinction when judging the transcript.
activity <- calls[, .(invocations = .N, completed = sum(state == "completed"),
                       failed = sum(state == "failed"), interrupted = sum(state == "without exit record"),
                       continued = sum(signal == "more", na.rm = TRUE),
                       finished = sum(signal == "finished", na.rm = TRUE),
                       deferred = sum(signal == "deferred at collection boundary", na.rm = TRUE),
                       last = tail(label, 1)), by = name]
activity[series, on = "name", c("step", "repeat_rule") := list(i.step, i.repeat_rule)]
activity[profiles[, .N, by = name], on = "name", measured := i.N]
activity[, evidence := fcase(
  finished > 0L, "reported finished", name == "prepare", "verified downstream, no final prepare call",
  name == "esc_pilot", "two pilot profiles", name == "esc_full", "deferred after last target",
  default = "stopped at named target")]
through <- activity[startsWith(repeat_rule, "Repeat through ")]
through[, accession := sub("Repeat through ", "", repeat_rule)]
stopifnot(!nrow(through[!profiles, on = c("name", accession = "sample")]))
print(activity[, .(name, invocations, completed, failed, interrupted, finished, measured, evidence)])
fwrite(activity, file.path(out, "checkpoint_support.tsv"), sep = "\t")
cat("Saved", nrow(calls), "checkpoint calls and separate per-series sample lists in", out, "\n")
