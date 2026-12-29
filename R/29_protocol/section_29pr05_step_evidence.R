# 29_protocol/section_29pr05_step_evidence.R
# Does every action in the final plan have evidence of execution?
# Unit    one requested step and the logs showing its completion or its limit
# Inputs  29pr02–04 execution records, 29e branch support, 29u, 29sh and 27d receipts
# Outputs completed-command examples and the separate evidence behind the 23 indirect matches
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr05_step_evidence.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source("29_protocol/command_words.R")
jobs <- read_history(file.path(out, "executions.tsv"))
plans <- read_history(file.path(out, "rebuild_audit.tsv"))
final <- plans[proposal == "rebuild_plan_final.txt"]
inventory <- fread(file.path(out, "retained.tsv"))
versions <- fread(file.path(out, "expanded/source_revisions.tsv"))
support <- fread("29_polycomb/tables/matching/branch_holdout_support.tsv", na.strings = "NA")
adult <- fread("29_raw/tables/adult_sources/raw_me3_summary.tsv")
technical <- fread("29_shipman/tables/ena_sources.tsv")
esc <- fread("27_esc/tables/sampling/conway_ev_integrity.tsv")
stopifnot(!anyDuplicated(final$step), !anyDuplicated(jobs$label))

# 1. The final plan treated the reserved-chromosome check as one call.
# Its original wrapper failed. Verify that each constituent action has
# a completion, preserving the specific model that could not be estimated.
held <- c("joint", "split", "scales", "genes", "count_check", "historic_units",
          "external", "branches", "forecast", "ridge", "tree", "contacts", "contacttest")
holdout <- paste0("holdout_reserved_", held)
holdout[held == "branches"] <- "holdout_branches_supported"
failure <- jobs[label %in% c("reserved", "holdout_reserved_branches")]
stopifnot(nrow(failure) == 2L, all(failure$state == "failed"))
missing <- support[!is.na(reason)]
print(missing)
stopifnot(nrow(missing) == 1L, missing$grouping == "me3_d", missing$mode == "context")
print(jobs[label %in% holdout, .(label, state)])

# 2. Sample completion is narrower than command completion. A first
# adult alignment survived an interrupted multi-sample job. The other
# seven were independently verified during later processing.
first <- adult[accession == "SRR37101551"]
raw <- readLines(file.path(logs, "raw_adult.log"))
stopifnot(nrow(first) == 1L, jobs[label == "raw_adult", state] == "without exit record",
          any(grepl("SRR37101551 alignment exit 0", raw, fixed = TRUE)),
          any(grepl(first$hash, raw, fixed = TRUE)),
          identical(inventory[path == "fragments/SRR37101551.parquet", sha256], first$hash))

# Two requests have earlier interfaces. The saved Shipman program ran
# just the metadata step. The Conway test also selected the two mates.
catalog <- versions[first_example == "shipman_ena.log", available]
stopifnot(length(catalog) == 1, nrow(technical) == 6L, !anyDuplicated(technical$accession),
          any(grepl("if __name__=='__main__':info()", readLines(file.path(original, catalog)), fixed = TRUE)))
chosen <- esc[run == "SRR13204623"]
pilot <- readLines(file.path(logs, "conway_selected_check.log"))
pilot <- grep("SRR13204623 selected hashes", pilot, value = TRUE)
stopifnot(nrow(chosen) == 1L, length(pilot) == 1L,
          grepl(chosen$selected_1, pilot, fixed = TRUE), grepl(chosen$selected_2, pilot, fixed = TRUE))

# 3. Document specific differences before finding any remaining implicit
# reference defaults. Use a list of completion labels per planned action
# to keep combined stages and independent retries visible.
evidence <- data.table(step = final$step, normalized = final$normalized,
                       status = ifelse(as.integer(final$successful) > 0, "direct", NA_character_),
                       exact_successes = as.integer(final$successful),
                       labels = final$example)
wrappers <- c(check_training_19_validate = "pooled",
              check_contacts_21_pif_validate = "pif_reserved",
              check_raw_adult_4_adult_stages = "adult_driver",
              check_activation_1_marker_stages = "ac_driver",
              check_activation_2_marker_stages = "k4_driver",
              check_parmar_11_marker_stages = "normal_marker_stages",
              check_me1_1_marker_stages = "me1_second_driver")
evidence[step %in% names(wrappers), c("status", "labels") := list("log_prefix", wrappers[step])]
evidence[step == "check_training_18_validate", c("status", "labels") :=
           list("individual_retry", paste(holdout, collapse = "|"))]
evidence[step == "check_raw_adult_2_public_me3", c("status", "labels") :=
           list("completed_sample", "raw_adult")]
evidence[step == "check_shipman_7_shipman_input", c("status", "labels") := list("earlier_cli", "shipman_ena")]
evidence[step == "check_conway_pilot_5_conway_reads", c("status", "labels") :=
           list("combined_stage", "conway_selected_check")]
evidence[step == "check_conway_pilot_14_conway_align", c("status", "labels") :=
           list("staged_workers", "esc_step_1|esc_step_5|conway_parallel_check")]
evidence[step == "check_conway_reads_1_conway_align", c("status", "labels") :=
           list("staged_workers", "esc_full_step_1|esc_full_step_12|esc_full_step_116|esc_capacity_check")]
evidence[step == "check_conway_pilot_9_conway_parallel_check", c("status", "labels") :=
           list("pinned_core", "conway_parallel_check")]
evidence[step == "check_conway_pilot_18_conway_parallel_full", c("status", "labels") :=
           list("pinned_core", "conway_parallel_unmasked")]
without_priority <- function(s) sub("^env POLYCOMB_NICE=0 ", "", s)
default_reference <- function(s) sub("^env CONWAY_REFERENCE=hard ", "", s)
ignore_pin <- function(s) sub("taskset -c [0-9]+ ", "", default_reference(s))
for (i in which(is.na(evidence$status))) {
  key <- default_reference(evidence$normalized[i])
  hits <- jobs[normalized == key & state == "completed"]
  if (!nrow(hits) || key == evidence$normalized[i]) stop("Unresolved action ", evidence$step[i])
  evidence[i, c("status", "labels") := list("hard_default", tail(hits$label, 1))]
}

# 4. Test exit lines and argument changes against the original logs.
# Different scheduling settings need not change a measured fragment.
# Only the first adult sample is supported inside a caller without exit.
links <- evidence[, .(label = strsplit(labels, "|", fixed = TRUE)[[1]]), by = .(step, status, normalized)]
links[jobs, on = "label", c("observed", "exit", "relative_path") :=
        list(i.normalized, i.exit, i.relative_path)]
stopifnot(!anyNA(links$relative_path))
last <- vapply(file.path(original, links$relative_path), function(path)
  tail(readLines(path, warn = FALSE), 1), "")
links[, completed := !is.na(exit) & exit == "0" & startsWith(last, "exit 0 at ")]
stopifnot(all(links$completed == (links$status != "completed_sample")),
          all(links[status == "direct", normalized == observed]),
          all(links[status == "hard_default", default_reference(normalized) == observed]),
          all(links[status == "log_prefix", sub(" [^ ]+$", "", normalized) ==
                       sub(" [^ ]+$", "", without_priority(observed))]),
          all(links[status == "pinned_core", ignore_pin(normalized) == ignore_pin(observed)]),
          all(links[status == "individual_retry", grepl(" holdout", observed, fixed = TRUE)]))
examples <- links[, .(examples = paste(relative_path, collapse = "|")), by = step]
evidence[examples, on = "step", examples := i.examples]
print(evidence[, .N, by = status])
fwrite(evidence[, !"labels"], file.path(out, "final_commands.tsv"), sep = "\t")
fwrite(links[status != "direct"], file.path(out, "indirect_matches.tsv"), sep = "\t", na = "NA")
cat(nrow(evidence), "steps and", nrow(links), "log references saved in", out, "\n")
