# 29_protocol/section_29pr04_recorded_plans.R
# How closely do the five recorded instructions track actual completed analyses?
# Unit    one numbered action in a dated command list
# Inputs  five original plan transcripts and 29pr02 execution records
# Outputs plan actions, normalized commands, step multiplicities, retries and examples
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr04_recorded_plans.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source("29_protocol/command_words.R")
jobs <- read_history(file.path(out, "executions.tsv"))
plans <- list.files(logs, pattern = "^rebuild_plan_.*[.]txt$", full.names = TRUE)
plans <- sort(plans, method = "radix")

# 1. A step number indexes a command within one phase. A repeat marker
# is a stopping rule for acquisition, not an additional analysis. Keep
# both the literal printed command and a path-independent version.
list_actions <- function(path) {
  text <- readLines(path)
  i <- grep("^check_[A-Za-z0-9_]+ .+", text)
  name <- sub(" .*", "", text[i])
  cmd <- sub("^[^ ]+ ", "", text[i])
  after <- c(text, "")[i + 1L]
  rule <- ifelse(grepl("^ +Repeat ", after), trimws(after), NA_character_)
  phase <- sub("^check_(.+?)_[0-9]+_.*", "\\1", name, perl = TRUE)
  sequence <- as.integer(sub("^check_.+?_([0-9]+)_.*", "\\1", name, perl = TRUE))
  result <- data.table(proposal = basename(path), ordinal = seq_along(i), phase, sequence, step = name,
                       command = trimws(cmd), normalized = vapply(cmd, normalize_command, ""),
                       repeat_rule = rule)
  if (anyDuplicated(result$step) || !all(result[, sequence == seq_len(.N), by = phase]$V1))
    stop("Inspect step numbering in ", path)
  result
}
actions <- rbindlist(lapply(plans, list_actions))
print(actions[proposal == "rebuild_plan_final.txt" & !is.na(repeat_rule), .(phase, step, repeat_rule)])
fwrite(actions, file.path(out, "planned_calls.tsv"), sep = "\t", na = "NA")

# 2. The two ridge releases have the same invocation. Follow them in
# time order. Only the last completion was selected as an example by
# the historical ledger. See 29pr09b for their different result paths.
ridge <- jobs[normalized == "$PY -u $PC/code/models.py training ridge"]
print(ridge[, .(label, started, ended, state)])
stats <- jobs[, .(observed = .N, successful = sum(state == "completed"),
                  example = if (any(state == "completed")) tail(label[state == "completed"], 1)
                            else NA_character_), by = normalized]
audit <- actions[, .(proposal, step, normalized)]
audit[stats, on = "normalized", c("observed", "successful", "example") :=
          list(i.observed, i.successful, i.example)]
audit[is.na(observed), c("observed", "successful") := list(0L, 0L)]
summary <- audit[, .(steps = .N, direct = sum(successful > 0L), unmatched = sum(successful == 0L),
                    repeated = sum(successful > 1L)), by = proposal]
print(summary)
fwrite(audit, file.path(out, "rebuild_audit.tsv"), sep = "\t", na = "NA")
fwrite(summary, file.path(out, "plan_totals.tsv"), sep = "\t")

# 3. The number of exact command matches cannot identify whether a
# series completed. The final stage-specific receipts are checked next.
print(audit[proposal == "rebuild_plan_final.txt" & successful == 0L, .(step, observed)])
cat(nrow(actions), "planned calls in", length(plans), "transcripts. Saved in", out, "\n")
