# 29_protocol/section_29pr06b_completed_inputs.R
# Which ten H3K27ac libraries had finished when the ESC pilot changed concurrency?
# Unit    one public H3K27ac file and one historical ESC pilot step
# Inputs  20a–20d sample records, fragment receipts, resumption status and 29pr02 calls
# Outputs sample and release evidence, pilot settings and the historical logic for alternative completion states
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr06b_completed_inputs.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
retained <- file.path(work, "retained/polycomb")
source("29_protocol/command_words.R")
manifest <- fread("20_fragments/tables/public_metadata.tsv", integer64 = "double")
counts <- fread("20_fragments/tables/public_depth.tsv")
jobs <- read_history(file.path(out, "executions.tsv"))
status <- "../logs/ac_resume_status.tsv"
records <- "../investigations/fragments/results"
sha <- function(path) digest::digest(file = path, algo = "sha256")
history <- readLines(status)
events <- fread(status, header = FALSE, col.names = c("time", "part", "process", "status"),
                colClasses = "character")
stopifnot(tail(events$status, 1) == "0")
released <- as.POSIXct(tail(events$time, 1), format = "%Y-%m-%d %H:%M:%S UTC", tz = "UTC")

# 1. Count all five mutants and five controls in the late acetylation
# panel. Check both the completed file and the accession record.
# Ten completed files are needed before the pilot uses the released slot.
samples <- manifest[startsWith(xml_title, "H3K27ac_late_"), .(run = run_accession, sample = public_name)]
stopifnot(nrow(samples) == 10L, !anyDuplicated(samples$run))
evidence <- rbindlist(lapply(samples$run, function(id) {
  proof <- file.path(records, paste0(id, "_complete.json"))
  receipt <- jsonlite::read_json(proof)
  data <- file.path(work, "retained/fragments", paste0(id, ".parquet"))
  observed <- counts[run == id]
  if (nrow(observed) != 1L || receipt$accession != id || receipt$label != samples[run == id, sample] ||
      receipt$autosomes <= 0 || receipt$autosomes != observed$autosomes ||
      receipt$bytes != file.size(data) || observed$sha256 != receipt$sha256) stop("Check ", id)
  data.table(run = id, label = receipt$label, autosomes = receipt$autosomes,
             bytes = file.size(data), parquet_sha = observed$sha256, proof_sha = sha(proof))
}))
print(evidence[, .(run, label, autosomes, bytes)])
fwrite(evidence, file.path(out, "acetylation_release.tsv"), sep = "\t")
fwrite(data.table(last = tail(history, 1), status_sha = sha(status)),
       file.path(out, "acetylation_status.tsv"), sep = "\t")

# 2. Reconstruct the rule only. These are historical scheduling choices,
# not changes to the current machine. The two other pending analyses
# were public adult H3K27me3 and the normal developmental reference.
worker_limit <- function(ac_complete, adult_pending, normal_pending) {
  prior <- ifelse(adult_pending | normal_pending, 1L, 3L)
  ifelse(ac_complete, ifelse(adult_pending & normal_pending, 3L, 4L), prior)
}
conditions <- CJ(ac_complete = c(FALSE, TRUE), adult_pending = c(FALSE, TRUE), normal_pending = c(FALSE, TRUE))
conditions[, threads := worker_limit(ac_complete, adult_pending, normal_pending)]
fwrite(conditions, file.path(out, "historical_thread_limits.tsv"), sep = "\t")

# 3. Use terminal acquisition steps for the adult and normal cohorts.
# An individual pilot step keeps the setting at its start, even if a
# different job completes during that invocation.
utc <- function(x) as.POSIXct(x, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
complete <- function(prefix) {
  calls <- jobs[startsWith(label, prefix) & state == "completed"]
  max(utc(calls$ended))
}
adult_finish <- complete("chunk_")
normal_finish <- complete("parmar_step_")
pilot <- jobs[grepl("^esc_step_[0-9]+$", label)]
pilot[, ac_complete := utc(started) >= released]
pilot[, adult_pending := utc(started) < adult_finish]
pilot[, normal_pending := utc(started) < normal_finish]
pilot[, recorded := as.integer(sub("^.*--threads ([0-9]+).*", "\\1", normalized))]
pilot[, predicted := worker_limit(ac_complete, adult_pending, normal_pending)]
print(pilot[, .(label, started, ac_complete, recorded, predicted)])
fwrite(pilot, file.path(out, "esc_pilot_settings.tsv"), sep = "\t")
cat("Historical limits and completion evidence saved in", out, "\n")
