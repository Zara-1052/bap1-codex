# 29_protocol/section_29pr03_source_versions.R
# Can the launch files still be identified after the analysis was revised?
# Unit    one program version and exit class, then all recorded script files at launch
# Inputs  29pr01 inventories, 29pr02 launch records, original study logs and shared core
# Outputs historical revision register and a separate correction that also checks archived log copies
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr03_source_versions.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source("29_protocol/command_words.R")
files <- fread(file.path(out, "sync.tsv"))
headers <- fread(file.path(out, "launch_hashes.tsv.gz"))
jobs <- read_history(file.path(out, "executions.tsv"))
fixed_dir <- file.path(out, "expanded")
dir.create(fixed_dir, showWarnings = FALSE)
sha <- function(path) digest::digest(file = path, algo = "sha256")

# 1. Start with the same two source directories as the original
# audit. Entry scripts are the exact arguments in a job, distinct
# from other programs that merely shared its checksum header.
sources <- files[component %in% c("code", "earlier"), .(path, sha = sha256)]
direct <- headers[study == TRUE & direct == TRUE]
direct[jobs, on = "label", state := i.state]
direct[state == "without exit record", state := "interrupted"]
direct[, log_name := paste0(label, ".log")]
setorder(direct, log_name)
versions <- direct[, .(invocations = .N, first_example = log_name[1]), by = .(program, sha, state)]
setorder(versions, program, sha, state)
locate <- function(files, versions) {
  names <- files[, .(available = paste(path, collapse = "|")), by = sha]
  paths <- names[versions, on = "sha"]
  paths[, current := paste0("code/", program) %in% files$path &
                   sha == files$sha[match(paste0("code/", program), files$path)]]
  setcolorder(paths, c("program", "sha", "state", "invocations", "first_example", "available", "current"))
  paths
}
first <- locate(sources, versions)
print(first[, .(hashes = .N, launches = sum(invocations), absent = sum(is.na(available))), by = state])
print(first[program == "models.py", .(first_example, state, current, available)])
fwrite(first, file.path(out, "source_revisions.tsv"), sep = "\t", na = "NA")
fwrite(first[is.na(available)], file.path(out, "source_revisions_unavailable.tsv"), sep = "\t", na = "NA")

# 2. Check each separately hashed shared source. The common source
# records occur across all investigations, outside this study's code.
# The pilot printed two FASTQ hashes just after its source lines.
# Preserve them separately. Neither file was a shared source.
other <- headers[!study & !core]
fwrite(other, file.path(out, "adjacent_hashes.tsv"), sep = "\t")
headers <- headers[study | core]
core <- unique(headers[core == TRUE, .(name = program, observed_sha = sha)])
setorder(core, name, observed_sha)
core[, current_sha := vapply(file.path("../code/core", name), sha, "")]
core[, agrees := observed_sha == current_sha]
print(core[, .(name, agrees)])
fwrite(core, file.path(out, "common_sources.tsv"), sep = "\t")

# 3. The older audit omitted archived programs stored as .txt files
# with the logs. Include every original log file by digest, irrespective
# of extension. A filename alone does not establish a revision match.
paths <- sort(list.files(logs, recursive = TRUE, all.files = TRUE), method = "radix")
archive <- data.table(path = file.path("logs", paths),
                      sha = unname(vapply(file.path(logs, paths), sha, "")))
expanded <- locate(rbind(sources, archive), versions)
expanded[, recovered := is.na(first$available) & !is.na(available)]
print(expanded[recovered == TRUE, .(program, first_example, available)])
print(expanded[, .(rows = .N, newly_available = sum(recovered),
                   remaining = sum(is.na(available))), by = state])
fwrite(expanded, file.path(fixed_dir, "source_revisions.tsv"), sep = "\t", na = "NA")
fwrite(expanded[is.na(available)], file.path(fixed_dir, "still_missing.tsv"), sep = "\t", na = "NA")
fwrite(expanded[recovered == TRUE], file.path(fixed_dir, "recovered.tsv"), sep = "\t")

# 4. A recoverable entry script need not imply a recoverable historical
# context. Count *all* hashes in each header, without assuming that
# every contemporaneous source was imported by that calculation.
shared <- core[, .(path = file.path("../../code/core", name), sha = current_sha)]
catalog <- rbind(sources, archive, shared)
versions_seen <- unique(headers[, .(program, sha, study)])
versions_seen[catalog, on = "sha", path := i.path]
contexts <- headers[, .(label, program, sha, study, direct)]
contexts[versions_seen, on = c("program", "sha", "study"), available := !is.na(i.path)]
status <- contexts[, .(listed = .N, unavailable = sum(!available),
                       direct_missing = sum(direct & !available)), by = label]
print(status[, .(jobs = .N), by = .(source_set_present = unavailable == 0, entry_missing = direct_missing > 0)])
fwrite(versions_seen, file.path(fixed_dir, "launch_versions.tsv"), sep = "\t", na = "NA")
fwrite(status, file.path(fixed_dir, "launch_support.tsv"), sep = "\t")
cat(nrow(versions), "program-version and exit combinations saved in", out, "\n")
