# 29_protocol/section_29pr09_early_replay_sets.R
# Which early numerical tables could be checked after their source programs changed?
# Unit    one named output for each of nine recorded calculations
# Inputs  the early launch receipts and top-level original result filenames
# Outputs historical source hashes, arguments, filenames and R analysis locations
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr09_early_replay_sets.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
results <- file.path(original, "results")
code <- file.path(original, "code")
available <- list.files(results)
available <- available[!dir.exists(file.path(results, available))]

# 1. Each comparison specifies which outputs must be absent before a
# fresh run. Do not automatically add similarly named files from a later
# analysis. The remaining observations are supplied inputs to this test.
commands <- data.table(
  command = c("gene_timing", "side_response", "side_nonCG_analyze_pilot",
              "side_nonCG_analyze_combined", "branch_train", "k36scale_train",
              "forecast_overlap", "k36_split", "ridge"),
  script = c("gene_timing.py", "side_response.py", rep("side_noncg_test.py", 2),
             "branches.py", "count_validation.py", "forecast.py", "k36split.py", "models.py"),
  arguments = c("", "", "pilot", "combined", rep("training", 4), "training ridge"),
  n_expected = c(8L, 5L, 4L, 4L, 4L, 6L, 7L, 6L, 4L),
  analysis = c("29_gene_timing", "29_sides", "29_sides", "29_sides",
               "29_polycomb", "29_k36", "29_polycomb", "29_k36", "29_polycomb"),
  sections = c("29gt02–04", "29s01–03", "29s18–19", "29s18–19",
               "29e1–2", "29k15–16", "29e3–4", "29k13–14", "29d1–4"))
noncg_names <- function(set) paste0("side_noncg_", set, "_",
                                    c("effects.tsv", "libraries.tsv.gz", "centers.tsv", "central_libraries.tsv.gz"))
targets <- list(
  gene_timing = "timing_gene*",
  side_response = c("side_effects.tsv", "side_libraries.tsv.gz", "side_support.tsv.gz",
                    "side_weights.tsv.gz", "side_measures.tsv.gz"),
  side_nonCG_analyze_pilot = noncg_names("pilot"),
  side_nonCG_analyze_combined = noncg_names("combined"),
  branch_train = "branch_training_*",
  k36scale_train = c("k36scale_training*", "k36scale_genes_training*"),
  forecast_overlap = "forecast_training_main_*",
  k36_split = "k36_training_*",
  ridge = "training_active_ridge*")
print(commands[, .(command, script, n_expected, analysis, sections)])

# 2. Verify the argument sequence and identify the exact earlier program
# hash recorded at the start of each job. A successful exit does not
# imply that the later version remains byte-identical.
earlier_inputs <- function(job) {
  lines <- readLines(file.path(logs, paste0(job$command, ".log")))
  call <- strsplit(trimws(lines[3]), " +")[[1]]
  entry <- which(basename(call) == job$script)
  previous <- lines[endsWith(lines, paste0("/code/", job$script)) &
                    grepl("^[0-9a-f]{64}  ", lines)]
  stopifnot(length(entry) == 1L, call[1] == "run", startsWith(tail(lines, 1L), "exit 0 at "),
            paste(tail(call, length(call) - entry), collapse = " ") == job$arguments,
            length(previous) == 1L)
  patterns <- targets[[job$command]]
  names <- unlist(lapply(patterns, function(x) grep(glob2rx(x), available, value = TRUE)))
  if (length(names) != job$n_expected || anyDuplicated(names)) {
    print(names)
    stop("Check expected output set for ", job$command)
  }
  current <- digest::digest(file = file.path(code, job$script), algo = "sha256")
  data.table(command = job$command, script = job$script, arguments = job$arguments,
             recorded_code = substr(previous, 1, 64), current_code = current,
             file = sort(names, method = "radix"), analysis = job$analysis, sections = job$sections)
}
gene_files <- earlier_inputs(commands[command == "gene_timing"])
print(gene_files[, .(file, changed = recorded_code != current_code)])
all_files <- rbindlist(lapply(seq_len(nrow(commands)), function(i) earlier_inputs(commands[i])))
stopifnot(!anyDuplicated(all_files$file))
fwrite(all_files, file.path(out, "early_tables.tsv"), sep = "\t")
cat(nrow(all_files), "outputs in", uniqueN(all_files$command), "sets,",
    uniqueN(all_files[recorded_code != current_code, script]), "changed scripts. Saved in", out, "\n")
