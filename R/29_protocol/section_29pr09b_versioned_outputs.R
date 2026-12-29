# 29_protocol/section_29pr09b_versioned_outputs.R
# Which version of the ridge model is being compared when two releases reuse a filename?
# Unit    one early numerical table, with the named source launch and release
# Inputs  29pr03 recovered versions, 29pr09 filenames, 29d2 and 29d5 model definitions and differences
# Outputs version-aware replay targets, missing launch sources and the affected ridge models
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr09b_versioned_outputs.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source("29_protocol/command_words.R")
jobs <- read_history(file.path(out, "executions.tsv"))
tables <- fread(file.path(out, "early_tables.tsv"))
inputs <- fread(file.path(out, "launch_hashes.tsv.gz"))
versions <- fread(file.path(out, "expanded/launch_versions.tsv"))
files <- fread(file.path(out, "sync.tsv"))
prediction <- "29_polycomb/tables/prediction"
omissions <- fread(file.path(prediction, "omitted_comparisons.tsv"))
increments <- fread(file.path(prediction, "historical_changes.tsv"))
before <- fread(file.path(prediction, "first_variables.tsv"))
after <- fread(file.path(prediction, "ridge_variables.tsv"))

# 1. Match every recorded launch checksum, irrespective of whether the
# corresponding program was imported. Identify gaps explicitly.
early <- inputs[label %in% tables$command & (study | core)]
early[versions, on = c("program", "sha", "study"), source := i.path]
missing <- early[is.na(source)]
print(missing[, .(label, program, direct)])
fwrite(missing, file.path(out, "early_missing.tsv"), sep = "\t")
support <- early[, .(listed = .N, absent = sum(is.na(source)), complete = !anyNA(source)), by = label]
tables[support, on = c(command = "label"), c("listed", "absent", "complete") :=
                 list(i.listed, i.absent, i.complete)]

# 2. The first training ridge tables were preserved separately. The
# second run used identical arguments but a revised program. Audit
# each against the matching directory, including all prediction traces.
ridge <- jobs[label %in% c("ridge", "ridge_reduced")]
stopifnot(nrow(ridge) == 2L, uniqueN(ridge$normalized) == 1L,
          all(ridge$state == "completed"), ridge$started[1] < ridge$started[2])
print(ridge[, .(label, started, ended, normalized)])
tables[, current_path := file.path("results", file)]
tables[, original_path := fifelse(command == "ridge", file.path("results/screen_first", file), current_path)]
tables[complete == FALSE, original_path := NA_character_]
tables[, same_container := files$sha256[match(current_path, files$path)] ==
                          files$sha256[match(original_path, files$path)]]
print(tables[, .(files = .N, early_source_available = all(complete),
                 same_location = sum(current_path == original_path)), by = command])
fwrite(tables, file.path(out, "early_targets.tsv"), sep = "\t", na = "NA")

# 3. What changed in the predictions? The absent feature k27me1_m
# never entered the full model. The first removal label therefore
# repeated the full fit. The second removed nine of ten requested
# features. Both were retired after the first screen.
models <- before[!after, on = "model"]
stopifnot(setequal(unique(models$model), omissions$model), !nrow(after[!before, on = "model"]))
differences <- merge(increments, omissions, by = "model", all = TRUE)
print(differences[outcome == "me3_d",
                  .(model, absent, unchanged, full_features, nf, full_q2, q2, apparent_increment)])
fwrite(differences, file.path(out, "ridge_release_changes.tsv"), sep = "\t")
cat(uniqueN(before$model), "ridge specifications before,", uniqueN(after$model),
    "after revision. Saved release targets in", out, "\n")
