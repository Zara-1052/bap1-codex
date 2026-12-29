# From research/R run   Rscript verification/rna/check_14a.R
source("verification/rna/check_table.R")
sheets <- c("perturbed_transcripts.tsv.gz","long_transcripts.tsv.gz")
observed <- "14_perturbations/tables"
reference <- "../investigations/nuclear/results"
checks <- do.call(rbind, lapply(sheets, function(file) {
  compare_sheet(file.path(observed, file), file.path(reference, file), file,
                exact = c("start","end","width","center","source_row"),
                hits = character(), signed = c("logFC","computed"))
}))
inputs <- read_check(file.path(observed, "panel_sources.tsv"))
refs <- read_check(file.path(reference, "panel_inputs.tsv"))
stopifnot(!anyDuplicated(inputs$path), all(refs$sha256[match(inputs$path, refs$path)] == inputs$sha256))
write_checks(checks, "verification/rna/14a.tsv")
