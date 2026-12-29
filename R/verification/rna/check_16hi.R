# From research/R in cleave run   Rscript verification/rna/check_16hi.R
source("verification/rna/check_table.R")
out <- "16_external_rna/tables"
ref <- "../investigations/perturbation_rna/results"
checks <- list()
pairs <- read.delim(file.path(out,"coverage_offsets.tsv"))
for (pair in pairs$pair) {
  file <- paste0("coverage_",pair,".tsv.gz")
  cat(file,"\n")
  current <- data.table::fread(file.path(out,file),data.table = FALSE,nThread = 1)
  old <- data.table::fread(file.path(ref,file),data.table = FALSE,nThread = 1)
  signs <- grep("^(lfc_|intronic_gradient|body_gradient)",names(old),value = TRUE)
  checks[[file]] <- compare_sheet(current,old,file,key = "gene_id",signed = signs)
}
for (label in c("published_concordance","intronic_gradients","length_expression_bins","bap1_correlations",
                "trap_brd4_published_agreement","trap_normal_published_agreement")) {
  file <- paste0("coverage_",label,".tsv")
  checks[[file]] <- compare_sheet(file.path(out,file),file.path(ref,file),file)
}
for (stage in c("","stages/fans_confirmed","stages/TRAP_KD")) {
  fields <- c("measure","population","normalization","size")
  for (file in c("control_panel_candidates.tsv.gz","control_panel_ranks.tsv")) {
    keys <- c(fields,if (grepl("ranks",file)) c("objective","rank") else "controls")
    label <- paste(stage,file)
    observed <- if (grepl("candidates",file)) "control_panel_candidates_historical.tsv.gz" else file
    checks[[label]] <- compare_sheet(file.path(out,observed),file.path(ref,stage,file),label,key = keys)
  }
}
# Exactly 20 undefined self-comparison correlations. Verify all remaining
# estimates plus their corrected top-ten rankings against the archive.
x <- read_check(file.path(out,"control_panel_candidates.tsv.gz"))
y <- read_check(file.path(ref,"control_panel_candidates.tsv.gz"))
same <- x$reps == "1;2;3;4;5;6"
stopifnot(sum(same) == 20L,identical(is.na(x$control_ratio_r),same),!anyNA(y$control_ratio_r))
y$control_ratio_r[same] <- NA_character_
checks[["corrected_candidates"]] <- compare_sheet(x,y,"corrected_candidates")
write_checks(do.call(rbind,checks),"verification/rna/16hi.tsv")
