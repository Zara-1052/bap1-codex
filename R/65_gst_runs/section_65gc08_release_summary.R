# 65_gst_runs/section_65gc08_release_summary.R
# Does the displayed effect change any above-threshold direction?
# Unit    A release-specific DESeq2 report and its fitted coefficient.
# Inputs  65gc07 measured-depth reports. Only these three saved files are required.
# Outputs 65_gst_runs/tables/shrinkage.tsv and report_parameters.tsv.
# From research/R run
# Rscript 65_gst_runs/section_65gc08_release_summary.R

source("65_gst_runs/input_tables.R")
estimates <- parameters <- list()
for (table in c("aug","agectrl","agemut")) {
  x <- read_gst(paste0("release_",table,".rds"))
  stopifnot(x$summary$table==table,nrow(x$fit)==nrow(x$report))
  # The contrast remains young minus adult in the two age files.
  # Check the posterior signs on all rows and in the reported set.
  fit <- x$fit
  significant <- !is.na(fit$q) & fit$q<threshold
  print(table(MLE=sign(fit$estimate[significant]),posterior=sign(fit$fold[significant])))
  estimates[[table]] <- data.frame(x$summary,blas_threads=x$blas_threads)
  parameters[[table]] <- x$library
}
result <- do.call(rbind,estimates)
print(result)
write_precise(result,file.path(run_tables,"shrinkage.tsv"))
write_precise(do.call(rbind,parameters),file.path(run_tables,"report_parameters.tsv"))
cat("Saved the shrinkage and exposure summaries in",run_tables,"\n")
