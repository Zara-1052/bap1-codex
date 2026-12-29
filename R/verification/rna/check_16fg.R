# From research/R in cleave run   Rscript verification/rna/check_16fg.R
source("verification/rna/check_table.R")
out <- "16_external_rna/tables"
ref <- "../investigations/perturbation_rna/results"
checks <- list()
for (file in c("m11_selected_transcript_intervals.tsv.gz","m11_transcript_coverage_effects.tsv.gz",
               "m11_transcript_coverage_agreement.tsv")) {
  checks[[file]] <- compare_sheet(file.path(out,file),file.path(ref,file),file,signed = c("published","predicted"))
}
tracks <- read.delim(file.path(out,"track_sources.tsv"))
for (i in seq_len(nrow(tracks))) {
  row <- tracks[i, ]
  label <- paste0(row$kind,"_",row$label)
  folder <- if (row$kind == "gene") "coverage" else "coverage_transcript"
  path <- file.path(ref,folder,paste0(row$filename,".tsv.gz"))
  old <- data.table::fread(path,data.table = FALSE,nThread = 1)
  current <- readRDS(file.path("16_external_rna/coverage",paste0(label,".rds")))
  checks[[label]] <- compare_sheet(current,old,label,key = c("gene_id","feature"),
                                    exact = c("area","length","covered"))
}
write_checks(do.call(rbind,checks),"verification/rna/16fg.tsv")
