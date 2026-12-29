# From research/R in mariner_env   Rscript verification/rna/check_62g.R
source("verification/rna/mixture_tables.R")
checks <- list(check62("nucleus_measurements.tsv.gz"),check62("nucleus_scores.tsv"),
               check62("nucleus_summary.tsv"),check62("nucleus_crosscheck.tsv",fitted=TRUE))
checks$boundary <- compare_sheet(read62("nucleus_measurements_model.tsv.gz"),
  read62("nucleus_measurements.tsv.gz",reference62),"cell boundary",atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/62g.tsv")
