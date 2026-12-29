# From research/R in mariner_env   Rscript verification/rna/check_62l.R
source("verification/rna/mixture_tables.R")
checks <- list(check62("laas_alignment.tsv"),check62("laas_levels.tsv"),
               check62("laas_chromosome_sums.tsv.gz"),check62("laas_summary.tsv",fitted=TRUE))
checks$model <- compare_sheet(read62("laas_chromosome_sums_model.tsv.gz"),
  read62("laas_chromosome_sums.tsv.gz",reference62),"developmental model boundary",atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/62l.tsv")
