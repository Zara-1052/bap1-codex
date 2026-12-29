# From research/R   Rscript verification/rna/check_62i.R
source("verification/rna/mixture_tables.R")
files <- c("threshold.tsv","global_depth.tsv","depth_contrasts.tsv","depth_by_pool.tsv")
checks <- lapply(files,check62)
table <- read62("depth_checks.tsv")
stopifnot(sum(table$windows)==131550L,max(table$max_site_error,table$max_pooled_error)<5e-6)
write_checks(do.call(rbind,checks),"verification/rna/62i.tsv")
