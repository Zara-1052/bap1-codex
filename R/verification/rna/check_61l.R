# From research/R in mariner_env   Rscript verification/rna/check_61l.R
source("verification/rna/state_tables.R")
grids <- strsplit(Sys.getenv("ATAC_BOUNDS","main,sensitivity"),",")[[1]]
arms <- strsplit(Sys.getenv("ATAC_REFERENCE","F,M,both"),",")[[1]]
for (grid in grids) for (arm in arms) {
  suffix <- paste0(grid,"_",arm)
  names <- c("bounds","feasible","prediction_pairs",if (grid=="main") "shift","witness")
  checks <- lapply(paste0(names,"_",suffix,".tsv.gz"),check61,fitted=TRUE)
  write_checks(do.call(rbind,checks),paste0("verification/rna/61l_",suffix,".tsv"))
}
