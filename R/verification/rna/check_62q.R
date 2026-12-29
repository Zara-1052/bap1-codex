# From research/R in mariner_env after replay_62_draws.py   Rscript verification/rna/check_62q.R
source("verification/rna/mixture_tables.R")
folder <- Sys.getenv("DNA_MATCH_OUTPUT",out)
reference <- Sys.getenv("DNA_MATCH_REFERENCE","../reviews/integrated")
report <- Sys.getenv("DNA_MATCH_REPORT","verification/rna/62q.tsv")
draws <- read62("matched_draws.rds",folder)
old <- read_npz("verification/rna/62_draws.npz")$integrated
stopifnot(identical(dim(draws),dim(old)),all(draws==old))
cat(nrow(draws)-1L,"resamples, each chromosome multiplicity matched\n")
reg <- "../investigations/regulatory_dna/results"
main <- subset(read_parquet(file.path(reg,"gain_quadratic_main_weights.parquet")),contrast=="KR_vs_Ac")
other <- read62("upward_ub_weights.tsv.gz",reg)
other$case <- other$arm=="case"
other$mode <- "ub"
other$model <- "rise"
w <- read62("matched_weights.rds",folder)
old_weights <- rbind(main[names(w)],other[names(w)])
checks <- list(compare_sheet(w,old_weights,"matched membership",atol=1e-11,rtol=1e-11))
files <- c("matched_reference_levels.tsv","matched_reference_screens.tsv","matched_reference.tsv")
for (file in files) {
  checks[[file]] <- compare_sheet(read62(file,folder),read62(file,reference),file,
    atol=1e-12,rtol=5.01e-11,signed=c("mean","lo","hi","KR","Ac","Ac_minus_KR","excess"))
}
write_checks(do.call(rbind,checks),report)
