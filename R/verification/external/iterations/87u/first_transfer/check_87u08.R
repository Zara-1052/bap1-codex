# Rscript verification/external/check_87u08.R
# An independent objective uses ordinary R powers and sums and the
# same bounded Brent minimizer. Relative convergence is about sqrt(eps).
# Allow 5e-8 on fitted p and 2e-7 on its log2 consequences. Require
# endpoints (including a uniform floor) and every training group exactly.
source("verification/external/limit_compare.R")
x <- readRDS(file.path(limit_tables,"training_sets.rds"))
previous <- read_npz(file.path(capture,"training.npz"))
checks <- list()
for (d in names(x)) {
  s <- x[[d]]
  checks[[d]] <- compare_tables(data.frame(row=s$rows-1L),data.frame(row=previous[[d]]),d)
  for (date in names(s$groups)) {
    key <- paste(d,s$age[date],date,sep="_")
    checks[[key]] <- compare_tables(data.frame(bin=s$groups[[date]]-1L),data.frame(bin=previous[[key]]),key)
  }
}
keys <- c("age","date","curve","clearance","fit")
a <- limits_table("training")
b <- read_parquet(file.path(capture,"training.parquet"))
stopifnot(all(a$parameter %in% c(0,1)==b$parameter %in% c(0,1)))
checks$fit <- check_profile("training",keys,atol=5e-8)
checks$pred <- check_profile("transfer",c(keys,"target"),atol=2e-7)
checks$summary <- check_profile("transfer_summary",c(setdiff(keys,"date"),"target"),atol=2e-7)
save_comparison(do.call(rbind,checks),"verification/external/87u08.tsv")
