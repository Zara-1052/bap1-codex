# Rscript verification/external/check_87t11.R
source("verification/external/timing_compare.R")
tag <- c("filter","analysis","estimator")
trials <- file.path(first,"estimates")
draws <- load_history("draws")
digest <- read_tsv(file.path(resampled,"draws.tsv"))
historical <- digest[!endsWith(digest$series,"_compression"),]
tests <- list()
tests$indices <- compare_tables(ac_table("draws"),historical,"all PCG64 index streams")
for (k in names(draws)) {
  raw_draws <- read_npy(file.path(resampled,paste0(k,".npy")))
  fresh <- draws[[k]]
  stopifnot(identical(dim(fresh),dim(raw_draws)),all(sign(fresh)==sign(raw_draws)))
  colnames(raw_draws) <- colnames(fresh)
  tests[[k]] <- compare_tables(as.data.frame(fresh),as.data.frame(raw_draws),k,
                                numeric_fields=colnames(fresh),atol=2e-12)
}
tests$library <- compare_timing("library_bootstrap",resampled,trials,c(tag,"scheme","term"),exact="frac_same_sign")
tests$sites <- compare_timing("site_resampling",resampled,trials,c(tag,"term"))
cat("Total compared draw results",sum(lengths(draws)),"across",nrow(historical),"random streams\n")
save_comparison(do.call(rbind,tests),"verification/external/87t11.tsv")
