# From research/R in diffbind, with OPENBLAS_NUM_THREADS set before startup
# Rscript verification/rna/check_65gc07_threads.R
# A change in summation order can affect the fitted prior without
# changing individual Wald tests. Compare only the control-age case.
source("verification/rna/gst_checks.R")
x <- read4("release_agectrl.rds","verification/rna/iterations/gst/shrinkage_initial")
lab <- read_results("agectrl")
i <- match(peak_key(lab),peak_key(x$report))
stopifnot(!anyNA(i),!anyDuplicated(i))
threads <- as.integer(Sys.getenv("OPENBLAS_NUM_THREADS"))
set.seed(20261219L)
fit <- ashr::ash(x$fit$estimate,x$fit$uncertainty,mixcompdist="normal",method="shrink")
fitted <- fit$result$PosteriorMean[x$positions[i]]
gap <- abs(lab$Fold-fitted)
delta <- abs(fitted-x$report$Fold[i])
out <- data.frame(threads,n=length(gap),max_abs=max(gap),outside=sum(gap>1e-8+1e-8*abs(lab$Fold)),
     changed_sign=sum(sign(lab$Fold)!=sign(fitted)),changed_gt1=sum((abs(lab$Fold)>1)!=(abs(fitted)>1)),
     max_vs_single=max(delta),prior_max=max(abs(fit$fitted_g$pi-x$prior$pi)))
print(out)
write_precise(out,file.path(gst_checks,paste0("65gc07_threads_",threads,".tsv")))
print(sessionInfo())
