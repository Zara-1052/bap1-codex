# From research/R in diffbind   Rscript verification/rna/check_65gc07_seeds.R
# Assess numerical variation in ashr while holding the DESeq2 fit fixed.
source("verification/rna/gst_checks.R")
seeds <- c(1L,2L,3L)
cat("ashr",as.character(packageVersion("ashr")),"mixsqp",as.character(packageVersion("mixsqp")),"\n")
print(getFromNamespace("tsvd","mixsqp"))
prior <- read4("release_agectrl.rds","verification/rna/iterations/gst/shrinkage_initial")
x <- prior
stopifnot(identical(x$fit$estimate,prior$fit$estimate),identical(x$fit$uncertainty,prior$fit$uncertainty))
lab <- read_results("agectrl")
source <- match(peak_key(lab),peak_key(x$report))
stopifnot(!anyNA(source),!anyDuplicated(source))
effect <- function(seed,exact=FALSE) {
  set.seed(seed)
  control <- if(exact) list(tol.svd=0) else list()
  raw <- .Random.seed
  fit <- ashr::ash(x$fit$estimate,x$fit$uncertainty,mixcompdist="normal",method="shrink",control=control)
  cat(seed,"truncated SVD permitted",!exact,"random state changed",!identical(raw,.Random.seed),"\n")
  fit$result$PosteriorMean[x$positions[source]]
}
comparison <- function(label,fold) {
  gap <- abs(fold-lab$Fold)
  first <- which(gap>1e-8+1e-8*abs(lab$Fold))
  j <- which.max(gap)
  data.frame(trial=label,n=length(gap),outside=length(first),max_abs=gap[j],
      first=first[1],worst=peak_key(lab[j,]),reference=lab$Fold[j],current=fold[j],
      changed_sign=sum(sign(lab$Fold)!=sign(fold)),changed_call=sum(lab$FDR<.05 & sign(lab$Fold)!=sign(fold)),
      changed_gt1=sum((abs(lab$Fold)>1)!=(abs(fold)>1)))
}
rows <- list(comparison("first unseeded",prior$report$Fold[source]),
             comparison("fixed 20261219",x$report$Fold[source]))
for (id in seeds) {
  rows[[length(rows)+1L]] <- comparison(paste("seed",id),effect(id))
  invisible(gc())
}
rows[[length(rows)+1L]] <- comparison("SVD disabled",effect(seeds[1],TRUE))
d <- do.call(rbind,rows)
print(d)
write_precise(d,file.path(gst_checks,"65gc07_seeds.tsv"))
