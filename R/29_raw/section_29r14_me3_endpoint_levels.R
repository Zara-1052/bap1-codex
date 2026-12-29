# 29_raw/section_29r14_me3_endpoint_levels.R
# Is the mutant H3K27me3 signal above or below an independent positive benchmark?
# Unit    an active 4,001 bp interval with a fitted mutant mean relative to its reference
# Inputs  29r10–12 active counts, reference medians and control thresholds
# Outputs 29_raw/tables/precision/ fitted levels, relative thresholds, FDR and likelihood diagnostics
# From research/R in mariner_env run
# Rscript 29_raw/section_29r14_me3_endpoint_levels.R

suppressPackageStartupMessages(library(edgeR))
library(data.table)
setDTthreads(1L)
source("29_raw/me3_change.R")
out <- raw_space
ages <- strsplit(Sys.getenv("BAP1_ME3_AGE","early,adult"),",",fixed=TRUE)[[1L]]
stopifnot(all(ages %in% age_sets))
rules <- data.table(reference=c("primary","primary","primary","disjoint"),prob=c(.05,.10,.25,.10))

# 29r14.1  Set the expectation separately for each library ----
# This model compares the mutant level to a positive benchmark,
# independently of the control-to-mutant test. It has separate
# coefficients for the two genotypes and no collection terms.
fit_endpoint <- function(y,s,mode,calibration,benchmark,prob) {
  cuts <- calibration$thresholds
  level_cut <- cuts[reference==benchmark & quantile==prob,cutoff]
  stopifnot(length(level_cut)==1L,level_cut>0)
  offset_field <- if (benchmark=="primary") "median_ref" else "median_disjoint"
  reference <- calibration$scales[[offset_field]]
  expected <- reference*level_cut
  x <- cbind(ctrl=as.numeric(s$condition=="ctrl"),mut=as.numeric(s$condition=="mut"))
  rownames(x) <- s$key
  keep <- rowSums(y)>=15L
  observed <- y[keep,,drop=FALSE]
  fit <- glmQLFit(observed,design=x,offset=log(expected),legacy=FALSE,robust=TRUE)
  test <- glmQLFTest(fit,coef="mut")
  stopifnot(identical(rownames(test$table),rownames(observed)))

  # 29r14.2  Recompute the likelihood ratio for the mutant libraries ----
  # Under the null, the multiplier of each reference expectation
  # is one. Dropping the mutant column fixes it there. Control
  # likelihood contributions are unchanged between the models.
  mutant <- s$condition=="mut"
  null <- matrix(rep(expected[mutant],each=nrow(observed)),nrow(observed))
  fitted <- fit$fitted.values[,mutant]
  dispersion <- fit$dispersion/fit$average.ql.dispersion
  stopifnot(length(dispersion)==1L,dispersion>=0)
  log_probability <- function(mu) {
    if (dispersion==0) return(dpois(observed[,mutant],lambda=mu,log=TRUE))
    dnbinom(observed[,mutant],mu=mu,size=1/dispersion,log=TRUE)
  }
  likelihood_ratio <- 2*rowSums(log_probability(fitted)-log_probability(null))
  relative_error <- abs(likelihood_ratio-test$table$F*fit$s2.post)/(1+abs(likelihood_ratio))
  if (max(relative_error)>=.001) stop("Likelihood check failed for ",rownames(observed)[which.max(relative_error)])

  # 29r14.3  Convert the fitted multiplier back to reference units ----
  # Set a truly empty mutant arm to zero. The estimated level can
  # be small even where the separate test of change gives a gain.
  level <- exp(fit$unshrunk.coefficients[,"mut"])*level_cut
  level[rowSums(observed[,mutant])==0L] <- 0
  check <- sweep(fitted,2L,reference[mutant],"/")
  stopifnot(max(abs(check-level))<1e-6)
  p <- test$table$PValue
  meta <- data.table(stage=s$stage[1L],mode,reference=benchmark,quantile=prob,cutoff=level_cut)
  result <- data.table(landmark=rownames(observed),level=level,p=p,FDR=p.adjust(p,method="BH",n=nrow(y)))
  audit <- data.table(n_total=nrow(y),max_lr_error=max(relative_error),
        below=sum(level<level_cut & result$FDR<.05),above=sum(level>level_cut & result$FDR<.05))
  list(table=cbind(meta,result),qc=cbind(meta,panel_diagnostics(fit,test),audit),design=x,
       expected=expected,excluded=rownames(y)[!keep],likelihood_ratio=likelihood_ratio)
}
for (age in ages) {
  set.seed(343719L)
  s <- age_samples(age)
  calibrations <- readRDS(file.path(out,paste0("raw_",age,"_calibration.rds")))
  fits <- list()
  for (mode in count_modes) {
    counts <- me3_counts(age,mode,"active",s)$counts
    for (i in seq_len(nrow(rules))) {
      model <- fit_endpoint(counts,s,mode,calibrations[[mode]],rules$reference[i],rules$prob[i])
      print(model$qc[,.(stage,mode,reference,quantile,cutoff,n_total,below,above,max_lr_error)])
      fits[[length(fits)+1L]] <- model
    }
  }
  print(fits[[2L]]$design)
  print(fits[[2L]]$table[1:3])
  save_changes(fits,paste0("raw_",age,"_level"))
}
cat("Saved endpoint measurements under",out,"\n")
