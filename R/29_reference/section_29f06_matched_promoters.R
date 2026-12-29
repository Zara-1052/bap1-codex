# 29_reference/section_29f06_matched_promoters.R
# Are differences at published Kdm6b and ZIC target promoters still present after matching reference state?
# Unit    a high- or low-group promoter with an overlap weight and response-specific denominator
# Inputs  29f05 promoter profiles, 29e1–2 overlap weights and chromosome estimators
# Outputs 29_reference/tables/ published_compare, weights and balance diagnostics by study partition
# From research/R in mariner_env run
# Rscript 29_reference/section_29f06_matched_promoters.R

library(data.table)
setDTthreads(1L)
source("29_reference/reference_alignment.R")
source("29_polycomb/matched_signals.R")
out <- public_root
promoters <- readRDS(file.path(out,"promoter_measures.rds"))
measurements <- c("me3_d","me3_c","e_me3_d","e_me3_c","ub_c","ub_d","ac_c","ac_d","k36me2_d",
  "k36me3_d","atac_d","pc_d","wb_d","te_d","young_d","young_alt_d","P21mP7_range",
  "P21mP12_range","P12_range","P21_range")
reference_features <- c("P7_range","P12_range","P21_range","lnref")
designs <- list(raw=character(),external=reference_features,
                adult=c(reference_features,"ub_c","ub_d","ac_c","ac_d","atac_c"))

# 29f06.1  Distinguish a wild-type loss, a mutant gain and a ZIC label ----
# A gene outside any published decline group is a comparator for WTloss.
# For KDMloss, require a normal decline and no published Kdm call in
# the comparator. The high group has increased me3 in the Kdm6b study.
promoter_groups <- function(d) {
  list(WTloss=list(high=d$wt_direction %in% "Down",low=is.na(d$wt_direction)),
       KDMloss=list(high=d$kdm_me3 %in% "Up",low=d$wt_direction %in% "Down" & is.na(d$kdm_me3)),
       ZIC=list(high=d$zic_wt_loss %in% "Up",low=d$zic_wt_loss %in% "other"))
}

# 29f06.2  Learn the weights separately for each matching problem ----
# Chromosome sampling here uses a fresh 2,000-draw multinomial series,
# including for the five-chromosome test. Do not refit weights within draws.
np <- reticulate::import("numpy",convert=FALSE)
for (scope in c("training","holdout","all")) {
  d <- promoters[chrom %in% chromosome_set(scope)]
  groups <- promoter_groups(d)
  contrasts <- adjustments <- details <- samples <- list()
  for (test in names(groups)) for (mode in names(designs)) {
    label <- paste(test,mode)
    high <- groups[[test]]$high
    low <- groups[[test]]$low
    stopifnot(!any(high & low))
    keys <- designs[[mode]]
    complete <- if (length(keys)) complete.cases(d[,keys,with=FALSE]) else rep(TRUE,nrow(d))
    keep <- (high | low) & complete
    v <- d[keep]
    assigned <- high[keep]
    if (nrow(v)<25L || min(sum(assigned),sum(!assigned))<10L) {
      cat(scope,label,"insufficient group sizes",sum(assigned),sum(!assigned),"\n")
      next
    }
    design <- if (length(keys)) as.matrix(v[,keys,with=FALSE]) else matrix(numeric(),nrow(v),0L)
    fit <- tryCatch(overlap_weights(assigned,design),BalanceFailure=function(e)e)
    if (inherits(fit,"BalanceFailure")) {
      cat(scope,label,"unsupported",conditionMessage(fit),"\n")
      next
    }
    chrom <- sort(unique(v$chrom),method="radix")
    n <- length(chrom)
    generator <- np$random$default_rng(19735L)
    draws <- array_from_file(generator$multinomial(n,rep(1/n,n),size=2000L))
    colnames(draws) <- chrom
    samples[[label]] <- draws
    values <- weighted_site_effects(v,fit$high,fit$low,fields=measurements,draws=draws)
    values[,c("test","mode","eff_hi","eff_low"):=list(test,mode,1/sum(fit$high^2),1/sum(fit$low^2))]
    # The source N counts every observed assigned row, even if a
    # probability happened to round to zero on its own side.
    values[,n_high:=vapply(feature,function(k) sum(assigned & is.finite(v[[k]])),1L)]
    values[,n_low:=vapply(feature,function(k) sum(!assigned & is.finite(v[[k]])),1L)]
    setnames(values,c("feature","n_high"),c("marker","n_hi"))
    contrasts[[label]] <- values
    details[[label]] <- data.table(test,mode,landmark=v$landmark,name=v$name,assigned,
                                    w_high=fit$high,w_low=fit$low)
    if (nrow(fit$balance)) adjustments[[label]] <- cbind(data.table(test,mode),as.data.table(fit$balance))
  }
  effects <- rbindlist(contrasts)
  print(effects[marker=="me3_d",.(test,mode,n_hi,n_low,difference,chr_lower,chr_upper)])
  write_precise(effects,file.path(out,paste0("published_compare_",scope,".tsv")))
  write_precise(rbindlist(details),file.path(out,paste0("promoter_weights_",scope,".tsv.gz")))
  write_precise(rbindlist(adjustments),file.path(out,paste0("promoter_balance_",scope,".tsv")))
  saveRDS(samples,file.path(out,paste0("promoter_draws_",scope,".rds")))
}
cat("Saved matched promoter comparisons in",out,"\n")
