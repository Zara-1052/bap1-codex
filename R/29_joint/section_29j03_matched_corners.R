# 29_joint/section_29j03_matched_corners.R
# Does the P12 and K36 contrast persist at a similar H2AK119ub gain, activity and sequence context?
# Unit    a comparison between two specified corners of the three-by-three grid
# Inputs  29j01 site labels and thresholds, 29f07 public reference profiles, individual local and flank signals
# Outputs 29_joint/tables/ joint support, weights, balance, library ratios, summary rates and chromosome intervals
# From research/R in mariner_env run
# Rscript 29_joint/section_29j03_matched_corners.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
out <- joint_root
sites <- joint_sites()
public <- readRDS("29_reference/tables/normal_gain_sites.rds")
tables <- me3_library_signals(sites)
calibration <- alternate_controls()
versions <- c("exchange_rescaled","exclude_rescaled")
stopifnot(identical(public$landmark,sites$landmark))
sites[,c("P7_range","P12_range","P21_range"):=list(public$P7_range,public$P12_range,public$P21_range)]
sites <- with_alternative_controls(sites,calibration)

# 29j03.1  Compare the opposite corners, then change only one axis ----
# Each row codes the higher arm's early and K36 tertiles followed by
# the comparison arm's tertiles. The K36 axis runs from low to high
# response. Thus combined contrasts early-high/K36-low with the reverse.
contrasts <- data.table(test=c("combined","K36_at_early_high","K36_at_early_low",
     "early_at_K36_low","early_at_K36_high"),
     hi_early=c(3L,3L,1L,3L,3L),hi_K=c(1L,1L,1L,1L,3L),
     lo_early=c(1L,3L,1L,1L,1L),lo_K=c(3L,3L,3L,1L,3L))
print(contrasts)
fwrite(contrasts,file.path(out,"corner_definitions.tsv"),sep="\t")
print(sites[early==3L & k36==1L,.(n=.N,new=sum(relative_new),crossing=sum(cross)),by=held])
assign_arms <- function(d,contrast) {
  hi <- d$early==contrast$hi_early & d$k36==contrast$hi_K
  lo <- d$early==contrast$lo_early & d$k36==contrast$lo_K
  stopifnot(!any(hi & lo))
  list(x=d[hi | lo],y=hi[hi | lo])
}

# 29j03.2  Keep the four adjustment sets distinct ----
# The historical early comparison does not include the early outcome
# as a covariate. The reduced linear design was also tested separately.
design_matrix <- function(x,mode) {
  if (mode=="basic") return(as.matrix(x[,.(Fold,ub_c,ub_d,ac_c,ac_d,lntss,lnref,gc,e_me3_c,atac_c)]))
  candidate_covariates(x,if (mode=="history") "early" else mode,"e_me3_d")
}
properties <- c("GT1","GT05","positive_both","negative_both","cross","cross_both","relative_new",
                "old_gains","old_losses","ref_ctrl","ref_mut","ref_diff","P7_range","P12_range","P21_range")
group_outcomes <- function(x,y,weights) {
  rbindlist(lapply(properties,function(field) {
    valid <- if (startsWith(field,"old_")) x$old_obs else is.finite(x[[field]])
    upper <- weights$high[valid]
    lower <- weights$low[valid]
    if (sum(upper)==0 || sum(lower)==0) return(NULL)
    high <- weighted.mean(x[[field]][valid],upper)
    low <- weighted.mean(x[[field]][valid],lower)
    data.table(feature=field,n_hi=sum(y & valid),n_lo=sum(!y & valid),
               upper=high,lower=low,difference=high-low)
  }))
}
one_test <- function(d,contrast,mode) {
  chosen <- assign_arms(d,contrast)
  x <- chosen$x
  y <- chosen$y
  design <- design_matrix(x,mode)
  weights <- tryCatch(overlap_weights(y,design),BalanceFailure=function(e)e)
  n_hi <- sum(y)
  n_lo <- sum(!y)
  if (inherits(weights,"BalanceFailure")) {
    return(list(support=data.table(success=FALSE,reason=conditionMessage(weights),n_high=n_hi,n_low=n_lo)))
  }
  high <- weights$high
  low <- weights$low
  support <- data.table(success=TRUE,reason=NA_character_,n_high=n_hi,n_low=n_lo,
     ess_high=1/sum(high^2),ess_low=1/sum(low^2),max_high=max(high),max_low=max(low))
  signals <- me3_readouts(tables,x$landmark,high,low)
  effects <- weighted_site_effects(x,high,low,fields=c(outcome_fields,versions))
  list(support=support,balance=as.data.table(weights$balance),
       weights=data.table(landmark=x$landmark,w_high=high,w_low=low),
       ratio=signals$ratios,samples=signals$samples,summary=group_outcomes(x,y,weights),
       effects=effects[feature %in% outcome_fields],recalibrated=effects[feature %in% versions])
}

# 29j03.3  Keep sample-pair estimates apart from chromosome intervals ----
# Summary proportions have feature-specific denominators. Libraries
# answer the reproducibility question. The genomic interval is conditional
# on the selected sites and these particular fitted weights.
for (scope in c("training","holdout","all")) {
  d <- sites[chrom %in% chromosome_set(scope)]
  results <- list()
  for (i in seq_len(nrow(contrasts))) for (mode in c("raw","basic","loc","history")) {
    test <- contrasts$test[i]
    results[[paste(test,mode)]] <- lapply(one_test(d,contrasts[i],mode),function(table) {
      if (!nrow(table)) return(NULL)
      table[,c("test","mode"):=list(test,mode)]
    })
  }
  all_fields <- unique(unlist(lapply(results,names),use.names=FALSE))
  collected <- setNames(lapply(all_fields,function(field)
     rbindlist(lapply(results,"[[",field),use.names=TRUE,fill=TRUE)),all_fields)
  print(collected$support[success==FALSE])
  print(collected$ratio[window=="local",.(test,mode,ratioD,ratio_low,ratio_high,positive)])
  saveRDS(collected,file.path(out,paste0("matched_",scope,".rds")))
  for (field in names(collected))
    write_precise(collected[[field]],file.path(out,paste0("joint_",field,"_",scope,".tsv.gz")))
}
cat("Saved matched comparisons, their weights and failures in",out,"\n")
