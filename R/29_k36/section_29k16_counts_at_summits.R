# 29_k36/section_29k16_counts_at_summits.R
# Does the high-versus-low H3K36 contrast survive alternate scales at 4,001 bp summits?
# Unit    a site in a score-specific upper or lower quartile, compared after matching
# Inputs  29d1 sites and 29k12 peak counts, 03b tracks, 29b3 flanks and 29l0 RNA libraries
# Outputs 29_k36/tables/scales/ selected IDs and weights, support failures, library ratios and responses
# From research/R in mariner_env run
# Rscript 29_k36/section_29k16_counts_at_summits.R

library(data.table)
setDTthreads(1L)
source("29_k36/peak_measures.R")
out <- scale_root
dir.create(out,showWarnings=FALSE,recursive=TRUE)
scopes <- c("training","holdout","all")
measurements <- as.data.table(read_panel("ub","local"))
signals <- me3_library_signals(matching_population("all"))
outcomes <- c("Fold","ac_d","ub_d","pc_d","me3_c","me3_d","f_me3_d","rna_held","rna_cov_change",
              "k36me2_d","k36me3_d","sum_c","hmc_d","sum_d","z_d","zac_d")
definitions <- function(mark) {
  base <- paste0(mark,c("_d","_ratio","_rank","_six_ratio","_six_log"))
  if (mark=="k36me2") base <- c(base,"k36me2_all_d","k36me2_nos8_ratio","k36me2_nos8_log","k36me2full_nos8_ratio")
  base
}

# 29k16.1  Rank among all active sites in this chromosome set ----
# Changes on the plotted height scale, changes in mean rank and
# changes in normalized peak counts need not order the sites alike.
# Retain each unavailable count ratio. It cannot enter either arm.
site_measures <- function(d) {
  rows <- match(d$row,measurements$row)
  stopifnot(!anyNA(rows),all(d$center==measurements$center[rows]))
  signal <- same_interval(measurements[rows])
  new <- setdiff(names(signal),names(d))
  rna <- k36_panels(d)$rna
  x <- cbind(d,signal[,..new],peak_counts(d))
  x[,rna_start:=ordered_mean(rna[,rna_fit])]
  x[,rna_held:=ordered_mean(rna[,7L+rna_held]-rna[,rna_held])]
  x
}
first <- site_measures(matching_population("training"))
print(first[1:4,.(landmark,k36me2_d,k36me2_rank,k36me2_n,k36me2_six_ratio,k36me2_nos8_ratio)])
print(first[,.(sites=.N,both=sum(k36me2_n>0 & k36me3_n>0))])

# 29k16.2  Compare two matching designs using identical groups ----
# This sensitivity deliberately uses no independent baseline for
# the selected mark. In the extended model, adjust for the other
# mark's control mean and three matching-only RNA controls.
scale_design <- function(q,mode) {
  loc <- candidate_covariates(q,"loc","k36me2_d")
  if (mode=="loc") return(loc)
  extra <- c("rna_start","other_baseline","pc_c","z_c","k27me1_c","e_ub_c","e_ac_c","f_ub_c","f_ac_c")
  cbind(loc,as.matrix(q[,..extra]),rna_start_sq=q$rna_start^2,z_c_sq=q$z_c^2)
}
evaluate_scale <- function(d,mark,score) {
  raw <- d[[score]]
  # Only the two standard track changes are stored in single
  # precision. Compare against a source-precision scalar as in 29e6.
  arms <- outer_quarters(d,score,score %in% c("k36me2_d","k36me3_d"))
  q <- arms$d
  other <- setdiff(k36_marks,mark)
  q[,other_baseline:=get(paste0(other,"_c"))]
  rho <- cor(raw,d[[paste0(mark,"_d")]],method="spearman",use="complete.obs")
  readings <- as.matrix(q[,..outcomes])
  stopifnot(all(is.finite(readings)))
  entries <- list()
  for (mode in c("loc","expression")) {
    design <- scale_design(q,mode)
    result <- tryCatch(overlap_weights(arms$high,design),BalanceFailure=function(e)e)
    label <- data.table(mark=mark,score=score,mode=mode)
    assignment <- data.table(landmark=q$landmark,index=arms$rows,upper=arms$high,source=raw[arms$rows])
    if (inherits(result,"BalanceFailure")) {
      entries[[mode]] <- list(unsupported=cbind(label,data.table(reason=conditionMessage(result))),
                              arms=cbind(label,assignment[,c("w_high","w_low"):=list(0,0)]))
      next
    }
    h <- result$high
    l <- result$low
    info <- cbind(label,data.table(n=arms$n,lower=sum(l>0),upper=sum(h>0),
                                   ess_upper=1/sum(h^2),ess_lower=1/sum(l^2),rho=rho))
    windows <- me3_readouts(signals,q$landmark,h,l)$ratios
    means <- data.table(feature=outcomes,high=as.vector(crossprod(h,readings)),
          low=as.vector(crossprod(l,readings)),difference=as.vector(crossprod(h-l,readings)))
    entries[[mode]] <- list(windows=cbind(info,windows),means=cbind(info,means),
                       arms=cbind(label,assignment[,c("w_high","w_low"):=list(h,l)]))
  }
  entries
}

# 29k16.3  Use the same weights for all measured windows ----
# At each score and adjustment, put the local H3K27me3 ratio next
# to the corresponding high-minus-low difference in each readout.
for (scope in scopes) {
  d <- site_measures(matching_population(scope))
  results <- list()
  for (mark in k36_marks) {
    for (score in definitions(mark)) {
      results[[score]] <- evaluate_scale(d,mark,score)
    }
  }
  pieces <- do.call(c,unname(results))
  windows <- rbindlist(lapply(pieces,"[[","windows"))
  means <- rbindlist(lapply(pieces,"[[","means"))
  failed <- rbindlist(lapply(pieces,"[[","unsupported"))
  if (!ncol(failed)) failed <- data.table(mark=character(),score=character(),mode=character(),reason=character())
  assignments <- rbindlist(lapply(pieces,"[[","arms"))
  wide <- dcast(means,score+mode~feature,value.var="difference")
  local <- merge(windows[window=="local"],wide,by=c("score","mode"),sort=FALSE)
  print(local[mode=="expression",.(score,n,rho,ratioD,ratio_low,ratio_high,me3_d,rna_held)])
  print(failed)
  prefix <- file.path(out,paste0("k36scale_",scope))
  write_precise(local,paste0(prefix,".tsv"))
  write_precise(windows,paste0(prefix,"_windows.tsv"))
  write_precise(means,paste0(prefix,"_means.tsv"))
  write_precise(failed,paste0(prefix,"_unsupported.tsv"))
  saveRDS(assignments,paste0(prefix,"_assignments.rds"))
}
cat("Saved score-specific measurements and assignments under",out,"\n")
