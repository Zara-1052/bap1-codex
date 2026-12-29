# 55_regulatory/local_matches.R
# The imaging variables summarize normal granule cells in a separate study.
# H2AK119ub here is the local relative signal from the lab, not a spot count.
source("55_regulatory/chromatin_matches.R")
source("55_regulatory/summarize_assignments.R")
ub_variables <- c("ub_c","ub_d","ub12_c","ub12_d")
calls <- c("T_lower5","T_higher5","M_lower5","M_higher5","H_lower5","H_higher5")
local_metrics <- c("total_P12_ctrl","total_adult_ctrl","hmc_P12_ctrl","hmc_adult_ctrl",
  "total_adult","total_P12","total_interaction","mc_adult","hmc_adult","ac_d","ring_d","k4_d","atac_d",
  ub_variables,"pct_positive","pct_high",calls)

join_neighborhoods <- function(t,region) {
  arms <- chromatin_arms(t,"KR_vs_Ac")
  selected <- arms$case | arms$other
  z <- t[selected, ]
  z$case <- arms$case[selected]
  map <- region[z$site+1L, ]
  stopifnot(all(z$site==map$site),all(z$chrom==map$chrom),all(z$start==map$start))
  z <- cbind(z,map[setdiff(names(map),names(t))])
  z$pct_positive <- z$ub_d>0
  z$pct_high <- z$ub_d>=.25
  for (name in ub_variables) z[[paste0(name,"_sq")]] <- z[[name]]^2
  z$late_pair <- z$ub_d*z$ub_c
  z$early_pair <- z$ub12_d*z$ub12_c
  measurements <- c(T="total_adult",M="mc_adult",H="hmc_adult")
  for (label in names(measurements)) {
    v <- z[[measurements[label]]]
    z[[paste0(label,"_lower5")]] <- v< -5-1e-6
    z[[paste0(label,"_higher5")]] <- v>5+1e-6
  }
  z
}

# Return a named list of balance term sets. The recorded WT, ATAC and
# local fits included the P12 Ub control twice. The parallel single-copy
# analysis tests the influence of that change in the tiny slope penalty.
local_models <- function(scope,spatial,single_copy=FALSE) {
  dna <- calibrated_terms
  signal <- c(dna,ub_variables,paste0(ub_variables,"_sq"),"late_pair","early_pair")
  wt <- c(signal,setdiff(control_signals,"ub_c"))
  if (single_copy) wt <- unique(wt)
  accessible <- c(wt,"atac_d")
  local <- c(accessible,"k27_d","k36me2_d","z_d","me1_d")
  pooled <- grep("^R0_",spatial,value=TRUE)
  if (scope=="imaging") return(list(DNA=dna,Ub=signal,
    normal3D=c(signal,pooled,"adult_pc","P13_pc"),regional=c(signal,pooled,regional_terms),
    local=c(local,pooled,regional_terms)))
  if (scope %in% c("same_gene","same_200kb")) return(list(raw=character(),DNA=dna,Ub=signal))
  list(DNA=dna,Ub=signal,WT=wt,ATAC=accessible,local=local)
}

# Restrict before fitting. A location stratum replaces the four-level
# normal chemistry stratum, but DNA covariates can remain as slopes.
local_fit <- function(z,meta,scope,model,terms,spatial) {
  peak <- z$ub_gain & !z$ub_loss
  selected <- switch(scope,peaks=peak,rise=peak & z$ub_d>=.10,high=peak & z$ub_d>=.25,
           same_gene=!is.na(z$gene),same_200kb=!is.na(z$block),imaging=rep(TRUE,nrow(z)))
  groups <- switch(scope,same_gene=z$gene,same_200kb=z$block,profile_bins(z))
  fields <- c(local_metrics,if (scope=="imaging") c(spatial,regional_terms))
  finite <- rowSums(!is.finite(as.matrix(z[union(fields,terms)])))==0
  use <- which(selected & finite)
  x <- z[use, ]
  tag <- data.frame(meta,scope,model)
  fit <- tryCatch(stratified_overlap(x[terms],x$case,groups[use]),error=function(e) conditionMessage(e))
  if (is.character(fit)) return(list(problems=data.frame(tag,error=fit)))
  quality <- data.frame(tag,eligible_case=sum(x$case),eligible_other=sum(!x$case),fit$diagnostics)
  observed <- as.matrix(x[fields])
  w <- fit$weights
  effects <- weighted_omissions(observed,w,x$chrom)
  names(effects) <- c("other","case","difference")
  records <- profiles <- list()
  for (arm in names(effects)) {
    row <- data.frame(tag,arm,as.list(effects[[arm]][1, ]),check.names=FALSE)
    if (arm!="difference") {
      weight <- w[if (arm=="case") 2L else 1L, ]
      i <- which(weight>0)
      stopifnot(all(x$case[i]==(arm=="case")))
      row$retained <- length(i)
      row$bins <- length(unique(x$block[i]))
      row$genes <- length(unique(na.omit(x$gene[i])))
      row$weight_min <- min(weight[i])
      row$weight_max <- max(weight)
      for (test in calls) row[[paste0("n_",test)]] <- sum(x[[test]][i])
      if (scope=="rise" && model=="Ub") profiles[[arm]] <- data.frame(tag,arm,site=x$site[i],
                 weight=weight[i],chrom=x$chrom[i],start=x$start[i],ub_d=x$ub_d[i],ub_c=x$ub_c[i],
                 T=x$total_adult[i],H=x$hmc_adult[i],M=x$mc_adult[i],row.names=NULL)
    }
    records[[arm]] <- row
  }
  list(support=quality,records=dplyr::bind_rows(records),values=unname(effects),
       profiles=dplyr::bind_rows(profiles))
}
