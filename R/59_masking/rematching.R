# 59_masking/rematching.R
# Normal development and marker definitions are those in 55. The raw
# H2AK119ub screen can replace the peak and track criteria independently.
source("59_masking/paired_signals.R")
source("55_regulatory/local_matches.R")
source("55_regulatory/ordered_overlap.R")

rematch_dna <- c("total_P12_ctrl","total_adult_ctrl","hmc_P12_ctrl","hmc_adult_ctrl",
  "total_P12","total_adult","total_interaction","mc_adult","hmc_adult")
rematch_tracks <- c(ub_variables,"ac_d","ring_d","k4_d","atac_d","T_lower5","T_higher5")
read_metrics <- c("logc","logFC","count","pos","hit")
read_moments <- c("logc","logFC","logc2","logFC2","product")
prefix_fields <- function(prefix,terms) unlist(lapply(prefix,function(k) paste(k,terms,sep="_")))
assay_sets <- function(study) if (study=="ub_6") c("lab","young","older") else c("lab","full")
raw_profiles <- function(study) readRDS(file.path(mask_tables,paste0("raw_",study,".rds")))
rematched_sites <- function(study) readRDS(file.path(mask_tables,paste0("rematch_",study,"_windows.rds")))

# Keep the two mutually exclusive chromatin responses within windows
# gaining at least 20 points in the screening controls. The adult DNA
# outcomes come from the other batch, in just the indicated sex.
response_groups <- function(t,raw) {
  arms <- chromatin_arms(t,"KR_vs_Ac")
  use <- arms$case | arms$other
  q <- t[use, ]
  q$case <- arms$case[use]
  stopifnot(!any(arms$case & arms$other),!anyDuplicated(q$site))
  signals <- raw[q$site+1L, ]
  bad <- which(q$chrom!=signals$chrom | q$start!=signals$start)
  if (length(bad)) stop("Raw count location differs at site ",q$site[bad[1]])
  for (name in ub_variables) q[[paste0(name,"_sq")]] <- q[[name]]^2
  q$early_pair <- q$ub12_c*q$ub12_d
  q$late_pair <- q$ub_c*q$ub_d
  q$T_lower5 <- q$total_adult< -5-1e-6
  q$T_higher5 <- q$total_adult>5+1e-6
  cbind(q,signals[setdiff(names(signals),c("chrom","start"))])
}

# The original comparison uses relative signal at both ages. For a raw
# count comparison, balance both the control signal and the measured
# change, including their product and curvature on each required map.
raw_comparisons <- function(x,study) {
  maps <- paired_indices(study)
  original <- with(x,ub_gain & !ub_loss & ub_d>=.10)
  positive <- Reduce("&",x[paste0(maps,"_pos")])
  high <- Reduce("&",x[paste0(maps,"_hit")])
  peaks <- c(calibrated_terms,ub_variables,paste0(ub_variables,"_sq"),"early_pair","late_pair")
  raw <- prefix_fields(maps,read_moments)
  test <- function(use,terms) list(use=use,terms=terms)
  settings <- list(original=test(original,peaks),extra=test(original,c(peaks,raw)),
                positive=test(original & positive,c(peaks,raw)),
                high=test(original & high,c(peaks,raw)),
                read_only=test(high,c(calibrated_terms,raw)))
  if (study=="ub_6") {
    settings$select_young <- test(x$young_hit,c(calibrated_terms,prefix_fields("young",read_moments)))
    settings$select_older <- test(x$older_hit,c(calibrated_terms,prefix_fields("older",read_moments)))
  }
  settings
}
# An observed value, with no interpolation. Each size is the cumulative
# mass at which the sorted weighted distribution first reaches a quartile.
observed_quartiles <- function(y,w) {
  i <- order(y)
  cumulative <- cumsum(w[i])
  stopifnot(abs(tail(cumulative,1)-1)<1e-9,all(w>0))
  vapply(c(.25,.5,.75),function(p) y[i[which(cumulative>=p)[1L]]],0.0)
}

# Return the model inputs, supported windows, weighted means and
# fixed-fit chromosome omissions for one comparison within one split.
match_exposure <- function(q,meta,study,scenario,setting) {
  z <- q[setting$use, ]
  terms <- setting$terms
  stopifnot(!anyDuplicated(terms),!anyDuplicated(z$site))
  cell <- profile_bins(z)
  overlap <- ordered_overlap(z[terms],z$case,cell,diagnostics=TRUE)
  weight <- overlap$weights
  identity <- data.frame(meta,scenario)
  support <- data.frame(identity,eligible_KR=sum(z$case),eligible_Ac=sum(!z$case),overlap$diagnostics)
  eligible <- data.frame(identity,site=z$site,case=z$case,cell,weight=colSums(weight),row.names=NULL)
  sets <- assay_sets(study)
  outcomes <- c(rematch_dna,rematch_tracks,prefix_fields(sets,read_metrics))
  observed <- as.matrix(z[outcomes])
  effects <- weighted_omissions(observed,weight,z$chrom)
  names(effects) <- c("Ac","KR","difference")

  # Tally unweighted counts only within the positive-weight population.
  # The similarly named columns without n_ are weighted proportions.
  rows <- positions <- list()
  for (j in 1:3) {
    arm <- names(effects)[j]
    id <- data.frame(identity,arm)
    row <- data.frame(id,as.list(effects[[arm]][1, ]))
    if (j<=2L) {
      keep <- weight[j, ]>0
      u <- z[keep, ]
      w <- weight[j,keep]
      stopifnot(all(u$case==(arm=="KR")),abs(sum(w)-1)<1e-10)
      row$n <- nrow(u)
      for (field in c("T_lower5","T_higher5",prefix_fields(sets,c("pos","hit"))))
        row[[paste0("n_",field)]] <- sum(u[[field]])
      for (set in sets) {
        value <- u[[paste0(set,"_logFC")]]
        row[paste0(set,c("_p25","_p50","_p75"))] <- as.list(observed_quartiles(value,w))
      }
      if (!scenario %in% c("original","extra")) {
        positions[[arm]] <- data.frame(id,site=u$site,weight=w,chrom=u$chrom,start=u$start,
                                       u[outcomes],row.names=NULL)
      }
    }
    rows[[arm]] <- row
  }
  list(summary=dplyr::bind_rows(rows),support=support,sites=dplyr::bind_rows(positions),
       eligible=eligible,terms=terms,effects=effects)
}
