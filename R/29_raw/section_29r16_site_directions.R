# 29_raw/section_29r16_site_directions.R
# Which active sites increase consistently across fragment rules and normalization choices?
# Unit    one active summit, retaining untested outcomes in every denominator
# Inputs  29r13 age-specific models, 29r12 exposures and 29j01 calibrated memberships
# Outputs 29_raw/tables/precision/ changes, robust calls, site-level consistency and primary model inputs
# From research/R in mariner_env run
# Rscript 29_raw/section_29r16_site_directions.R

library(data.table)
setDTthreads(1L)
source("29_raw/me3_states.R")
out <- raw_space
ages <- strsplit(Sys.getenv("BAP1_ME3_AGE","early,adult"),",",fixed=TRUE)[[1L]]
stopifnot(all(ages %in% age_sets))
replication_flags <- c("gain","loss","large_gain","positive_both","negative_both")

# 29r16.1  Put every test back in the complete active family ----
# A site without a model estimate is neither a positive nor a
# negative call. The four paired measurements are available even
# when a count threshold excludes a site from statistical testing.
site_changes <- function(panel,result,age,scale) {
  d <- copy(panel$d)
  i <- match(d$landmark,result$landmark)
  stopifnot(!anyDuplicated(result$landmark),sum(!is.na(i))==nrow(result))
  fields <- c("logFC","PValue","FDR","fdr_twofold")
  fitted <- result[i,..fields]
  d[,(fields):=fitted]
  cpm <- sweep(panel$counts,2L,panel$scales[[scale]],"/")*1e6
  ctrl <- cpm[,c(1,3,5,7)]
  mut <- cpm[,c(2,4,6,8)]
  change <- mut-ctrl
  half1 <- rowMeans(change[,1:2])
  half2 <- rowMeans(change[,3:4])
  d[,mean_ctrl:=ordered_mean(ctrl)]
  d[,mean_mut:=ordered_mean(mut)]
  d[,cpm_diff:=mean_mut-mean_ctrl]
  d[,pos:=is.finite(logFC) & logFC>0]
  d[,neg:=is.finite(logFC) & logFC<0]
  d[,gain:=pos & FDR<.05]
  d[,loss:=neg & FDR<.05]
  d[,large_gain:=gain & fdr_twofold<.05]
  d[,large_loss:=loss & fdr_twofold<.05]
  d[,positive_both:=half1>0 & half2>0]
  d[,negative_both:=half1<0 & half2<0]
  d[,pairs_up:=rowSums(change>0)]
  d[,all_up:=apply(mut,1L,min)>apply(ctrl,1L,max)]
  d[,all_down:=apply(mut,1L,max)<apply(ctrl,1L,min)]
  signal <- if (age=="adult") d$me3_d else d$e_me3_d
  d[,agree:=is.finite(logFC) & logFC*signal>0]
  d
}

# 29r16.2  Report every fitted design, then compare the eight core choices ----
# Aggregate repeated classifications only for pooled-count, date-
# adjusted models. Each uses one of two counting rules and four
# normalizations. Retain the MAPQ 30 and unique-site models separately.
for (age in ages) {
  prefix <- paste0("raw_",age,"_")
  models <- raw_table(age,"change.tsv.gz")[population=="active"]
  summaries <- membership <- rates <- list()
  for (method in count_modes) {
    panel <- active_sites(age,method)
    info <- unique(models[mode==method,.(scale,model,filter)])[order(scale,model,filter)]
    for (j in seq_len(nrow(info))) {
      param <- info[j]
      z <- models[mode==method & scale==param$scale & model==param$model & filter==param$filter]
      d <- site_changes(panel,z,age,param$scale)
      totals <- panel_summary(d,age,change_flags)
      summaries[[length(summaries)+1L]] <- cbind(totals,data.table(mode=method),param)
      if (param$model!="date" || param$filter!="pooled") next
      fields <- c("landmark",replication_flags,"logFC")
      assignment <- d[,..fields]
      assignment[,c("mode","scale"):=list(method,param$scale)]
      membership[[length(membership)+1L]] <- assignment
      test <- panel_rates(d,c("gain","loss","large_gain","positive_both"))
      test[,c("mode","scale"):=list(method,param$scale)]
      rates[[length(rates)+1L]] <- test
      if (param$scale=="depth") {
        print(d[1:3,.(landmark,ctrl_total,mut_total,logFC,FDR,positive_both,gain,large_gain)])
        saveRDS(list(sites=d,counts=panel$counts,scales=panel$scales),
                 file.path(out,paste0(prefix,"depth_",method,".rds")))
      }
    }
  }
  changes <- rbindlist(summaries)
  write_precise(changes,file.path(out,paste0(prefix,"change_summary.tsv")))
  write_precise(rbindlist(rates),file.path(out,paste0(prefix,"change_rates.tsv")))
  selections <- rbindlist(membership)
  stopifnot(!anyDuplicated(selections,by=c("landmark","mode","scale")),
            all(selections[,.N,by=landmark]$N==8L))
  saveRDS(selections,file.path(out,paste0(prefix,"eight_definitions.rds")))

  # 29r16.3  Reconstruct the first definition of direction exactly ----
  # The original minimum and maximum skip unavailable model results.
  # This can assign a direction from fewer than eight tested estimates.
  # Save that historical behavior here. The next section requires
  # every model to have been tested before assigning a stable sign.
  summary <- selections[,{
    measured <- logFC[is.finite(logFC)]
    list(min=if (length(measured)) min(measured) else NA_real_,
         max=if (length(measured)) max(measured) else NA_real_)
  },by=landmark]
  flags <- list()
  for (criterion in c("always","any")) {
    combine <- if (criterion=="always") all else any
    flag <- selections[,lapply(.SD,combine),by=landmark,.SDcols=replication_flags]
    stopifnot(identical(flag$landmark,summary$landmark))
    flag[,landmark:=NULL]
    setnames(flag,paste0(criterion,"_",names(flag)))
    flags[[criterion]] <- flag
  }
  # The original export used the final count panel (unique) for
  # its descriptive raw totals. The calls pool both definitions.
  stopifnot(method=="unique",identical(panel$d$landmark,summary$landmark))
  observations <- cbind(panel$d,summary[,!"landmark"],flags$always,flags$any)
  observations[,always_pos:=is.finite(min) & min>0]
  observations[,always_neg:=is.finite(max) & max<0]
  columns <- c(names(flags$always),names(flags$any),"always_pos","always_neg")
  robust <- rbindlist(lapply(panel_groups(observations),function(i) {
    x <- observations[i]
    cbind(data.table(n=nrow(x)),x[,lapply(.SD,sum),.SDcols=columns])
  }),idcol="group")
  print(robust[group %in% c("active","primary","primary_new_peak")])
  write_precise(observations,file.path(out,paste0(prefix,"robust_sites.tsv.gz")))
  write_precise(robust,file.path(out,paste0(prefix,"robust_summary.tsv")))
}
cat("Saved all models, sign decisions and count-level replication checks in",out,"\n")
