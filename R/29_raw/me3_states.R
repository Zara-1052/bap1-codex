# 29_raw/me3_states.R
# These descriptive analyses use all 9,132 control-active summits.
# Several narrower populations depend on the original 29j01 labels.
source("29_raw/me3_panels.R")
source("29_joint/relative_acquisition.R")
source("29_polycomb/event_rates.R")
source("29_polycomb/landmark_signals.R")
change_flags <- c("pos","neg","gain","loss","large_gain","large_loss","positive_both",
                 "negative_both","all_up","all_down")
endpoint_flags <- c("ref_mut_low4","ref_mut_high4","ref_high","ref_enter","ref_leave","ref_enter_both",
     "below","above","uncertain","untested","gain_below","large_gain_below","gain_above",
     "negative_both_below","positive_both_below")
raw_table <- function(age,suffix) {
  path <- file.path(raw_space,paste0("raw_",age,"_",suffix))
  as.data.table(tsv_decimal(path))
}

# At the original active-region export, the plotted tracks were
# single-precision numbers written at their shortest decimal form.
# Read them back at that boundary, before correlation or rounding.
active_sites <- function(age,mode) {
  samples <- age_samples(age)
  offsets <- raw_table(age,"normalization.tsv")
  which_mode <- mode
  scales <- offsets[mode==which_mode]
  stopifnot(identical(samples$key,scales$key))
  panel <- me3_counts(age,mode,"active",samples)
  d <- panel$regions
  np <- reticulate::import("numpy",convert=FALSE)
  for (name in c("me3_d","e_me3_d")) {
    decimal <- array_from_file(np$asarray(d[[name]],dtype="float32")$astype("U"))
    d[,(name):=as.numeric(decimal)]
  }
  counts <- panel$counts
  for (condition in c("ctrl","mut")) {
    x <- counts[,samples$condition==condition]
    d[,(paste0(condition,c("_total","_min","_max"))):=list(rowSums(x),apply(x,1L,min),apply(x,1L,max))]
  }
  primary <- joint_sites()
  stopifnot(!anyDuplicated(primary$landmark))
  i <- match(d$landmark,primary$landmark)
  d[,cross:=primary$cross[i]]
  d[,cross_both:=primary$cross_both[i]]
  d[,primary:=!is.na(i)]
  d[,peak:=epi_me3_mut & !epi_me3]
  d[,new_site:=peak & primary]
  primary_scores <- primary$early[i]==3L & primary$k36[i]==1L
  d[,top:=primary & primary_scores]
  stopifnot(sum(d$primary)==4752L,all(d$direction[d$primary]=="gain"),
     sum(d$top)==694L,sum(d$new_site)==54L,all(d$new_site[d$primary]==primary$relative_new[i[d$primary]]))
  list(d=d,counts=counts,scales=scales,samples=samples)
}
panel_groups <- function(d) {
  list(active=rep(TRUE,nrow(d)),active_gain=d$direction=="gain",active_nonsignificant=d$direction=="other",
       active_loss=d$direction=="loss",primary=d$primary,primary_unique=d$primary & d$overlap==0L,
       primary_held=d$primary & d$held,primary_held_top=d$primary & d$held & d$top,
       primary_held_rest=d$primary & d$held & !d$top,primary_no_new_peak=d$primary & !d$new_site,
       primary_new_peak=d$new_site,primary_top=d$primary & d$top,primary_rest=d$primary & !d$top)
}

# Fill the reported denominators with all members, including every
# untested site. Rank and fold-change summaries use only tested sites.
panel_summary <- function(d,age,fields) {
  groups <- panel_groups(d)
  track <- if (age=="adult") "me3_d" else "e_me3_d"
  rbindlist(lapply(groups,function(i) {
    x <- d[i]
    test <- is.finite(x$logFC)
    v <- x$logFC[test]
    model <- data.table(n=nrow(x),n_tested=sum(test),n_overlap=sum(x$overlap>0L),
         ctrl_median=median(x$ctrl_total),mut_median=median(x$mut_total),
         ctrl_zero=sum(x$ctrl_total==0),mut_zero=sum(x$mut_total==0),cpm_higher=sum(x$cpm_diff>0),
         pairs_higher_4=sum(x$pairs_up==4L),lfc_p10=quantile(v,.1),lfc_med=median(v),lfc_p90=quantile(v,.9),
         rho=cor(x[[track]][test],v,method="spearman"))
    if ("level" %in% names(x)) {
      level <- data.table(cutoff=x$cutoff[1L],median_ref_ctrl=median(x$ref_ctrl),median_ref_mut=median(x$ref_mut),
            median_ref_diff=median(x$ref_mut-x$ref_ctrl),median_level=median(x$level,na.rm=TRUE))
      model <- cbind(model,level)
    }
    cbind(model,x[,lapply(.SD,sum),.SDcols=fields])
  }),idcol="group")
}
# Compare the predicted corner with the remaining primary sites
# within each scope. Exclude degenerate risk-ratio intervals.
panel_rates <- function(d,fields) {
  base <- d[primary==TRUE]
  subsets <- list(all=base,holdout=base[held==TRUE])
  records <- list()
  for (name in names(subsets)) {
    x <- subsets[[name]]
    draws <- chromosome_draws(x$chrom,551944L,10000L)
    rates <- rbindlist(lapply(fields,function(field)
       event_comparison(x$chrom,x$top,x[[field]],field,name,draws)))
    rates[events_case==0L | events_other==0L,c("rr_lo","rr_hi"):=list(NA_real_,NA_real_)]
    records[[name]] <- rates
  }
  rbindlist(records)
}
