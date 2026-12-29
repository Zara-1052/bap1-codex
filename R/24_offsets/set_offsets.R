# 24_offsets/set_offsets.R
# Within a mark and a run definition, compare genotype means before
# and after each scaling step. Every signal total is intensity × bp.
source("shared/precision.R")
read_panel <- function(path) {
  fread(path,na.strings=c("NA",""),colClasses=list(character=c("batch","batch_sensitivity")),
        check.names=FALSE,integer64="double")
}

# Attach one median plotted/base ratio to the plotted layer only.
# This immediate input can be an earlier percentile-scaled signal.
track_percentiles <- function(x,ratios) {
  d <- copy(x)
  d[,set_p99_min:=min(p99_lab_rule),by=.(set_id,layer)]
  d[,set_p99_max:=max(p99_lab_rule),by=.(set_id,layer)]
  d[,set_rel_spread:=set_p99_max/set_p99_min-1]
  d[,p99_2dp:=round(p99_lab_rule,2)]
  d[,rule_applied:=ifelse(layer=="plotted",set_rel_spread<.01,NA)]
  d[,`:=`(observed_rnorm_over_base=NA_real_,ratio_p001=NA_real_,ratio_p999=NA_real_,
         implied_z_ref=NA_real_)]
  if (nrow(ratios)) {
    stopifnot(!anyDuplicated(ratios,by=c("set_id","track")))
    ratios <- copy(ratios)
    ratios[,layer:="plotted"]
    d[ratios,on=.(set_id,track,layer),`:=`(observed_rnorm_over_base=i.ratio_median,
                ratio_p001=i.ratio_p001,ratio_p999=i.ratio_p999)]
    base <- d[layer=="base",.(set_id,track,z_base=p99_lab_rule)]
    d[base,on=.(set_id,track),implied_z_ref:=observed_rnorm_over_base*i.z_base]
  }
  d[,batch_sensitivity:=NULL]
  setcolorder(d,c("set_id","stage","mark","layer","track","condition","batch","role",
                  "p99_lab_rule","p99_2dp","set_p99_min","set_p99_max","set_rel_spread","rule_applied",
                  "observed_rnorm_over_base","ratio_p001","ratio_p999","implied_z_ref",
                  "n_bins_kept","T_read","T_nonN","T_auto","T_read_nomask","path"))
  d[order(set_id,layer,condition,track)]
}

# A positive offset means that the mutant track total is larger. A
# control-only or mutant-only set has no estimable genotype contrast.
depth_offset <- function(total,genotype) {
  ctrl <- total[genotype=="ctrl"]
  mut <- total[genotype=="mut"]
  if (!length(ctrl) || !length(mut)) return(NA_real_)
  log2(mean(mut)/mean(ctrl))
}
offset_row <- function(x,scheme,batch) {
  data.table(set_id=x$set_id[1L],stage=x$stage[1L],mark=x$mark[1L],layer=x$layer[1L],
     scheme=scheme,batch=batch,n_ctrl=sum(x$condition=="ctrl"),n_mut=sum(x$condition=="mut"),
     log2_offset=depth_offset(x$T_read,x$condition),
     log2_offset_nonN=depth_offset(x$T_nonN,x$condition),
     log2_offset_allauto=depth_offset(x$T_auto,x$condition),
     log2_offset_nomask=depth_offset(x$T_read_nomask,x$condition))
}

# A batch with no counterpart contributes to the pooled estimate but
# cannot supply a within-batch comparison. The paired mean gives all
# informative batches equal weight regardless of their library counts.
paired_rows <- function(x,field,prefix="") {
  rows <- list()
  units <- sort(setdiff(unique(x[[field]]),"pooled"),method="radix")
  for (id in units) {
    a <- x[x[[field]]==id]
    if (all(c("ctrl","mut") %in% a$condition))
      rows[[id]] <- offset_row(a,paste0(prefix,"batch"),id)
  }
  if (!length(rows)) return(NULL)
  table <- rbindlist(rows)
  label <- if (field=="batch_sensitivity") "runs" else "batches"
  mean_row <- table[1L,.(set_id,stage,mark,layer)]
  mean_row[,`:=`(scheme=paste0(prefix,"paired_mean"),batch=paste(nrow(table),label),
                log2_offset=mean(table$log2_offset))]
  rbind(table,mean_row,fill=TRUE)
}

offsets_within_set <- function(x) {
  rows <- list(offset_row(x,"pooled","all"),paired_rows(x,"batch"))
  if (any(x$role=="primary") && any(x$role!="primary")) {
    primary <- x[role=="primary"]
    rows <- c(rows,list(offset_row(primary,"primary_pooled","all"),paired_rows(primary,"batch","primary_")))
  }
  if (all(!is.na(x$batch_sensitivity) & nzchar(x$batch_sensitivity)))
    rows <- c(rows,list(paired_rows(x,"batch_sensitivity","run_")))
  rbindlist(rows,fill=TRUE)
}

# The percentile contribution is a difference of log2 ratios. Each input
# comparison must use the same run membership, batch and weighting.
offset_table <- function(x) {
  designs <- unique(x[,.(set_id,layer)])[order(set_id,layer)]
  table <- rbindlist(lapply(seq_len(nrow(designs)),function(i) {
    rows <- x[designs[i],on=.(set_id,layer)]
    offsets_within_set(rows)
  }),fill=TRUE)
  table[,percentile_term:=NA_real_]
  base <- table[layer=="base",.(set_id,scheme,batch,layer="plotted",offset=log2_offset)]
  if (nrow(base))
    table[base,on=.(set_id,scheme,batch,layer),percentile_term:=log2_offset-i.offset]
  table
}

