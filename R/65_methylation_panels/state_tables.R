# 65_methylation_panels/state_tables.R
# Read a single mark and interval type. Retain the first record of
# each coordinate where promoters or short TSS regions are duplicated.
units <- c(gene="gene body (lab sections 10/22/30)",
           prom="promoter, 1 kb upstream (state of promoter interval)",
           tss="TSS region (state of TSS interval)")
state_population <- function(calls,unit,mark,bed=FALSE) {
  d <- calls[[paste(unit,mark,sep="_")]]
  if (unit!="gene") d <- d[!d$duplicate,]
  if (bed) d$chromatin_state <- d$state_bed
  d
}
state_statistics <- function(d,unit,mark) {
  rows <- lapply(c(state_order,"ALL"),function(label) {
    x <- if (label=="ALL") d else d[d$chromatin_state==label,]
    change <- 100*x$mod_difference
    gain <- x$significant & change>0
    loss <- x$significant & change<0
    data.frame(unit=units[[unit]],mark=mark_name[[mark]],chromatin_state=label,
      n_tested=nrow(x),n_sig_up=sum(gain),n_sig_down=sum(loss),n_not_sig=sum(!x$significant),
      pct_sig_up_of_tested=100*mean(gain),pct_sig_down_of_tested=100*mean(loss),
      "pct_up_among_sig (lab metric)"=100*sum(gain)/sum(x$significant),
      mean_diff_pp_all=mean(change),median_diff_pp_all=median(change),pct_positive_all=100*mean(change>0),
      median_ctrl_level_pct=100*median(x$mean_mod_group1),
      median_num_CpG=median(x$num_contexts),median_width_bp=median(x$width_bp),check.names=FALSE)
  })
  dplyr::bind_rows(rows)
}
