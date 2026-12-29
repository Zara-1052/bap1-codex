# Rscript verification/chromatin/check_22ghi.R from research/R
# Exact joined peaks, counts, membership counts and cut decisions.
# Allow 2e-11 for log2 ratios and weighted averages and 2e-12 relative
# for scaled counts (profiles are in midpoints per million). The leak
# check was printed with a fixed six digits after the decimal point.
source("verification/chromatin/compare_tables.R")
out <- "22_ubiquitin/tables"
ref <- "../investigations/temporal_order/results"
for (historical in c(FALSE,TRUE)) {
  id <- if(historical) "half" else "all"
  measured <- file.path(out,if(historical)"historical" else "","temporal")
  path <- function(file) if(historical) file.path(ref,"superseded",paste0(file,".halfpair")) else file.path(ref,file)
  original <- function(file) {
    f <- path(file)
    if (endsWith(f,".gz.halfpair")) fread(cmd=paste("gzip -dc",shQuote(f))) else fread(f,na.strings=c("","NA"))
  }
  rows <- original("libraries.tsv")
  compare_tables(paste0("22g_",id,"_libraries"),file.path(measured,"libraries.tsv"),rows[,!"path"],"name")
  compare_tables(paste0("22g_",id,"_counts"),file.path(measured,"peak_counts.tsv.gz"),original("peak_counts.tsv.gz"),"id")
  effects <- original("element_effects.tsv.gz")
  compare_tables(paste0("22g_",id,"_effects"),file.path(measured,"element_effects.tsv.gz"),effects,"id",
                 setdiff(names(effects),c("id","base_ok")),atol=2e-11,rtol=2e-12,
                 thresholds=list(adult_ub=c(-.5,-.15,.15,.5),adult_ac=c(-.5,-.15,.15,.5)))
  compare_tables(paste0("22g_",id,"_groups"),file.path(measured,"heldout_groups.tsv"),original("heldout_groups.tsv"),
                 c("ub_sel","ac_sel","group"),c("adult_ub_heldout","adult_ac_heldout","p12_ub","p12_ac",
                                              "ctrl_dev_ub","ctrl_dev_ac"),2e-11)
  full <- path("heldout_summary.tsv")
  headers <- fread(full,header=FALSE,nrows=2L)
  old <- fread(full,header=FALSE,skip=3L)
  setnames(old,c("group",paste(as.character(headers[1,-1]),as.character(headers[2,-1]),sep=".")))
  summary <- melt(old,id.vars="group",variable.factor=FALSE)
  summary[,quantity:=sub("\\..*","",variable)]
  summary[,statistic:=sub(".*\\.","",variable)]
  wide <- dcast(summary,group+quantity~statistic,value.var="value")
  compare_tables(paste0("22g_",id,"_summary"),file.path(measured,"heldout_summary.tsv"),wide,
                 c("group","quantity"),c("min","mean","max"),2e-11)
  compare_tables(paste0("22g_",id,"_dates"),file.path(measured,"effects_by_date.tsv"),original("effects_by_date.tsv"),
                 c("mark","age","date","group"),"effect",2e-11)
  compare_tables(paste0("22h_",id,"_strata"),file.path(measured,"level_strata.tsv"),original("level_strata.tsv"),
                 c("q","stratifier","split"),c("ub_eff_heldout","ac_eff","p12_ub","p12_ac","dev_ub","dev_ac"),2e-11)
  # Adult inputs were common to the historical and corrected peak profiles.
  compare_tables(paste0("22i_",id,"_profiles"),file.path(out,"temporal/summit_profiles.tsv.gz"),
                 original("summit_profiles.tsv.gz"),c("name","len","pos"),"per_M_readable",2e-11,2e-12)
  compare_tables(paste0("22i_",id,"_zones"),file.path(out,"temporal/summit_zone_effects.tsv"),
                 original("summit_zone_effects.tsv"),c("mark","len","zone"),
                 c("log2_mut_ctrl_mean","min","max","ctrl_per_M","mut_per_M"),2e-11,2e-12)
}
compare_tables("22h_figure",file.path(out,"temporal/figure_panelD.tsv"),
               "../investigations/ub_composition/results/figure_panelD.tsv","q",c("ub","ac"),2e-11)
compare_tables("22h_devac",file.path(out,"temporal/level_strata_devac_leak.tsv"),
               "../reviews/opus_audit/fix_rerun/results/level_strata_devac_leak.tsv","q",
               c("dev_ac_all_ctrls","dev_ac_heldout_ctrls","difference"),5.000001e-7)
