# Rscript verification/chromatin/check_25rs.R
# Recompute every plotted row independently from archived data for the
# recorded and earlier cohorts. Require exact displayed points and flags.
# Allow 1e-12 absolute for mean bars formed by double log calculations.
source("verification/chromatin/compare_tables.R")
u <- "../investigations/ub_composition"
oa <- file.path(u,"other_assays/results")
out <- "25_assays/tables/plots"
points <- fread(file.path(out,"class_points.tsv"),na.strings="NA")
bars <- fread(file.path(out,"class_means.tsv"))
x <- fread(file.path(oa,"pair_table.tsv"),na.strings=c("NA",""))[route=="pairs"]
flags <- fread(file.path(oa,"snr_diagnostic.tsv"))[unit_type=="pair"]
flags[,assay:=sub("[|].*","",assay)]
top <- c("quiet_inter","quiet_genic","flank","ub_other","active","bivalent","me3_only","ov_up","ov_down","hox")
bottom <- paste0("adj_",top[4:10])
for (v in c("pooled","recorded")) {
  data <- melt(x,id.vars=c("assay","unit"),measure.vars=c(top,bottom),variable.factor=FALSE,
               variable.name="quantity")
  data[,group:=sub("^adj_","",quantity)]
  data[,conditional:=FALSE]
  for (id in unique(x$assay)) for (g in top[4:9]) {
    low <- any(flags[assay==id][[paste0("unstable_",g)]])
    data[assay==id & quantity==paste0("adj_",g),conditional:=low]
  }
  data[,status:=fcase(!is.finite(value),"missing",conditional,"low enrichment",
                      v=="recorded" & startsWith(unit,"260430"),"earlier preparation",default="included")]
  data[,shown:=is.finite(value)]
  data[,position:=ifelse(quantity %in% top,match(quantity,top),match(quantity,bottom))]
  data[shown==TRUE,offset:=if(.N>1L) seq(-.13,.13,length.out=.N) else 0,by=.(assay,quantity)]
  data[,x:=position+offset]
  compare_tables(paste0("25r_points_",v),points[version==v,names(data),with=FALSE],data,c("assay","unit","quantity"))
  means <- data[status=="included",.(n=.N,estimate=mean(value)),by=.(assay,quantity)]
  ref <- bars[version==v,.(assay,quantity=ifelse(scale=="raw",group,paste0("adj_",group)),n,estimate)]
  compare_tables(paste0("25r_bars_",v),ref,means,c("assay","quantity"),"estimate",1e-12)
}
poly <- fread(file.path(out,"polycomb_means.tsv"))
for (suffix in c("",".halfpair",".preaudit")) {
  name <- paste0("figure_polycomb_data.tsv",suffix)
  file <- if (nzchar(suffix)) file.path(u,"results/superseded",name) else file.path(u,"results",name)
  original <- fread(file)
  reported <- poly[version==if(nzchar(suffix))"pooled" else "recorded"]
  reported[,panel:=paste0(panel," (",n_units,ifelse(n_units==3," 260810","")," pairs, raw shares)")]
  # The recorded table identifies sensitivity rows by a separate key.
  reported[included==FALSE,panel:=unique(original[startsWith(panel,"Sensitivity"),panel])]
  compare_tables(paste0("25s_data",suffix),reported[,names(original),with=FALSE],original,c("panel","class"),
                 c("mean","min","max"),1e-12)
}
old <- fread(file.path(u,"results/me3_selection_check.tsv"))
current <- fread(file.path(out,"polycomb_selection.tsv"))
compare_tables("25s_selection",current[,.(date,set,domain_minus_quiet=value)],
               old[,.(date,set,domain_minus_quiet)],c("date","set"),"domain_minus_quiet",1e-12)
check <- current[,.(dates=.N,mean=mean(value)),by=region]
compare_tables("25s_selection_means",file.path(out,"polycomb_selection_means.tsv"),check,"region","mean",1e-12)
print(points[version=="recorded",.N,by=.(scale,status)])
cat("Confirmed 19050 of 19105 surveyed elements passed the panel D base filter\n")
temporal <- fread("22_ubiquitin/tables/temporal/element_effects.tsv.gz")
stopifnot(nrow(temporal)==19105L,sum(temporal$base_ok)==19050L)
