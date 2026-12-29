# Rscript verification/chromatin/check_24ghi.R
# Matrix observations permit the native BigWig summation's double
# reductions (1e-10 absolute and 2e-13 relative) after restoring the
# single-precision product in 24e4. Regional log ratios permit 1e-11
# absolute. limma version is identical. Permit 1e-10 absolute for the
# moderated summaries and require each sign and BH count to match.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables/regions"
trace <- "../investigations/ub_composition/lab_trace/results"
audit <- "../reviews/opus_audit/code_delegates_1"
a <- file.path(audit,"results")
v <- file.path(audit,"verify/results")
matrices <- readRDS(file.path(out,"matrices.rds"))
summary <- fread(file.path(out,"region_stats.tsv"))
per_date <- fread(file.path(out,"by_date.tsv"))
limma <- fread(file.path(out,"limma.tsv"))
designs <- readRDS(file.path(out,"designs.rds"))
d <- factor(rep(c("2023-09-27","2024-01-03","2024-07-25","2024-07-25","2025-05-14","2025-05-14"),2))
g <- factor(rep(c("ctrl","mut"),each=6))
stopifnot(all(designs$genotype==model.matrix(~g)),all(designs[["date+genotype"]]==model.matrix(~d+g)))
for (version in c("historical","corrected")) {
  target <- if(version=="historical") trace else file.path(a,"c6_share_matrices")
  scales <- c("rnorm",if(version=="historical") c("depth_all","depth_q30u") else c("share_all","share_q30u"))
  for (s in names(matrices)) {
    for (k in scales) {
      archive <- file.path(target,paste0("region_matrix_",s,"_",sub("share","depth",k),".tsv.gz"))
      x <- copy(matrices[[s]][[k]])
      y <- fread(archive)
      libs <- names(x)[-(1:3)]
      stopifnot(identical(libs,names(y)[-(1:3)]),identical(libs,rownames(designs$genotype)))
      x[,row:=.I]
      y[,row:=.I]
      compare_tables(paste("24g",version,s,k,sep="_"),x,y,c("chrom","start","end","row"),
                     libs,atol=1e-10,rtol=2e-13,thresholds=setNames(rep(list(0),length(libs)),libs))
    }
  }
  x <- limma[scale %in% scales]
  x[,scale:=sub("^share_","depth_",scale)]
  compare_tables(paste0("24h_",version),x,file.path(target,"region_limma.tsv"),c("set","scale","design"),
                 c("offset","median_logFC","mean_logFC","frac_neg"),atol=1e-10)
}
compare_tables("24h_midpoint",limma[scale=="midpoint_readable",.(set,design,n,median_logFC,sig_up,sig_down)],
               file.path(v,"v8_limma_midpoint.tsv"),c("set","design"),"median_logFC",1e-10)
old <- summary[scale %in% c("rnorm","depth_all","depth_q30u")]
compare_tables("24g_historical",old,file.path(trace,"region_stats.tsv"),c("set","scale"),
               names(old)[5:9],1e-11)
formatted <- per_date[order(date),.(per_date=paste(sprintf("%+.3f",effect),collapse=";")),by=.(set,scale)]
stats <- merge(summary,formatted,by=c("set","scale"))
changes <- stats[grepl("^(share|depth)",scale),.(set,frag=sub(".*_","",scale),
             scale=ifelse(startsWith(scale,"depth"),"depth_fragcount(original)","readable_cov_share(corrected)"),
             n_tested,median_lfc,frac_negative,ratio_of_sums_6v6,ratio_of_sums_mean_over_dates,per_date)]
compare_tables("24g_changes",changes,file.path(a,"c2_region_stats_share.tsv"),c("set","frag","scale"),
               names(changes)[5:8],1e-11)
obs <- readRDS(file.path(out,"observations.rds"))
mid <- stats[startsWith(scale,"midpoint"),.(set,n_regions,denominator=sub("midpoint_","",scale),
              n_tested,median_lfc,frac_negative,ros_6v6=ratio_of_sums_6v6,
              ros_mean_dates=ratio_of_sums_mean_over_dates,ros_per_date=per_date)]
mid[,rows_in_file:=vapply(set,function(s)nrow(obs[[s]]$coords),integer(1))]
compare_tables("24g_midpoint",mid,file.path(v,"v2_region_midpoint_stats.tsv"),c("set","denominator"),
               names(mid)[5:8],1e-11)
all_frag <- changes[frag=="all" & set!="me3ctrl",.(set,
      scale=ifelse(startsWith(scale,"depth"),"per_fragment(original)","readable_cov_share"),
      n_tested,median=median_lfc,frac_neg=frac_negative,ros_6v6=ratio_of_sums_6v6,
      ros_mean_dates=ratio_of_sums_mean_over_dates)]
compare_tables("24g_all_fragments",all_frag,file.path(v,"v11_allfrag_genes.tsv"),c("set","scale"),
               names(all_frag)[4:7],1e-11)
closure <- fread(file.path(out,"offset_residuals.tsv"))[frag=="q30u",
              .(set,date,ros_rnorm,ros_share,ros_perfrag,offset,resid_share,resid_perfrag)]
compare_tables("24g_closure",closure,file.path(v,"v10_closure.tsv"),c("set","date"),names(closure)[3:8],1e-11)
compare_tables("24g_rounded_closure",file.path(out,"rounded_residuals.tsv"),file.path(a,"c17_f1_closure.tsv"),
               c("set","frag"),c("max_abs_original","max_abs_corrected"),1e-11)
keys <- list(tail_check=c("set","scale"),tail_check_deciles=c("set","scale","ctrl_decile"),
             density_match=c("me3_set","scale","density_decile"),
             density_match_A=c("me3_set","scale","A_density_decile"),density_match_A_dates=c("me3_set","scale","date"),
             density_readable=c("scale","A_density_per_readable_bin_decile"),
             quiet_overlay_check=c("scale","A_density_decile"))
for (k in names(keys)) {
  name <- paste0(k,".tsv")
  x <- fread(file.path("24_scale/tables/density",name),na.strings="NA")[scale!="share_q30u"]
  vars <- setdiff(names(x),c(keys[[k]],"deciles",grep("^n($|_)",names(x),value=TRUE)))
  compare_tables(paste0("24i_",k),x,file.path(trace,name),keys[[k]],vars,1e-11)
}
