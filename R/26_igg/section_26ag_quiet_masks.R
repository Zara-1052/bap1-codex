# 26_igg/section_26ag_quiet_masks.R
# Why do the IgG profiles correlate at nearly 0.97 in one check and
# 0.72 in another? Compare the masks on the same genomic windows.
# Unit: one quiet megabase with a measured H2AK119ub change.
# Inputs: 26s direct IgG measurements, 26aa cap values, 28a mask and
# 26c H2AK119ub change on each date.
# Outputs: tables/matched/ uncapped and capped profiles, arithmetic
# and geometric means, accepted windows and all correlation summaries.
# Working directory: research/R
# Rscript 26_igg/section_26ag_quiet_masks.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
root <- "26_igg/tables"
out <- file.path(root,"matched")
dir.create(out,showWarnings=FALSE)
ub <- fread("26_background/tables/maps/regional_maps_1mb_by_date.tsv.gz")[
        mark=="H2AK119ubLate" & quiet_bp>=200000L,.(ubmap=mean(lr),n_dates=.N),by=.(chrom,mb)]
stopifnot(all(ub$n_dates==4L))
caps <- fread(file.path(root,"masks/class_variants.tsv"))[mask=="bl+cre" & cap=="cap9999"]
masks <- "28_specificity/tables/pools"
tracks <- c(igg1="IgGnegCtrl1",igg2="IgGnegCtrl2")
rules <- c("quiet_all","quiet_minus_bl_cre","quiet_minus_bl_cre_cap9999")

# 26ag.1  Count each quiet bin before and after the two exclusions ----
# The cap is a percentile of all readable bins after the exclusions,
# including zeros. The denominator is the total in quiet bins only.
regional <- list()
for (chr in mouse_autosomes) {
  d <- readRDS(file.path(masks,paste0(chr,".rds")))
  mb <- (seq_along(d$lab)-1L)%/%20000L
  n <- length(mb)%/%20000L+1L
  x <- lapply(tracks,function(name)readRDS(file.path(root,"per_base",paste0(name,"_",chr,".rds"))))
  for (rule in rules) {
    keep <- as.integer(d$lab)<2L
    if (rule!="quiet_all") keep <- keep & !d$cre & !d$blacklist
    part <- data.table(variant=rule,chrom=chr,mb=seq_len(n)-1L,
                       quiet_bins=tabulate(mb[keep]+1L,n))
    for (name in names(tracks)) {
      limit <- if(rule=="quiet_minus_bl_cre_cap9999") caps[track==name,capval] else Inf
      intensity <- pmin(as.numeric(x[[name]][keep]),limit)
      totals <- rowsum(intensity,mb[keep],reorder=FALSE)
      by_window <- numeric(n)
      by_window[as.integer(rownames(totals))+1L] <- totals[,1L]
      part[,(name):=by_window]
    }
    regional[[paste(chr,rule)]] <- part
  }
}
all <- rbindlist(regional)
for (name in names(tracks)) {
  all[,(paste0(name,"_enr")):=(get(name)/sum(get(name)))/(quiet_bins/sum(quiet_bins)),by=variant]
}
all[ub,on=c("chrom","mb"),ubmap:=i.ubmap]
all[,included:=is.finite(ubmap) & is.finite(igg1_enr) & is.finite(igg2_enr) & igg1_enr>0 & igg2_enr>0]
print(all[,.(tested=sum(included),omitted=sum(!included)),by=variant])

# 26ag.2  Separate two scaling choices that used the same mask ----
# The first verifier averaged logs. The follow-up used the log of
# the arithmetic mean of linear enrichments. Keep both estimates.
complete <- all[included==TRUE]
complete[,c("l1","l2"):=list(log2(igg1_enr),log2(igg2_enr))]
complete[,c("geometric","arithmetic","ratio"):=list((l1+l2)/2,log2((2^l1+2^l2)/2),l2-l1)]
ranked <- function(x,y) cor(x,y,method="spearman")
original <- complete[variant=="quiet_all",.(n=.N,pearson_mean_vs_map=cor(geometric,ubmap),
  spearman_mean_vs_map=ranked(geometric,ubmap),pearson_igg1_vs_map=cor(l1,ubmap),
  pearson_igg2_vs_map=cor(l2,ubmap),pearson_ratio21_vs_map=cor(ratio,ubmap),
  pearson_igg1_vs_igg2=cor(l1,l2),sd_log2_igg_mean=sd(geometric),sd_log2_igg1=sd(l1))]
alternate <- complete[,.(n=.N,sd_l1=sd(l1),sd_l2=sd(l2),r_igg1_igg2=cor(l1,l2),
      rho_igg1_igg2=ranked(l1,l2),r_mean_vs_map=cor(arithmetic,ubmap),
      rho_mean_vs_map=ranked(arithmetic,ubmap),r_ratio21_vs_map=cor(ratio,ubmap)),by=variant]
print(original)
print(alternate)
write_precise(all,file.path(out,"quiet_all_windows.tsv.gz"))
write_precise(complete,file.path(out,"quiet_inputs.tsv.gz"))
write_precise(original,file.path(out,"mb_map_corr_verify.tsv"))
write_precise(alternate,file.path(out,"mb_shape_masked.tsv"))
cat("Saved the paired mask and averaging checks in",out,"\n")
