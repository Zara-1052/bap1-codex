# 65_gst_young/section_65gy12_adult_heterogeneity.R
# Do the two larger adult collections agree on the sign and location of GST changes?
# Unit    A fixed autosomal adult peak, matched by its original row identifier.
# Inputs  65gy01 annotations, 65gy03 DESeq2 tables and all 96 model summaries,
#         65gy06 power results.
# Outputs 65_gst_young/tables/ run_term.tsv, adult_replicated.rds, summary_calls.tsv,
#         calls_by_design.tsv, dispersion_by_design.tsv and subset_distribution.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_young/section_65gy12_adult_heterogeneity.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_young/count_models.R")
peaks <- gst_region("adult")
lab <- peaks$FDR<threshold
definitions <- c("adult14","adult14_run","a250917_5v5","a250724_2v2","adult16_run")
records <- results <- list()

# 1. Are additional adjusted calls new significant regions, or do
# they replace old ones? Retain all windows before taking overlaps.
for (label in definitions) {
  fit <- age_fit("adult",label)$table
  i <- match(peaks$rid,fit$rid)
  stopifnot(!anyDuplicated(fit$rid),sum(!is.na(i))==nrow(fit))
  hit <- !is.na(i) & fit$padj[i]<threshold
  both <- hit & lab
  up <- hit & fit$lfc[i]>0
  records[[label]] <- data.frame(peaks[c("rid","chrom","a","b")],tested=!is.na(i),
     lab=lab,Fold=peaks$Fold,hit,lfc=fit$lfc[i],padj=fit$padj[i])
  results[[label]] <- data.frame(item=paste0("calls_",label),n=sum(hit),up=sum(up),down=sum(hit)-sum(up),
      overlap_with_lab=sum(both),frac_of_lab=sum(both)/sum(lab),
      sign_agree_with_lab=mean(sign(fit$lfc[i[both]])==sign(peaks$Fold[both])))
}
results$lab <- data.frame(item="calls_lab_archived_autosomal",n=sum(lab),
                 up=sum(lab & peaks$Fold>0),down=sum(lab & peaks$Fold<0))
saveRDS(records,file.path(young_tables,"adult_replicated.rds"))

# 2. Compare maximum-likelihood estimates directly across dates.
# The called subset here used both dates for selection.
a <- records$a250917_5v5
b <- records$a250724_2v2
stopifnot(identical(a$rid,b$rid))
for (scope in c("all_regions","lab_sig")) {
  ok <- is.finite(a$lfc) & is.finite(b$lfc)
  if (scope=="lab_sig") ok <- ok & lab
  x <- a$lfc[ok]
  y <- b$lfc[ok]
  results[[scope]] <- data.frame(item=paste0("lfc_250917_vs_250724_",scope),n=sum(ok),
        pearson=cor(x,y),spearman=cor(x,y,method="spearman"),sign_agree=mean(sign(x)==sign(y)))
}
for (name in c("a250917_5v5","a250724_2v2")) {
  other <- setdiff(c("a250917_5v5","a250724_2v2"),name)
  first <- records[[name]]
  second <- records[[other]]
  eligible <- first$hit
  same <- !is.na(second$lfc) & sign(first$lfc)==sign(second$lfc)
  results[[paste(name,other)]] <- data.frame(item=paste0(name,"_calls_in_",other),
     n=sum(eligible),same_sign=mean(same[eligible]),also_sig_same_sign=sum(eligible & same & second$hit))
}
summary <- bind_rows(results)
print(summary)
write_precise(summary,file.path(young_tables,"run_term.tsv"))

# 3. Compare methods in a common order. The tested denominator is
# allowed to differ by method and region set. Keep it in the long table.
sets <- c("adult","p12","p13","union")
calls <- bind_rows(lapply(sets,function(id) read_gst(paste0("calls_",id,".tsv"),young_tables)))
stopifnot(!anyDuplicated(calls[c("method","design","set")]),all(calls$n_calls==calls$up+calls$down))
display <- calls %>% mutate(result=sprintf("%d (%d/%d)",n_calls,up,down)) %>%
    dplyr::select(method,design,set,result) %>% tidyr::pivot_wider(names_from=set,values_from=result)
dispersion <- calls %>% filter(!is.na(common_disp)) %>% dplyr::select(method,design,set,common_disp) %>%
    tidyr::pivot_wider(names_from=set,values_from=common_disp)
power <- read_gst("power_adult.tsv",young_tables)
ranges <- power %>% group_by(design) %>% summarise(n=n(),mean=mean(n_calls),sd=sd(n_calls),min=min(n_calls),
     q10=quantile(n_calls,.10),median=median(n_calls),q90=quantile(n_calls,.90),max=max(n_calls),
     frac_zero=mean(n_calls==0),.groups="drop")
print(display,width=Inf,n=Inf)
print(ranges)
write_precise(calls,file.path(young_tables,"summary_calls.tsv"))
write_precise(display,file.path(young_tables,"calls_by_design.tsv"))
write_precise(dispersion,file.path(young_tables,"dispersion_by_design.tsv"))
write_precise(ranges,file.path(young_tables,"subset_distribution.tsv"))
cat("Saved the adult comparison and fixed-set summaries in",young_tables,"\n")
