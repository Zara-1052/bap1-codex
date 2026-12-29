# 29_me1_design/section_29md11_collection_agreement.R
# Which H3K27me1 associations agree across collections, normalization methods or the older report?
# Unit    one jointly fitted region, or a full set of source-selected calls assessed in another design
# Inputs  29md01 interval rosters and 29md02 observed and omitted fits
# Outputs 29_me1_design/tables/ me1 agreement, chromosome omissions, positive supports and validation rates
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md11_collection_agreement.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/effect_comparisons.R")
out <- me1_root
pairs <- list()
for (norm in scales) {
  comparisons <- data.table(first=paste0(norm,"_",c("P63",rep("main",4L))),
                            second=paste0(norm,"_",c("P78","group","collection","P63","P78")))
  released <- data.table(first=paste0(norm,"_",c("main","group","P63","P78")),second="archive")
  pairs[[norm]] <- rbind(comparisons,released)
}
normalization <- data.table(first=paste0("depth_",me1_rules),second=paste0("TMM_",me1_rules))
tests <- rbindlist(c(pairs,list(normalization)))
print(tests[1:4])

# 29md11.1  Ask about the intersection and the excluded denominator ----
# Estimate agreement among jointly observed intervals, then
# report what proportion is lost by the intersection. A change
# in normalization also affects the number of significant calls.
for (region in c("coding","ref_raw")) {
  inputs <- fit_profiles(region)
  d <- inputs$d
  models <- inputs$profiles
  results <- jackknife <- list()
  support <- d[,.(id,chrom)]
  for (i in seq_len(nrow(tests))) {
    pair <- tests[i]
    a <- models[[pair$first]]
    b <- models[[pair$second]]
    use <- is.finite(a$logFC) & is.finite(b$logFC)
    support[,(paste(pair$first,pair$second,sep="_vs_")):=use]
    x <- a$logFC[use]
    y <- b$logFC[use]
    first <- a$q[use]<.05
    second <- b$q[use]<.05
    both <- first & second
    key <- cbind(scope=region,pair)
    counts <- data.table(n_total=nrow(d),n_both=sum(use),n_not_both=sum(!use),
       n_first=sum(first),n_second=sum(second),same_sign=sum(x*y>0),both_selected=sum(both),
       same_both=sum(both & x*y>0),reverse_both=sum(both & x*y<0),
       median_first=median(x),median_second=median(y))
    values <- model_agreement(x,y,d$chrom[use])
    results[[i]] <- cbind(key,counts,values$summary)
    jackknife[[i]] <- cbind(key,values$drop)
  }

  # 29md11.2  Take each selected set to the other model without reselection ----
  # The interaction tests a shift between dates, distinct
  # from the sign of either date's genotype effect.
  confirmed <- list()
  for (norm in scales) for (selection in selected_calls(models,norm)) {
    for (target in c("main","P63","P78","interaction")) {
      requested <- selection$use
      x <- models[[paste(norm,target,sep="_")]][requested]
      eligible <- x[is.finite(logFC)]
      v <- selection$sign*eligible$logFC
      significant <- eligible$q<.05
      strong <- eligible$q_above_half<.05
      confirmed[[length(confirmed)+1L]] <- data.table(scope=region,norm,source=selection$label,
           direction=selection$direction,selected=length(requested),target,eligible=length(v),
           low_count=length(requested)-length(v),same=sum(v>0),opposite=sum(v<0),
           same_above_half=sum(v>.5),opposite_above_half=sum(v< -.5),
           same_sig=sum(v>0 & significant),opposite_sig=sum(v<0 & significant),
           same_sig_half=sum(v>0 & strong),opposite_sig_half=sum(v<0 & strong),median_signed=median(v))
    }
  }
  prefix <- file.path(out,paste0("me1_",region,"_"))
  table <- rbindlist(results)
  print(table[first=="depth_P63" & second=="depth_P78"])
  write_precise(table,paste0(prefix,"agreement.tsv"))
  write_precise(rbindlist(jackknife),paste0(prefix,"jackknife.tsv.gz"))
  write_precise(support,paste0(prefix,"shared_intervals.tsv.gz"))
  write_precise(rbindlist(confirmed),paste0(prefix,"validation.tsv"))
}
cat("Saved both interval definitions in",out,"\n")
