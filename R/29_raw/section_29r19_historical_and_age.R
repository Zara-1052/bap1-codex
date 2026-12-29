# 29_raw/section_29r19_historical_and_age.R
# How do raw adult intervals agree with earlier peak calls and how does the genotype effect change with age?
# Unit    a historical full-width interval, or a tested summit with an age-by-genotype estimate
# Inputs  29r11 original intervals, 29r13 adult changes, 29r15 joint fits, 29r18 age-specific summaries
# Outputs 29_raw/tables/precision/ historical concordances, interaction summaries and linked per-age estimates
# From research/R in mariner_env run
# Rscript 29_raw/section_29r19_historical_and_age.R

library(data.table)
setDTthreads(1L)
source("29_raw/me3_states.R")
out <- raw_space
historic <- raw_table("adult","historic_map30.tsv.gz")
changes <- raw_table("adult","change.tsv.gz")[population=="historic"]
primary <- raw_table("adult","site_map30.tsv.gz")
young <- raw_table("early","site_map30.tsv.gz")
interaction <- as.data.table(tsv_decimal(file.path(out,"raw_interaction.tsv.gz")))
stopifnot(!anyDuplicated(historic$landmark),identical(primary$landmark,young$landmark))

# 29r19.1  Restrict the earlier calls only where the question requires it ----
# Keep untested intervals in each family. Distinguish concordance
# with the original sign, concordance in significant intervals and
# the narrower comparison of intervals overlapping a gain summit.
settings <- unique(changes[,.(mode,scale,model,filter)])[order(mode,scale,model,filter)]
comparisons <- list()
for (i in seq_len(nrow(settings))) {
  rule <- settings[i]
  z <- changes[mode==rule$mode & scale==rule$scale & model==rule$model & filter==rule$filter]
  stopifnot(!anyDuplicated(z$landmark))
  k <- match(historic$landmark,z$landmark)
  x <- copy(historic)
  x[,logFC:=z$logFC[k]]
  x[,testfdr:=z$FDR[k]]
  for (name in c("all","gain")) {
    y <- if (name=="gain") x[gain_summit==TRUE] else x
    tested <- is.finite(y$logFC)
    clear <- y$FDR<.05
    called <- tested & y$testfdr<.05
    agree <- tested & y$logFC*y$Fold>0
    counts <- data.table(group=name,n=nrow(y),n_tested=sum(tested),n_original=sum(clear),
           n_in_original_tested=sum(clear & tested),rho_original=cor(y$logFC[tested],y$Fold[tested],method="spearman"),
           n_positive=sum(tested & y$logFC>0),n_up=sum(called & y$logFC>0),n_down=sum(called & y$logFC<0),
           agree=sum(agree),agree_at_original=sum(agree & clear),both=sum(called & clear),
           agree_at_both=sum(called & clear & agree))
    comparisons[[length(comparisons)+1L]] <- cbind(data.table(stage="adult"),rule,counts)
  }
}
historical <- rbindlist(comparisons)
print(historical[group=="all",.(mode,scale,n,n_tested,both,agree_at_both,rho_original)])
write_precise(historical,file.path(out,"raw_adult_historic_summary.tsv"))

# 29r19.2  Summarize the interaction in every predefined subgroup ----
# A positive interaction means a larger mutant-minus-control change
# in adults. This can reflect attenuation of an early loss. Read
# both age-specific effects alongside the direct interaction test.
tests <- unique(interaction[,.(mode,scale)])[order(mode,scale)]
results <- list()
for (i in seq_len(nrow(tests))) {
  design <- tests[i]
  z <- interaction[mode==design$mode & scale==design$scale]
  stopifnot(!anyDuplicated(z$landmark))
  k <- match(primary$landmark,z$landmark)
  y <- copy(primary)
  y[,interaction:=z$logFC[k]]
  y[,q_age:=z$FDR[k]]
  y[,q_age2:=z$fdr_twofold[k]]
  by_group <- rbindlist(lapply(panel_groups(y),function(index) {
    g <- y[index]
    measured <- is.finite(g$interaction)
    positive <- measured & g$interaction>0
    negative <- measured & g$interaction<0
    v <- g$interaction[measured]
    data.table(n=nrow(g),n_tested=sum(measured),increase=sum(positive),decrease=sum(negative),
        up=sum(positive & g$q_age<.05),down=sum(negative & g$q_age<.05),
        up2=sum(positive & g$q_age2<.05),down2=sum(negative & g$q_age2<.05),
        p10=quantile(v,.1),median=median(v),p90=quantile(v,.9))
  }),idcol="group")
  results[[i]] <- cbind(design,by_group)
  if (design$mode=="map30" && design$scale=="depth") {
    sites <- y[,.(landmark,chrom,center,primary,top,new_site,interaction,q_age,q_age2)]
    columns <- c("logFC","FDR","ref_ctrl","ref_mut","gain","loss","positive_both","negative_both")
    for (age in age_sets) {
      panel <- if (age=="early") young else primary
      values <- panel[,..columns]
      sites[,(paste0(age,"_",columns)):=values]
    }
    print(sites[new_site==TRUE,.(landmark,early_logFC,adult_logFC,interaction,q_age)][1:4])
    write_precise(sites,file.path(out,"raw_age_sites.tsv.gz"))
  }
}
summaries <- rbindlist(results)
print(summaries[group %in% c("primary","primary_new_peak"),.(mode,scale,group,n,n_tested,up,down,up2,down2)])
write_precise(summaries,file.path(out,"raw_interaction_summary.tsv"))
cat("Saved historical interval and age comparisons under",out,"\n")
