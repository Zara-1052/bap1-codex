# 65_gst_runs/section_65gc03_disjoint_samples.R
# Does the direction selected across dates recur in an adult and two P12 libraries from April?
# Unit    An age-table region in one genotype. Ratios are log2 differences
#         of normalized means with a pseudocount of one on each mean.
# Inputs  65ga06 sample labels, 65gc01 joined regions and normalized CSVs.
# Outputs 65_gst_runs/tables/ age_ratios.tsv, age_replication.tsv,
#         age_null_w.tsv, peer_summary.tsv, age_models/*/age_ratios.rds.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_runs/section_65gc03_disjoint_samples.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/age_ratios.R")
level <- 10
reports <- replication <- peers <- list()

# 1. Start with the two disjoint comparisons. The D and W library
# sets are independent of each other, but the historical mean-count
# screen uses all 15 libraries. Test independent screens in 65gc04.
for (g in c("ctrl","mut")) {
  data <- age_counts(g)
  x <- data$x
  sample <- data$samples
  region <- data$regions
  lib <- data$groups
  D <- log_ratio(x,lib$sep,lib$p13)
  W <- log_ratio(x,lib$apr,lib$p12)
  keep <- rowMeans(x)>=level
  D_libraries <- c(lib$sep,lib$p13)
  W_libraries <- c(lib$apr,lib$p12)
  stopifnot(!length(intersect(D_libraries,W_libraries)))
  cat(g,sum(keep),"of",length(keep),"regions pass the mean-count screen\n")
  print(head(data.frame(region[keep,key],D=D[keep],W=W[keep])))
  for (k in 1:2) for (s in c(1,-1)) {
    label <- if (s==1) "adult-higher" else "young-higher"
    selected <- keep & s*D>k
    name <- paste0("age_x_run ",label,", |log2 ratio| > ",k)
    replication[[paste(g,s,k)]] <- data.frame(genotype=g,selection=name,n=sum(selected),
        same=sum(sign(W[selected])==s),frac_W_same_sign=mean(sign(W[selected])==s),
        median_D=median(D[selected]),median_W=median(W[selected]),slope=NA_real_,r=NA_real_)
  }
  linked <- sign(W[keep])==sign(D[keep])
  replication[[g]] <- data.frame(genotype=g,selection="all regions mean >= 10: slope of W on age_x_run",n=sum(keep),
        same=sum(linked),frac_W_same_sign=mean(linked),median_D=NA_real_,median_W=NA_real_,
        slope=slope(D[keep],W[keep]),r=cor(D[keep],W[keep]))

  # 2. Compare dates within each age and all ages pooled. The final
  # four columns describe every laboratory call, including calls at
  # which the mean is less than 10. They use a different denominator.
  groups <- with(lib,list(
    "age_all (lab: adult 8 vs young 7)"=list(c(p90,sep,apr),c(p13,p12)),
    "W_260404 (260404 adult 1 vs 260404 P12 2)"=list(apr,p12),
    "run_young (260226 P13 5 vs 260404 P12 2)"=list(p13,p12),
    "run_adult (250917 adult 5 vs 250724 P90 2)"=list(sep,p90),
    "run_adult2 (250917 adult 5 vs 260404 adult 1)"=list(sep,apr),
    "age_x_run (250917 adult 5 vs 260226 P13 5)"=list(sep,p13)))
  higher <- region$call==1
  lower <- region$call== -1
  ratios <- list()
  for (label in names(groups)) {
    pair <- groups[[label]]
    y <- log_ratio(x,pair[[1]],pair[[2]])
    ratios[[label]] <- y
    reports[[paste(g,label)]] <- data.frame(genotype=g,ratio=label,n_a=length(pair[[1]]),n_b=length(pair[[2]]),
       n_regions=sum(keep),sd=sd(y[keep]),median=median(y[keep]),frac_abs_gt1=mean(abs(y[keep])>1),
       r_with_lab_age=cor(y[keep],region$adult_fold[keep]),n_adult_higher=sum(higher),n_young_higher=sum(lower),
       agree_lab_adult_higher=mean(y[higher]>0),agree_lab_young_higher=mean(y[lower]<0),
       median_at_lab_adult_higher=median(y[higher]),median_at_lab_young_higher=median(y[lower]))
  }

  # 3. One library compared to two peers is noisy. Enumerate all
  # such contrasts among the five September adults and separately
  # among the five P13s. W is always one minus two in this section.
  null <- peer_tests(x[keep,],lib)
  null$D_obs <- D[keep]
  null$W_obs <- W[keep]
  stopifnot(ncol(null$d)==60L,ncol(null$w)==60L)
  print(head(null$key,2),row.names=FALSE)
  stats <- function(d,w,label,kind) {
    selected <- d>1
    data.frame(genotype=g,kind,ratio=label,n_expr=length(d),sd=sd(w),
         frac_positive_all=mean(w>0),slope_on_D=slope(d,w),r_with_D=cor(w,d),
         n_D_adult_gt2fold=sum(selected),frac_positive_at_D_adult_gt2fold=mean(w[selected]>0))
  }
  observed <- stats(D[keep],W[keep],"W: 260404 adult vs 260404 P12 x2","observed")
  peers[[g]] <- observed
  print(observed)
  for (i in seq_len(ncol(null$d))) {
    peers[[paste(g,i)]] <- stats(null$d[,i],null$w[,i],null$key$ratio[i],"null")
  }
  saveRDS(list(keep=keep,groups=groups,ratios=ratios,null=null),
          file.path(run_tables,"age_models",g,"age_ratios.rds"))
}
comparison <- bind_rows(replication)
print(comparison)
all_peers <- bind_rows(peers)
summary <- all_peers %>% group_by(genotype,kind) %>% summarise(n=n(),
    across(c(sd,frac_positive_all,slope_on_D,r_with_D,frac_positive_at_D_adult_gt2fold),
           list(median=median,min=min,max=max)),.groups="drop")
print(summary,width=Inf)
write_precise(bind_rows(reports),file.path(run_tables,"age_ratios.tsv"))
write_precise(comparison,file.path(run_tables,"age_replication.tsv"))
write_precise(all_peers,file.path(run_tables,"age_null_w.tsv"))
write_precise(summary,file.path(run_tables,"peer_summary.tsv"))
cat("Saved region ratios and every peer comparison in",run_tables,"\n")
