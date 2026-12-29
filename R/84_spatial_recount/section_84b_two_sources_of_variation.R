# 84_spatial_recount/section_84b_two_sources_of_variation.R
# Is the spatial difference consistent across autosomes and measured pools?
# Unit: mutant minus control, or a difference of those changes, in points.
# Inputs: 84a individual contrasts.
# Outputs: 84_spatial_recount/tables/{recount,key_estimates,ch_weights}.tsv
# Working directory: research/R
# Rscript 84_spatial_recount/section_84b_two_sources_of_variation.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/recount_design.R")
individual <- readRDS(file.path(audit_tables,"individual.rds"))
measures <- c("T","M","H","share","CAC","CC")
ch <- c("CAC","CC")

# 1. Give each allocation equal weight within the evaluated pair.
# The four-group analysis rotates dates. The earlier windows can
# change the screen at the other age without changing this pair.
pools <- individual %>% group_by(panel,stage,zone,group,pair,drop) %>%
  summarise(n=n(),across(all_of(measures),mean),.groups="drop")
stopifnot(all(pools$n==ifelse(pools$panel=="main",24L,2L)))
print(filter(pools,panel=="main",stage=="adult",zone=="core",group=="U",drop==0))

# 2. The EM-seq files are shared by all allocations. A change in
# weights can change the answer. Keep the four weighted estimates to
# diagnose this, but suppress pool intervals for every EM-seq result.
reweighted <- pools %>% filter(stage=="adult",drop==0) %>%
  group_by(panel,zone,group) %>%
  summarise(across(all_of(ch),list(low=min,high=max,range=~diff(range(.x)))),.groups="drop")
print(filter(reweighted,zone=="core"))
write_precise(reweighted,file.path(audit_tables,"ch_weights.tsv"))

# 3. Subtract profiles before calculating intervals. Preserve identical
# row order in each arm and band. A positive interaction means a larger
# A-associated change in the presence of a U rise.
contrast_arms <- function(d,design) {
  arm <- split(d,d$group)
  ix <- lapply(arm,function(x) paste(x$pair,x$drop))
  stopifnot(all(vapply(ix,identical,TRUE,ix[[1]])))
  x <- lapply(arm,function(a) as.matrix(a[measures]))
  if (design=="raw_U") return(c(x,list(KR_vs_Ac=x$KR-x$Ac)))
  c(x,list(A_vs_U=x$A-x$U,U_vs_neither=x$U-x$neither,
           both_vs_A=x$both-x$A,A_vs_neither=x$A-x$neither,
           both_vs_U=x$both-x$U,interaction=x$both-x$U-x$A+x$neither))
}
profile <- function(design,age) {
  d <- pools %>% filter(panel==design,stage==age) %>% arrange(pair,drop)
  by_band <- split(d,d$zone)
  by_band <- lapply(by_band,contrast_arms,design=design)
  difference <- function(a,b) Map("-",by_band[[a]],by_band[[b]])
  c(by_band,list(core_minus_outer=difference("core","outer"),
                 core_minus_mid=difference("core","mid"),
                 mid_minus_outer=difference("mid","outer")))
}
adult <- profile("main","adult")
contrast <- matrix(adult$core$A_vs_neither[,"T"],ncol=4L)
colnames(contrast) <- measured_pairs
print(head(contrast))

# 4. Average the four contrasts within each omission. The t interval
# on 18 df describes genomic variation under fixed weights. The second
# uses four observed pool differences (3 df). Both are diagnostics,
# since a pool can enter another assignment during selection.
summarize_change <- function(value,metric,age) {
  z <- matrix(value,ncol=4L)
  stopifnot(nrow(z)==20L,all(is.finite(z)))
  center <- rowMeans(z)
  effect <- center[1]
  deletion <- center[-1]
  genomic <- qt(.975,18)*sqrt(18/19*sum((deletion-mean(deletion))^2))
  observed <- z[1, ]
  if (metric %in% ch) observed[] <- NA_real_
  by_pool <- qt(.975,3)*sd(observed)/sqrt(4)
  label <- if (metric %in% ch) metric else paste(age,metric,sep="_")
  data.frame(outcome=label,effect,genome_lo=effect-genomic,genome_hi=effect+genomic,
             pool_lo=effect-by_pool,pool_hi=effect+by_pool,
             F1=observed[1],F2=observed[2],M1=observed[3],M2=observed[4])
}
print(summarize_change(as.vector(contrast),"T","adult"))
report_profiles <- function(design,age) {
  x <- profile(design,age)
  metrics <- if (age=="adult") measures else setdiff(measures,ch)
  estimates <- list()
  for (zone in names(x)) for (comparison in names(x[[zone]])) {
    d <- x[[zone]][[comparison]]
    rows <- lapply(metrics,function(m) summarize_change(d[,m],m,age))
    estimates[[paste(zone,comparison)]] <- data.frame(design,comparison,zone,bind_rows(rows))
  }
  bind_rows(estimates)
}
results <- bind_rows(report_profiles("main","P12"),report_profiles("main","adult"),
                     report_profiles("raw_U","P12"),report_profiles("raw_U","adult"))
key <- results %>% filter(comparison %in% c("U_vs_neither","both_vs_A","A_vs_U","KR","Ac","KR_vs_Ac"),
                           zone %in% c("core","mid","outer","core_minus_outer"),outcome %in% c("adult_T","CAC"))
print(filter(key,zone=="core"))
write_precise(results,file.path(audit_tables,"recount.tsv"))
write_precise(key,file.path(audit_tables,"key_estimates.tsv"))
cat(nrow(results),"contrasts and",nrow(key),"review selections saved in",audit_tables,"\n")
