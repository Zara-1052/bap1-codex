# 47_progression/section_47p_other_study.R
# What changes when a second acetylation study orders the same genes?
# Unit: a gene for calls and a pool for the genotype contrast.
# Inputs: 47o rankings.rds, matched_dna.rds and 47d pools.
# Outputs: 47_progression/tables/second_study_{counts,effects}.tsv,
# second_study_{members,libraries}.tsv.gz and second_study.rds.
# Working directory: research/R
# Rscript 47_progression/section_47p_other_study.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("47_progression/pool_uncertainty.R")
tables <- "47_progression/tables"
g <- readRDS(file.path(tables,"rankings.rds"))
dna <- readRDS(file.path(tables,"matched_dna.rds"))
pools <- read.delim(file.path(tables,"pools.tsv"))
stopifnot(identical(g$id,dna$id),identical(colnames(dna$measurements$mc),pools$sample_id))
ranking <- c("P20","P21","P21ratio","P7ratio","P21input","P20inner","P21inner","P20tss","P20around","P21minus7")
sets <- with(g,data.frame(early_calls=early_class,early_pool=secondary_class,early_signs=early_raw=="M-H+",
    all=!is.na(id),other_genes=!P12_both,early_single=early_class & !overlapping_gene))

# 1. Repeat the high-minus-low comparison with the P21 IP/input ratio.
# Average genes within each pool first. A fit to these eight adult
# values has four residual degrees of freedom after sex and batch.
early <- outer_fifths(g$P21ratio,sets$early_calls)
high <- colMeans(dna$measurements$hmc[early$high,])
low <- colMeans(dna$measurements$hmc[early$low,])
difference <- data.frame(pools,high,low,delta=high-low)
adult <- filter(difference,stage=="adult")
print(adult)
print(pool_interval(adult$delta,adult))

# 2. Compare rankings at the gene level. "High M" denotes higher
# 5mCG plus lower 5hmCG in mutant. A third sign requires lower RNA.
# Keep the number with known RNA visible in every group.
count_outcomes <- function(x,reference) {
  high_m <- x$late_raw=="M+H-"
  data.frame(n=nrow(x),released_high_M=sum(x$adult_switch),released_high_H=sum(x$adult_persist),
     pool_high_M=sum(x$adult_pool_both & x$late=="M+H-"),
     pool_high_H=sum(x$adult_pool_both & x$late=="M-H+"),
     common_high_M=sum(high_m),common_high_H=sum(x$late_raw=="M-H+"),
     three_marks=sum(high_m & !is.na(x$adult_RNA) & x$adult_RNA<0),known_rna=sum(!is.na(x$adult_RNA)),
     score_low=min(x[[reference]]),score_high=max(x[[reference]]),
     ctrl_M=mean(x$adult_mc_base),ctrl_H=mean(x$adult_hmc_base))
}

# 3. Compare pool means and their within-pool difference. Group
# eligibility remains fixed across both ages. The only additional
# exclusion here is the 20% denominator rule for the 5hmCG share.
pool_means <- function(selection,metric) {
  ok <- if (metric=="share") dna$share_ok else rep(TRUE,nrow(g))
  x <- dna$measurements[[metric]]
  high <- colMeans(x[selection$high & ok,,drop=FALSE])
  low <- colMeans(x[selection$low & ok,,drop=FALSE])
  data.frame(pools,metric,high_n=sum(selection$high & ok),low_n=sum(selection$low & ok),
             high,low,difference=high-low,row.names=NULL)
}
fit_groups <- function(sample) {
  values <- list()
  for (age in c("P12","adult")) {
    cohort <- sample[sample$stage==age,]
    for (side in c("low","high","difference"))
      values[[paste(age,side)]] <- data.frame(age,side,pool_interval(cohort[[side]],cohort))
  }
  bind_rows(values)
}
print(fit_groups(pool_means(early,"hmc")))

# 4. Repeat all population and reference combinations. Keep all
# library means for inspection and a subset for the figure exchange.
members <- counts <- estimates <- libraries <- list()
for (population in names(sets)) for (reference in ranking) {
  selected <- outer_fifths(g[[reference]],sets[[population]])
  key <- data.frame(population,reference)
  for (group in c("high","low")) {
    x <- g[selected[[group]],]
    tag <- paste(population,reference,group)
    members[[tag]] <- data.frame(id=x$id,key,group)
    counts[[tag]] <- data.frame(key,group,count_outcomes(x,reference))
  }
  for (metric in names(dna$measurements)) {
    sample <- pool_means(selected,metric)
    label <- paste(population,reference,metric)
    libraries[[label]] <- data.frame(key,sample)
    estimates[[label]] <- data.frame(key,metric,high_n=sample$high_n[1],low_n=sample$low_n[1],
                                     fit_groups(sample))
  }
}
assignments <- bind_rows(members)
gene_counts <- bind_rows(counts)
effects <- bind_rows(estimates)
all_pools <- bind_rows(libraries)
comparison <- all_pools %>%
  filter(reference %in% c("P20","P21ratio","P7ratio"),population %in% c("early_calls","early_pool","all"))
print(filter(gene_counts,population=="early_calls") %>%
       dplyr::select(reference,group,n,released_high_M,released_high_H,common_high_M,common_high_H))
print(filter(effects,population=="early_calls",side=="difference",age=="adult",
             reference %in% c("P20","P21ratio","P21input")) %>%
       dplyr::select(reference,metric,high_n,low_n,delta,lo,hi))
saveRDS(list(pools=all_pools,effects=effects),file.path(tables,"second_study.rds"))
write_precise(assignments,file.path(tables,"second_study_members.tsv.gz"))
write_precise(gene_counts,file.path(tables,"second_study_counts.tsv"))
write_precise(effects,file.path(tables,"second_study_effects.tsv"),9)
write_precise(comparison,file.path(tables,"second_study_libraries.tsv.gz"),9)
cat("All memberships, counts, pool means and fitted intervals in",tables,"\n")
