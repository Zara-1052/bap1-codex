# 56_cortex/section_56cx04_label_comparison.R
# Is the age interaction stronger on cortical than on cerebellar gain sites?
# Unit: an A slope difference using two overlapping genomic selections.
# Inputs: 56cx02 cortical designs and matrices, 56cx03 effects.
# Outputs: 56_cortex/tables/cortical_contrasts.tsv and label_omissions.tsv.gz.
# Working directory: research/R
# Rscript 56_cortex/section_56cx04_label_comparison.R

suppressPackageStartupMessages(library(dplyr))
source("56_cortex/cortical_effects.R")
design <- filter(read_cortex_table("design"),rule=="paired1")
results <- filter(read_cortex_table("effects"),rule=="paired1",metric=="A",mode=="fit")
gram <- readRDS(file.path(cortex_tables,"cortical_gram.rds"))
labels <- list(c("cortex_gain","cerebellum_gain"),c("cerebellum_gain","cerebellum_stable"),
               c("cerebellum_gain","cerebellum_loss"),c("cortex_gain","cortex_stable"),
               c("cortex_gain","cortex_loss"))

# 1. Sum only the included chromosomes and re-solve for the original
# A coefficient. Each assignment keeps the same libraries in both
# selections. All four age screens are needed for a reported effect.
rebuild <- function(rows) {
  stopifnot(identical(rows$chrom,autosomes))
  all <- gram[,,rows$index+1L,drop=FALSE]
  t(vapply(0:19,function(k) {
    keep <- (1:19)!=k
    g <- apply(all[,,keep],c(1,2),sum)
    beta <- solve(g[1:7,1:7],g[1:7,8:11])[2,]
    early <- beta[2]-beta[1]
    late <- beta[4]-beta[3]
    c(beta,early,late,beta[3]-beta[1],beta[4]-beta[2],late-early)
  },numeric(9L)))
}
observations <- list()
for (source in label_sources) for (arm in cortex_groups) {
  x <- filter(design,tissue==source,group==arm)
  y <- lapply(split(x,x$split),rebuild)
  stopifnot(setequal(names(y),age_screens))
  pooled <- Reduce("+",y)/4
  dimnames(pooled) <- list(c("full",autosomes),cortex_outcomes)
  previous <- filter(results,tissue==source,group==arm)
  stopifnot(max(abs(pooled[1,]-previous$value[match(cortex_outcomes,previous$contrast)]))<1e-8)
  observations[[paste(source,arm,sep="_")]] <- pooled
}
first <- observations$cortex_gain-observations$cerebellum_gain
print(head(first[,c("early_effect","late_effect","interaction")]))

# 2. A chromosome can contribute to both region sets. Subtract in
# the matching omission before estimating the strength of separation.
estimates <- details <- list()
for (comparison in labels) {
  delta <- observations[[comparison[1]]]-observations[[comparison[2]]]
  interval <- genomic_interval(delta)
  tags <- data.frame(first=comparison[1],second=comparison[2])
  id <- paste(comparison,collapse=" ")
  estimates[[id]] <- data.frame(tags[rep(1,9),],contrast=interval$measure,interval[,-1],row.names=NULL)
  details[[id]] <- data.frame(tags[rep(1,20),],omit=0:19,delta,row.names=NULL)
}
effects <- bind_rows(estimates)
print(filter(effects,contrast=="interaction"))
write_precise(effects,file.path(cortex_tables,"cortical_contrasts.tsv"))
write_precise(bind_rows(details),file.path(cortex_tables,"label_omissions.tsv.gz"))
cat(nrow(effects),"comparison intervals saved in",cortex_tables,"\n")
