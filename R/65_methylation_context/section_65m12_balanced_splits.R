# 65_methylation_context/section_65m12_balanced_splits.R
# Does sex explain more variation than the other balanced pool assignments?
# Unit    One of 35 complementary four-against-four splits per region class.
# Inputs  65m02 classified counts, 65m01 library order.
# Outputs 65_methylation_context/tables/{relabeling_35,split_design,split_ranks}.tsv.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m12_balanced_splits.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/balanced_splits.R")
meta <- read_meta()
splits <- balanced_splits(meta)
print(splits$info %>% filter(!is.na(label)))
print(table(splits$info$genotype_loading))
write_precise(cbind(splits$info,t(splits$design)),file.path(tables,"split_design.tsv"))

# 1. For gene 5mCG identify the sex split and its actual pool members.
# A pool carrying more methylated reads receives no additional weight.
genes <- region_counts("genes")
x <- mark_fraction(genes[genes$Chromosome %in% autosomes,],"mc",meta$sample_id)
sex <- which(splits$info$label=="S")
print(data.frame(meta,group=splits$design[,sex]))
print(head(data.frame(x,sex_pp=100*split_effects(x,splits)[,sex])))

# 2. Exchange the labels for every split. Center columns within the
# region class for the offset sensitivity, then add back the grand
# median before applying the historical two-point threshold.
estimates <- list()
for (ctx in contexts) {
  d <- region_counts(ctx)
  for (group in c("auto","X")) for (mark in marks) {
    use <- if (group=="X") d$Chromosome=="X" else d$Chromosome %in% autosomes
    f <- mark_fraction(d[use,],mark,meta$sample_id)
    x <- f[complete.cases(f),]
    for (center in c(FALSE,TRUE)) {
      y <- if (center) sweep(x,2,apply(x,2,median),"-")+median(x) else x
      change <- 100*split_effects(y,splits)
      ms <- colMeans(change^2)
      fraction <- colMeans(abs(change)>=2)
      estimates[[length(estimates)+1L]] <- data.frame(context=ctx,cls=group,mark,
        pool_offset_removed=center,splits$info,ms_pp2=ms,rank_ms=review_rank(ms),
        ge2_pct=100*fraction,rank_ge2=review_rank(fraction),
        tied_rank_ms=rank(-ms,ties.method="min"),tied_rank_ge2=rank(-fraction,ties.method="min"))
    }
  }
}
estimates <- bind_rows(estimates)
print(estimates %>% filter(context=="genes",mark=="mc",!pool_offset_removed,label=="S"))
write_precise(estimates,file.path(tables,"relabeling_35.tsv"))

# 3. Sixteen other comparisons put three mutants on one side. Their
# mean differences contain half the genotype contrast. Inspect the
# position of sex in the 18 genotype-orthogonal assignments as well.
ranks <- estimates %>% group_by(context,cls,mark,pool_offset_removed) %>%
  summarise(rank_sex=rank_ms[which(label=="S")],
    rank_genotype_free=1L+sum(genotype_loading==0 & ms_pp2>ms_pp2[which(label=="S")]+1e-12),
    rank_ge2=rank_ge2[which(label=="S")],tied_sets=sum(duplicated(ge2_pct)),.groups="drop")
print(ranks %>% filter(cls=="auto",!pool_offset_removed))
write_precise(ranks,file.path(tables,"split_ranks.tsv"))
cat("Saved",nrow(estimates),"balanced comparisons and alternative ranks in",tables,"\n")
