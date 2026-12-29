# 65_methylation_context/section_65m07_offsets.R
# Why do matched counts still produce a different number of island calls?
# Unit    A classified-depth island or TSS with an edgeR genotype test.
# Inputs  65m02 full rows, 65m03 and 65m06 fits, 65m04 distinct-coordinate counts.
# Outputs 65_methylation_context/tables/offset_{comparison.tsv.gz,steps.tsv}.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m07_offsets.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/island_models.R")
meta <- read_meta()
original <- readRDS(file.path(tables,"pool_models.rds"))
classified <- readRDS(file.path(tables,"islands_tss_classified.rds"))
verifier <- readRDS(file.path(tables,"island_models_classified.rds"))$tests
release <- meta %>% arrange(release_order)
terms <- pool_contrasts(release)

# 1. Select the same rows as the verifier. Replace its pair-specific
# library sizes by a constant. Equal offsets within a pair cancel in
# the log odds, but they can affect the abundance-dependent moderation.
decisions <- list()
for (ctx in c("cgi","tss")) {
  count <- region_counts(ctx)
  count <- count[count$Chromosome %in% autosomes,]
  d <- classified[classified$context==context_label(ctx) & classified$tested,]
  n <- tabix_matrix(d,"tot")
  first <- match(paste(d$chrom,d$start,d$end,sep="/"),arm_key(count))
  stopifnot(!anyNA(first),all(n==pool_matrix(count[first,],"n",release$sample_id)))
  for (chem in marks) {
    k <- tabix_matrix(d,chem)
    stopifnot(all(k==pool_matrix(count[first,],chem,release$sample_id)))
    fixed <- verify_counts(k,n,terms,unit_size=TRUE)
    # 2. Exchange the model coding and ordering while retaining this
    # same unique-coordinate support. Finally restore duplicate rows.
    pool_order <- meta$release_order
    alternate <- paired_context(k[,pool_order],n[,pool_order],pool_designs(meta,adjust_batch=TRUE)$genotype)
    all <- original %>% filter(context==ctx,chrom_class=="auto",mark==chem,method=="edgeR")
    by_key <- verifier %>% filter(context==context_label(ctx),mark==chem)
    stopifnot(identical(all$row,count$row),identical(d$index,by_key$index))
    decisions[[paste(ctx,chem)]] <- data.frame(context=ctx,mark=chem,d[c("chrom","start","end")],
      library_sums=by_key$edgeR_q,fixed_library=fixed$q,interleaved=alternate$tests$q,all_rows=all$q[first])
  }
}
comparison <- bind_rows(decisions)
steps <- c("library_sums","fixed_library","interleaved","all_rows")
results <- list()
for (i in 1:3) {
  before <- steps[i]
  after <- steps[i+1]
  results[[i]] <- comparison %>% group_by(context,mark) %>%
    summarise(source=before,target=after,n=n(),
      initial=sum(.data[[before]]<.05),final=sum(.data[[after]]<.05),
      changed=sum((.data[[before]]<.05)!=(.data[[after]]<.05)),
      largest_q=max(abs(.data[[before]]-.data[[after]])),.groups="drop")
}
print(bind_rows(results))
print(head(comparison %>% filter((library_sums<.05)!=(all_rows<.05))))
write_precise(comparison,file.path(tables,"offset_comparison.tsv.gz"))
write_precise(bind_rows(results),file.path(tables,"offset_steps.tsv"))
cat("Saved the library, coding and duplicate-row comparisons in",tables,"\n")
