# 65_methylation_context/historical/section_65m06i_design_diagnosis.R
# Did the older verifier lose every 5mCG call because of offsets, counts or design?
# Unit    One CpG-island or TSS model using the colsum or fixed offset, with matched counts.
# Inputs  65m04 independent total counts, 65m02 classified island counts.
# Outputs 65_methylation_context/historical/design_diagnosis.tsv and diagnostic_models.rds.
# From research/R in mariner_env run   Rscript 65_methylation_context/historical/section_65m06i_design_diagnosis.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/island_models.R")
dir.create(historical,showWarnings=FALSE,recursive=TRUE)
meta <- read_meta()
ids <- meta$sample_id
release <- meta %>% arrange(release_order)
all <- readRDS(file.path(tables,"islands_tss_total.rds"))
lab <- region_counts("cgi")
models <- rows <- list()

# 1. Keep the erroneous design fixed and change library sizes only.
# Both alternatives use the new quasi-likelihood fit (legacy=FALSE).
for (ctx in c("islands","tss")) {
  d <- all[all$context==ctx & all$tested,]
  a <- tabix_matrix(d,"mc")
  n <- tabix_matrix(d,"tot")
  for (size in c("colsum","1e6")) {
    test <- verify_counts(a,n,pool_contrasts(release),intercept=FALSE,filter=TRUE,
                          unit_size=size=="1e6",dge=FALSE)
    rows[[length(rows)+1L]] <- data.frame(context=ctx,depth="total",design="no_success",
                   size,calls=sum(test$q<.05),min_p=test$minimum,prior=test$prior)
    models[[length(models)+1L]] <- test$model
  }
}

# 2. Swap the counts and design independently across studies. Convert
# the original metadata column order to the count study's grouped order.
island <- all[all$context=="islands" & all$tested,]
classified <- lab[lab$Chromosome %in% autosomes,]
stopifnot(setequal(arm_key(classified),paste(island$chrom,island$start,island$end,sep="/")))
for (depth in c("classified","total")) {
  if (depth=="classified") {
    k <- pool_matrix(classified,"mc",ids)
    n <- pool_matrix(classified,"n",ids)
  } else {
    k <- tabix_matrix(island,"mc")[,meta$release_order]
    n <- tabix_matrix(island,"tot")[,meta$release_order]
  }
  # Both original cross-application fits fix library sizes to 1e6.
  success <- paired_context(k,n,pool_designs(meta,adjust_batch=TRUE)$genotype)
  omitted <- verify_counts(k,n,pool_contrasts(meta),intercept=FALSE,filter=TRUE,
                           unit_size=TRUE,dge=FALSE)
  rows[[length(rows)+1L]] <- data.frame(context="islands",depth,design="interleaved",
        size="1e6",calls=sum(success$tests$q<.05),min_p=min(success$tests$p),
        prior=median(success$diagnostics$prior))
  rows[[length(rows)+1L]] <- data.frame(context="islands",depth,design="no_success",
        size="1e6",calls=sum(omitted$q<.05),min_p=omitted$minimum,prior=omitted$prior)
  models[[length(models)+1L]] <- success
  models[[length(models)+1L]] <- omitted$model
}
summary <- bind_rows(rows) %>% mutate(test=rep(c("v8c","v8d"),each=4))
print(summary)
write_precise(summary,file.path(historical,"design_diagnosis.tsv"))
saveRDS(models,file.path(historical,"diagnostic_models.rds"))
cat("Saved eight model diagnoses in",historical,"\n")
