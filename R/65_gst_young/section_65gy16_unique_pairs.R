# 65_gst_young/section_65gy16_unique_pairs.R
# Would stricter mapping and collapsing identical fragment endpoints erase the age difference?
# Unit    An adult interval with q30 unique-endpoint counts in a pooled library.
# Inputs  65ga02 q30 autosomal totals, 65ga08 q30u counts and 65gy01 regions.
# Outputs 65_gst_young/tables/ dedup_effects.tsv, dedup_calls.tsv,
#         unique_{P13,a250917}.rds.
# From research/R in R_env run
# Rscript 65_gst_young/section_65gy16_unique_pairs.R

suppressPackageStartupMessages(library(DESeq2))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_young/library_contrasts.R")
source("65_gst_young/count_models.R")
d <- read_gst("library_size.tsv")
x <- gst_counts("adult","q30u")
regions <- gst_region("adult")
stopifnot(identical(colnames(x),d$track),nrow(x)==nrow(regions))
rownames(x) <- regions$rid

# 1. Estimate the genotype contrast at peaks called up in the
# August adult table. No new peaks are selected for this comparison.
up <- regions$FDR<threshold & regions$Fold>0
share <- log2(colSums(x[up,])/d$frag_q30u)
effects <- lapply(runs,function(run) {
  test <- welch_contrast(share,d,setNames(1,run))
  data.frame(filter="q30u (auditor counts)",site_set="lab_up",n_sites=sum(up),run,
             effect=test$estimate,welch_lo=test$lo,welch_hi=test$hi)
})
effects <- do.call(rbind,effects)
print(effects)
write_precise(effects,file.path(young_tables,"dedup_effects.tsv"))

# 2. Repeat both equally replicated tests using all eligible adult
# windows. The same q30 unique rule defines counts and exposures.
reports <- list()
for (run in c("P13","a250917")) {
  use <- d$group==run
  fit <- lab_wald(x[,use],d$frag_q30u[use],d$genotype[use])
  r <- fit$table
  selected <- r$padj<threshold
  saveRDS(fit,file.path(young_tables,paste0("unique_",run,".rds")))
  reports[[run]] <- data.frame(filter="q30u (auditor counts)",design=paste(run,"5v5 ~cond"),
     calls=sum(selected),up=sum(selected & r$lfc>0),down=sum(selected & r$lfc<0),min_padj=min(r$padj))
}
print(do.call(rbind,reports))
write_precise(do.call(rbind,reports),file.path(young_tables,"dedup_calls.tsv"))
cat("Saved q30 unique-endpoint results in",young_tables,"\n")
