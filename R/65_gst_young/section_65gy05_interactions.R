# 65_gst_young/section_65gy05_interactions.R
# Is the mutant–control GST difference itself different between ages?
# Unit    One autosomal August adult interval measured in all 30 libraries.
# Inputs  65ga02 depths and 65ga08 q15 insert counts in 65gy01 regions.
# Outputs 65_gst_young/tables/ interaction_adult.tsv, interaction_{lib,TMM}.rds.
# From research/R in R_env run
# Rscript 65_gst_young/section_65gy05_interactions.R

suppressPackageStartupMessages(library(edgeR))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_young/count_models.R")
source("65_gst_young/interaction_design.R")
lib <- read_gst("library_size.tsv")
x <- gst_counts("adult","q15")
rownames(x) <- gst_region("adult")$rid
stopifnot(identical(colnames(x),lib$track))

# 1. An interaction needs a direct comparison of genotype effects.
# Fit a baseline and mutant difference in each collection. Inspect
# how the two April adult libraries enter the pooled-age contrast.
design <- interaction_design(lib$group,lib$genotype,lib$track)
print(design$design)
print(do.call(rbind,design$tests))

# 2. Compare the same seven contrasts with full library exposure
# and peak-based TMM scaling. Filtering is repeated for each scale.
reports <- list()
for (norm in c("lib","TMM")) {
  fit <- region_ql(x,lib$diffbind_libsize,design$design,norm,contrasts=design$tests)
  saveRDS(fit,file.path(young_tables,paste0("interaction_",norm,".rds")))
  for (contrast in names(fit$tables)) {
    r <- fit$tables[[contrast]]
    selected <- r$FDR<threshold
    reports[[paste(norm,contrast)]] <- data.frame(set="adult",norm,contrast,n_tested=fit$n_tested,
       n_fdr05=sum(selected),pos=sum(selected & r$logFC>0),neg=sum(selected & r$logFC<0),
       min_fdr=min(r$FDR),common_disp=fit$common_disp,prior_df=fit$prior_df)
  }
}
results <- do.call(rbind,reports)
print(results,row.names=FALSE)
write_precise(results,file.path(young_tables,"interaction_adult.tsv"))
cat("Saved seven direct comparisons on each scale in",young_tables,"\n")
