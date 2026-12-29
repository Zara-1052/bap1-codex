# 65_gst_exposure/section_65ge08_magnitudes.R
# Does the local GST difference mainly accompany higher 5mCG, lower 5hmCG, or both?
# Unit    A measured gene for genomic sensitivity, a sex-batch pair for pool variation.
# Inputs  65ge04 aligned genes and original 07c per-pool counts and labels.
# Outputs 65_gst_exposure/tables/{eligibility_magnitudes,eligibility_pools,
#         eligibility_pool_intervals,magnitude_omissions}.tsv and pool_models.rds.
# From research/R run
# Rscript 65_gst_exposure/section_65ge08_magnitudes.R

source("65_gst_exposure/local_inputs.R")
source("65_gst_exposure/opportunity.R")
source("65_gst_exposure/local_effects.R")
d <- read_local("eligibility_analyzed.tsv.gz")
samples <- adult_pools()
counts <- old_genes()
flags <- c("GST_nearest_gain","GST_by_position","GST_any_gain","GST_local_gain",
           "GST_local_clean_gain","GST_assigned_clean_gain")
marks <- c("mc","hmc","modc")
keep_pools <- c("GST_by_position","GST_any_gain","GST_local_clean_gain")

# 1. Hold GST assignment fixed and compare continuous DNA estimates.
# The genomic interval omits each autosome once. It retains every
# original q call irrespective of the sign or size of the DNA change.
local <- gst_definition(d,"GST_local_clean_gain")
example <- effect_size(local,"GST_local_clean_gain","mc_delta")
print(example$summary)
print(head(example$omitted))
effects <- list()
for (flag in flags) {
  genes <- gst_definition(d,flag)
  for (mark in marks)
    effects[[paste(flag,mark)]] <- effect_size(genes,flag,paste0(mark,"_delta"))
}
summary <- do.call(rbind,lapply(effects,"[[","summary"))
summary$initial_version <- summary$flag %in% flags[1:4]
print(subset(summary,flag=="GST_local_clean_gain"))
write_precise(summary,file.path(local_tables,"eligibility_magnitudes.tsv"))
write_precise(do.call(rbind,lapply(effects,"[[","omitted")),
              file.path(local_tables,"magnitude_omissions.tsv"))

# 2. Match genes by both coordinates and name. The four observed
# contrasts are female batch 1, female batch 2, male batch 1 and
# male batch 2. Equal weight per matched pair differs from pooling reads.
gene_id <- function(name,d) paste(name,d$chrom,d$start,d$end,sep=":")
i <- match(gene_id(d$gene,d),gene_id(counts$name,counts))
stopifnot(!anyNA(i),!anyDuplicated(i))
counts_only <- counts[i,startsWith(names(counts),"evoC-"),drop=FALSE]
measured <- cbind(d,counts_only)
a <- gst_definition(measured,"GST_local_clean_gain")
first <- compare_pools(a,"mc","GST_local_clean_gain",samples)
print(first$contrasts)
print(first$effect)
print(first$design)
print(first$beta)

# 3. Compare each matched difference to the sex- and batch-adjusted
# genotype term. The t interval uses the four differences, independently
# of the 19 genomic omissions above.
fits <- list()
for (mark in marks) for (flag in keep_pools) {
  frame <- gst_definition(measured,flag)
  fits[[paste(mark,flag)]] <- compare_pools(frame,mark,flag,samples)
}
pools <- do.call(rbind,lapply(fits,"[[","contrasts"))
intervals <- do.call(rbind,lapply(fits[paste(marks,"GST_local_clean_gain")],"[[","effect"))
print(intervals)
write_precise(pools,file.path(local_tables,"eligibility_pools.tsv"))
write_precise(intervals,file.path(local_tables,"eligibility_pool_intervals.tsv"))
saveRDS(fits,file.path(local_tables,"pool_models.rds"))
cat("Saved",nrow(pools),"paired contrasts and 18 genomic comparisons in",local_tables,"\n")
