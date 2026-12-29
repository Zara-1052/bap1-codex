# 29_marker_signals/section_29ms10_recheck_k36.R
# Can the original K36 contrast be recovered before adding H3K27me1?
# Unit    each summit in 36 balanced selections, then one H3K27me3 value per P12 library
# Inputs  29ms05 data, 29h02 earlier K36 selection and 29r12 independently aggregated counts
# Outputs 29_marker_signals/tables/ original K36 assignments, P12 ratios and count agreement
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms10_recheck_k36.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/match_k36.R")
out <- marker_root
d <- marker_profiles()
k36 <- k36_panels(d,six=TRUE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
previous <- fixed_center_groups(d)$timing_base
trace <- fread("29_raw/tables/precision/raw_early_active_map30.tsv.gz")
early <- marker_inputs("early")

# 29ms10.1  Recalculate the original assignment with its previous covariates ----
# Keep all sites and both arms, including summits with no weight.
# The reserved contrast must not use the two K36 pairs selecting sites.
original <- balance_center(d,k36,"original",workers=workers)
stopifnot(nrow(original$support)==36L,!nrow(original$failures))
w <- original$weights
stopifnot(max(abs(w-previous))<1e-8)
print(head(original$support))
cat("Mean held K36 difference",mean(original$support$reserved),"\n")

# 29ms10.2  Independently verify all P12 summit counts ----
# The 9,132-row matrix and the 4,752-row active set have separate
# orders and eligibility rules. Match by the full summit label.
i <- match(d$landmark,trace$landmark)
stopifnot(!anyNA(i),!anyDuplicated(i),all(trace$center[i]==d$center))
counts <- early$measurements$map30
expected <- as.matrix(trace[i,early$meta$key,with=FALSE])
stopifnot(all(counts$n==expected))
draw <- resample_sides(d$chrom)
contrast <- between_contrast(counts$rate,w,draw,"ratio")
values <- cbind(early$meta[,.(key,condition,rep)],high=contrast$upper,low=contrast$lower,ratio=contrast$point)
print(values)
print(library_effect(contrast$point,contrast$sampled))
write_precise(values,file.path(out,"initial_me3.tsv"))
write_precise(original$support,file.path(out,"initial_k36.tsv"))
saveRDS(original,file.path(out,"initial_comparison.rds"))
cat("Recovered",length(expected),"P12 counts. Saved baseline model in",out,"\n")
