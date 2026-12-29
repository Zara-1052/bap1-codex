# 29_visibility/section_29v16_rank_summits.R
# Does the H3K36me2 contrast require the added unit before taking logs?
# Unit    a summit selected in either tail of one balanced two-pair H3K36me2 response
# Inputs  03a adult signal at 4,001 bp, 29ms05 sites, 29l0 K36 profiles and 29h02 original weights
# Outputs 29_visibility/tables/ k36_metrics_center support, split selections and pooled weights
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v16_rank_summits.R

library(data.table)
setDTthreads(1L)
source("29_visibility/k36_scales.R")
d <- marker_profiles()
lab <- as.data.table(read_panel("ub","local"))
panel <- k36_panels(d,six=TRUE)
original <- fixed_center_groups(d)$timing_base
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29v16.1  Start on the measured plotting scale before any logarithm ----
# Compare each response within a control/mutant library-number
# pair. Zeros would invalidate a logarithm with no offset.
row <- match(d$row,lab$row)
stopifnot(!anyNA(row),all(lab$center[row]==d$center & lab$chrom[row]==d$chrom))
k <- as.matrix(lab[row,..k36_ids])
positive <- rowSums(k<=0)==0L
versions <- k36_transform(k)
stopifnot(all(positive),max(abs(versions$usual-cbind(panel$k36me2[,1,],panel$k36me2[,2,])))<1e-8)
print(head(data.table(landmark=d$landmark,plot=k[,1],usual=versions$usual[,1],
                      percentile=versions$rank[,1],pure_log=versions$pure_log[,1])))

# 29v16.2  Inspect the first ranking-based selection ----
# One male and one female pair nominate sites. A second pair of
# each sex supplies baseline values. The remaining two pairs
# evaluate the contrast without selecting observations.
stamp <- data.table(region="center",population="all",driver="rank",baseline="rank")
example <- scale_rotation(1L,d,versions,panel$k36me3,stamp,nrow(d))
print(example$support)
print(head(data.table(landmark=example$pick$landmark,upper=example$pick$target,
          high=example$pick$upper,low=example$pick$lower)))

# 29v16.3  Change selection and then isolate the role of baseline adjustment ----
fits <- weights <- list()
for (driver in names(versions)) {
  for (baseline in unique(c(driver,"usual"))) {
    key <- data.table(region="center",population="all",driver=driver,baseline=baseline)
    fit <- all_rotations(d,versions,panel$k36me3,key,positive,workers)
    label <- paste(driver,baseline)
    fits[[label]] <- fit
    if (is.null(fit$w)) next
    if (driver=="usual") stopifnot(max(abs(fit$w-original))<1e-8)
    weights[[label]] <- cbind(key,landmark=d$landmark,upper=fit$w[,1],lower=fit$w[,2],all_positive=positive)
  }
}
save_k36_choices(fits,weights,"center")
