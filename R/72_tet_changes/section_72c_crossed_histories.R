# 72_tet_changes/section_72c_crossed_histories.R
# Where histories disagree, which developmental label better separates the responses?
# Unit: a common anchor in one of four joint history cells.
# Inputs: 71c labels, 71e common DNA and individual pools, 72a chromosome draws.
# Outputs: 72_tet_changes/tables/{crossed,crossed_weights,crossed_cell_means}.tsv
# and crossed_memberships.tsv.gz
# Working directory: research/R
# Rscript 72_tet_changes/section_72c_crossed_histories.R
# Exploratory comparison suggested by inspecting 72a.

suppressPackageStartupMessages(library(dplyr))
source("72_tet_changes/region_groups.R")
source("shared/precision.R")
elements <- pc_elements()
common <- paired_regions("common",elements)
individual <- paired_regions("libraries",elements)
draws <- pc_draws()
labs <- paste0("lib",8:15,"_h")
signals <- as.vector(outer(c("pcKO","baKO","pcDev","baDev"),c("m","h","s"),paste,sep="_"))
data.table::setDTthreads(1L)

# 1. Hold the physical coordinates fixed when considering two
# definitions of late activity. The Frank comparison looks at normal
# cerebellar H3K27ac. The GC comparison uses sorted granule cells.
included <- common$core$n>0L & common$flank$n>0L
classify <- function(source,previous) {
  selected <- included & elements$source==source & elements$pc_hist %in% c("late",previous)
  pc_late <- elements$pc_hist=="late"
  other_late <- elements$category=="late"
  ifelse(selected,1L+as.integer(!other_late)+2L*as.integer(!pc_late),0L)
}
frank <- classify("frank","early")
print(table(frank))
print(head(elements[frank==2, ]))

# 2. Give each cell a fixed coefficient, independent of its size.
# The historical name 'gc_late' also labels the Frank main effect
# when source is Frank. Subtracting it cancels both concordant cells.
weights <- rbind(pc_late=c(.5,.5,-.5,-.5),gc_late=c(.5,-.5,.5,-.5),interaction=c(1,-1,-1,1))
weights <- rbind(weights,pc_minus_gc=weights["pc_late", ]-weights["gc_late", ])
colnames(weights) <- c("late_late","early_late","late_comparator","early_comparator")
print(weights)
write_precise(data.frame(contrast=rownames(weights),weights),file.path(tet_tables,"crossed_weights.tsv"))

# 3. Estimate the twelve responses for each cell. Split the
# 5hmCG laboratory calculation by adult sex and batch as in 72b.
# Reuse each chromosome draw across all four cells.
center <- pc_changes(common$core)[signals]
flank <- pc_changes(common$flank)[signals]
profiles <- list(core=center,flank=flank,contrast=center-flank)
pool_core <- individual$core[labs]
pool_flank <- individual$flank[labs]
pools <- list(core=pool_core,flank=pool_flank,contrast=pool_core-pool_flank)
cell_observations <- function(cell,window) {
  ids <- lapply(1:4,function(k) which(cell==k))
  profile <- as.matrix(profiles[[window]])
  libraries <- as.matrix(pools[[window]])
  average <- function(x) t(vapply(ids,function(j) colMeans(x[j, ,drop=FALSE]),numeric(ncol(x))))
  samples <- lapply(ids,function(j) chromosome_means(profile[j, ,drop=FALSE],elements$chrom[j],draws))
  list(means=average(profile),samples=samples,pools=average(libraries),n=lengths(ids))
}
example <- cell_observations(frank,"contrast")
print(data.frame(cell=colnames(weights),n=example$n,example$means[,c("pcKO_h","baKO_h")]))
print(weights["pc_minus_gc", ] %*% example$means[,c("pcKO_h","baKO_h")])

# 4. Compare late PC with early, persistent or absent accessibility
# one at a time. Pool intervals apply only to the adult Bap1 H response.
effect <- function(z,term) {
  w <- weights[term, ]
  observed <- drop(w %*% z$means)
  sampled <- Reduce(`+`,Map(function(x,b) x*b,z$samples,w))
  ci <- chromosome_limits(sampled)
  by_pool <- drop(w %*% z$pools)
  delta <- by_pool[5:8]-by_pool[1:4]
  half <- qt(.975,3L)*sd(delta)/2
  i <- which(signals=="baKO_h")
  stopifnot(abs(mean(delta)-observed[i])<1e-6)
  result <- data.frame(contrast=term,mark=signals,estimate=observed,lo=ci[,1],hi=ci[,2],
       n_late_late=z$n[1],n_early_late=z$n[2],n_late_comparator=z$n[3],n_early_comparator=z$n[4],
       pool_lo=NA_real_,pool_hi=NA_real_,row.names=NULL)
  result$pool_lo[i] <- mean(delta)-half
  result$pool_hi[i] <- mean(delta)+half
  for (j in 1:4) result[[paste0("stratum_",j-1L)]] <- ifelse(signals=="baKO_h",delta[j],NA_real_)
  result
}
members <- data.frame(id=seq_len(nrow(elements))-1L)
means <- results <- list()
for (anchor in c("gc","frank")) for (previous in c("early","both","neither")) {
  cell <- classify(anchor,previous)
  members[[paste(anchor,previous,sep="_")]] <- cell
  for (window in names(profiles)) {
    z <- cell_observations(cell,window)
    id <- paste(anchor,previous,window)
    means[[id]] <- data.frame(anchor,pc_comparator=previous,window,cell=1:4,n=z$n,z$means,z$pools)
    results[[id]] <- data.frame(anchor,pc_comparator=previous,window,
                      bind_rows(lapply(rownames(weights),function(term) effect(z,term))))
  }
}
estimates <- bind_rows(results)
print(filter(estimates,pc_comparator=="early",window=="contrast",
             contrast=="pc_minus_gc",mark %in% c("baKO_h","pcKO_h")))
write_precise(estimates,file.path(tet_tables,"crossed.tsv"))
write_precise(bind_rows(means),file.path(tet_tables,"crossed_cell_means.tsv"))
write_precise(members,file.path(tet_tables,"crossed_memberships.tsv.gz"))
cat(nrow(estimates),"crossed comparisons in",tet_tables,"\n")
