# 25_ring1b/section_25ad_window_noise.R
# Would low counts alone produce the observed weak pairwise agreement?
# Unit    One eligible DNA window, eight independent Poisson counts per trial.
# Inputs  25ab raw counts, 45l flags and full unique library sizes.
# Outputs 25_ring1b/tables/windows/ observed depth, correlations, five seeded trials and their counts.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25ad_window_noise.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
out <- "25_ring1b/tables/windows"
panel <- readRDS(file.path(out,"panel.rds"))
windows <- as.data.table(readRDS("45_acquisition/tables/windows.rds"))
counts <- panel$counts
size <- panel$depth
samples <- panel$samples
pairs <- unique(samples$pair)
controls <- samples[cond=="ctrl" & primary==TRUE,id]
mutants <- samples[cond=="mut" & primary==TRUE,id]
stopifnot(identical(names(size),colnames(counts)),identical(panel$sites$chrom,windows$chrom),
          all(panel$sites$start==windows$start))

# 25ad.1  Recalculate the flag independently from the aligned count rows ----
# Keep the verifier's order of arithmetic. Compare the prevalence
# of sample zeros conditional on enough pooled evidence or on a gain.
scaled <- function(id) counts[,id]*1e6/size[id]
ctrl_cpm <- rowMeans(sapply(controls,scaled))
mut_cpm <- rowMeans(sapply(mutants,scaled))
effect <- log2((mut_cpm+.25)/(ctrl_cpm+.25))
pooled <- rowSums(counts[,c(controls,mutants)])
use <- pooled>=10L
flag <- use & effect>.5
stopifnot(all(flag==windows$flag_ring),all(pooled==windows$ring_pool))
cat("Largest difference from 45l stored effect",max(abs(effect-windows$ring_d)),"\n")
depth_summary <- function(mask,name) {
  medians <- apply(counts[mask,],2L,median)
  any_zero <- rowSums(counts[mask,c(controls,mutants)]==0L)>0L
  data.table(group=name,n=sum(mask),sample=samples$sample,depth=medians,
             pooled=median(pooled[mask]),fraction_any_zero=mean(any_zero))
}
depth <- rbind(depth_summary(use,"pool6>=10"),depth_summary(flag,"flag_ring"))
print(depth)
write_precise(depth,file.path(out,"depth.tsv"))

# 25ad.2  Compare each independent mutant-control ratio ----
pair_effect <- function(p) {
  m <- samples[pair==p & cond=="mut",id]
  c <- samples[pair==p & cond=="ctrl",id]
  log2((scaled(m)[use]+.25)/(scaled(c)[use]+.25))
}
observed <- sapply(pairs,pair_effect)
correlations <- function(x,trial) {
  values <- cor(x)
  i <- which(upper.tri(values),arr.ind=TRUE)
  data.table(iteration=trial,a=pairs[i[,1]],b=pairs[i[,2]],r=values[i])
}
correlations_seen <- correlations(observed,0L)
print(correlations_seen)

# 25ad.3  Simulate a shared underlying effect at the observed depths ----
# A noisy pooled ratio cannot independently identify the true effect.
# Use it only as an illustrative common signal, truncated at a factor
# of eight. Retain the old PCG64 generator for the Poisson deviates.
# The sampling unit is a window within a library, independently redrawn.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(1L)
draw <- function(lambda) as.integer(reticulate::py_to_r(rng$poisson(lambda)))
base <- ctrl_cpm[use]
ratio <- 2^pmax(-3,pmin(3,effect[use]))
trials <- simulated <- list()
for (i in 1:5) {
  values <- matrix(NA_real_,length(base),length(pairs),dimnames=list(NULL,pairs))
  simulated_counts <- matrix(0L,length(base),ncol(counts),dimnames=list(NULL,samples$id))
  for (p in pairs) {
    c <- samples[pair==p & cond=="ctrl",id]
    m <- samples[pair==p & cond=="mut",id]
    control <- draw(base*size[c]/1e6)
    mutant <- draw(base*ratio*size[m]/1e6)
    simulated_counts[,c] <- control
    simulated_counts[,m] <- mutant
    values[,p] <- log2((mutant*1e6/size[m]+.25)/(control*1e6/size[c]+.25))
  }
  trials[[i]] <- simulated_counts
  simulated[[i]] <- correlations(values,i)
}
results <- rbind(correlations_seen,rbindlist(simulated))
print(results[,.(minimum=min(r),median=median(r),maximum=max(r)),by=.(observed=iteration==0L)])
saveRDS(list(rows=which(use),baseline=base,ratio=ratio,observed=observed,draws=trials),
        file.path(out,"poisson_counts.rds"))
write_precise(results,file.path(out,"correlations.tsv"))
cat("Saved",sum(use),"eligible windows across five trials in",out,"\n")
