# 29_regions/section_29i10_center_and_flanks.R
# After matching, how do high and low normal profiles compare in the mutant response?
# Unit    an independently weighted pair of site groups in a laboratory library
# Inputs  29i09 match weights plus 29i03 assay-specific means and eligibility for each distance
# Outputs 29_regions/tables/ six-mark contrasts, all library signals and chromosome-resampled covariates
# From research/R in mariner_env run
# Rscript 29_regions/section_29i10_center_and_flanks.R

library(data.table)
setDTthreads(1L)
source("29_regions/regional_matching.R")
source("29_gene_links/gene_links.R")
out <- regional_root
panels <- regional_inputs()
fits <- readRDS(file.path(out,"regional_weights.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
assays <- data.table(stage=c("adult","P12",rep("adult",4L)),mark=c("me3","me3","ac","ub","k36me2","ring"))

# 29i10.1  Use the unconditioned me3 libraries for the two baseline checks ----
# Control measurements in one half of the adult H3K27me3 panel
# enter matching. The other two pairs then provide the readout.
library_columns <- function(age,mark,model) {
  names <- lab_columns(age,mark)
  if (age=="adult" && mark=="me3") {
    if (model=="baseline_A") names <- names[c(3,4,7,8)]
    if (model=="baseline_B") names <- names[c(1,2,5,6)]
  }
  names
}
print(library_columns("adult","me3","baseline_A"))

# 29i10.2  Estimate high-to-low ratios on the same sites for center and flanks ----
# Further distances use their own availability masks, retaining the
# same matched weights after rescaling each arm. For the two extra
# center-minus-flank comparisons subtract the log ratios in each
# library before pairing, so their covariance is preserved.
measure_mark <- function(age,mark,model,i,h,l) {
  columns <- library_columns(age,mark,model)
  ratios <- samples <- list()
  for (zone in regional_windows) {
    values <- panels$values[[zone]]
    use <- values$valid[i]
    upper <- normalise_weights(h*use)
    lower <- normalise_weights(l*use)
    x <- values$value[i,columns,drop=FALSE]
    high <- as.vector(crossprod(upper,x))
    low <- as.vector(crossprod(lower,x))
    stopifnot(all(high>0 & low>0))
    ratio <- log2(high/low)
    ratios[[zone]] <- ratio
    samples[[zone]] <- data.table(stage=age,mark=mark,region=zone,track=columns,upper=high,lower=low,ratio=ratio)
  }
  ratios$center_minus_near <- ratios$center-ratios$near
  ratios$center_minus_outer <- ratios$center-ratios$outer
  n <- length(columns)%/%2L
  estimates <- rbindlist(lapply(names(ratios),function(zone) {
    v <- ratios[[zone]]
    ctrl <- v[seq_len(n)]
    mut <- v[n+seq_len(n)]
    paired <- paired_or_welch(v)
    free <- paired_or_welch(v,paired=FALSE)
    data.table(stage=age,mark=mark,region=zone,n=n,estimate=paired$estimate,low=paired$low,high=paired$high,
             welch_low=free$low,welch_high=free$high,minimum=min(mut-ctrl),maximum=max(mut-ctrl),
             cross_min=min(mut)-max(ctrl),cross_max=max(mut)-min(ctrl))
  }))
  list(effects=estimates,signals=rbindlist(samples))
}

# 29i10.3  Keep chromosome uncertainty separate from pair uncertainty ----
# Resample 3,000 intact chromosome sets even in the held-out group.
# Use the recorded multinomial rule. The sample-level intervals
# above instead measure variability across the paired libraries.
readout <- function(w) {
  i <- match(w$landmark,panels$sites$landmark)
  stopifnot(!anyNA(i),all(panels$valid[i]))
  d <- panels$sites[i]
  key <- w[1L,.(score,scope,model)]
  records <- lapply(seq_len(nrow(assays)),function(j)
    measure_mark(assays$stage[j],assays$mark[j],key$model,i,w$upper,w$lower))
  draws <- gene_draws(d$chrom,59725L,3000L)
  effects <- weighted_site_effects(d,w$upper,w$lower,fields=regional_readouts,draws=draws)
  covariates <- effects[,.(measure=feature,upper=high,lower=low,difference,low=chr_lower,high=chr_upper)]
  list(contrast=cbind(rbindlist(lapply(records,"[[","effects")),key),
       sample=cbind(rbindlist(lapply(records,"[[","signals")),key),covariates=cbind(covariates,key))
}
estimates <- parallel::mclapply(fits,readout,mc.cores=workers)
bad <- which(!vapply(estimates,is.list,TRUE))
if (length(bad)) stop("Error at model ",bad[1L]," ",estimates[[bad[1]]])
responses <- rbindlist(lapply(estimates,"[[","contrast"))
print(responses[score=="outer_P21mP7" & scope=="all" & stage=="adult" & mark=="me3" &
                region=="center_minus_outer",.(model,n,estimate,low,high,minimum,maximum)])
write_precise(responses,file.path(out,"regional_effects.tsv.gz"))
write_precise(rbindlist(lapply(estimates,"[[","sample")),file.path(out,"regional_libraries.tsv.gz"))
write_precise(rbindlist(lapply(estimates,"[[","covariates")),file.path(out,"regional_covariates.tsv.gz"))
cat("Saved",nrow(responses),"laboratory comparisons in",out,"\n")
