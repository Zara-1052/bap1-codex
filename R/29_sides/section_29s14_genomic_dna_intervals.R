# 29_sides/section_29s14_genomic_dna_intervals.R
# How sensitive is the CG difference to chromosomes and to the batch supplying the control adjustment?
# Unit    one weighting model, band, CpG support threshold, DNA modification and biological cohort
# Inputs  29s09 paired CG fractions and 29s02, 29s04, 29s12 fixed orientations
# Outputs 29_sides/tables/ side_dna_resampled_main and side_dna_resampled_adjusted
# From research/R in mariner_env run
# Rscript 29_sides/section_29s14_genomic_dna_intervals.R

library(data.table)
setDTthreads(1L)
source("29_sides/dna_panels.R")
out <- side_root
d <- side_key()
panels <- side_dna(d)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29s14.1  Estimate the observed percentage-point shift and chromosome draws ----
# The orientation mass remains fixed. Only the chromosome counts
# vary. Divide each resampled numerator by its own total site mass.
cg_by_cohort <- function(w,y,boot) {
  arms <- oriented_pair(w,100*y$left,100*y$right)
  contrast <- arms$upper-arms$lower
  observations <- colSums(contrast)
  sampled <- boot(contrast)/as.vector(boot(rowSums(w)))
  results <- pairs <- draws <- list()
  for (scope in names(dna_contrasts)) {
    use <- dna_contrasts[[scope]]
    v <- observations[use]
    s <- sampled[,use]
    index <- seq_len(length(use)%/%2L)
    pairs[[scope]] <- v[length(index)+index]-v[index]
    draws[[scope]] <- rowMeans(s[,length(index)+index]-s[,index])
    results[[scope]] <- cbind(cohort=scope,library_effect(v,s))
  }

  # 29s14.2  Pair the genomic samples across ages and batches ----
  # Animal pools differ across comparisons. Their interval uses
  # Welch's formula, while matching chromosomes cancels common shifts.
  for (comparison in list(c("P12","adult"),c("adult_B1","adult_B2"))) {
    from <- comparison[1L]
    to <- comparison[2L]
    label <- paste(to,"minus",from,sep="_")
    delta <- draws[[to]]-draws[[from]]
    limits <- as.numeric(quantile(delta,c(.025,.975),type=7))
    estimate <- welch_limits(list(-pairs[[from]],pairs[[to]]))
    results[[label]] <- data.table(cohort=label,estimate=estimate[1L],low=estimate[2L],high=estimate[3L],
                                   chr_low=limits[1L],chr_high=limits[2L])
  }
  rbindlist(results,fill=TRUE)
}

# 29s14.3  Check other bands and denominators around the main ten-CpG test ----
# Only the complete local model changes either the minimum number
# of shared CpGs or the distance used to read out the CG response.
compare_dna <- function(x) {
  band <- x$region[1L]
  scope <- x$scope[1L]
  thresholds <- if (scope=="complete") c(1L,10L,30L) else 10L
  results <- list()
  for (minimum in thresholds) {
    zones <- if (scope=="complete" && minimum==10L) bands else band
    for (zone in zones) {
      panel <- panels[[zone]]
      eligible <- pmin(panel$left$ncg,panel$right$ncg)>=minimum
      selected <- paired_sides(x,d,eligible)
      i <- selected$use
      if (sum(i)<40L) stop("Sparse support ",scope," ",zone)
      boot <- resample_sides(d$chrom[i])
      for (mark in c("mc","hmc","sum")) {
        key <- data.table(group=scope,assign=band,where=zone,min_cg=minimum,base=mark)
        y <- list(left=panel$left[[mark]][i,],right=panel$right[[mark]][i,])
        if (!all(is.finite(y$left+y$right))) stop("Missing selected ",mark," ",zone)
        result <- cg_by_cohort(selected$w,y,boot)
        results[[length(results)+1L]] <- cbind(key,selected$stats,result)
      }
    }
  }
  rbindlist(results)
}
for (extra in c(FALSE,TRUE)) {
  weights <- fixed_sides(extra)
  estimates <- parallel::mclapply(weights,compare_dna,mc.cores=workers)
  bad <- which(!vapply(estimates,is.data.table,TRUE))
  if (length(bad)) stop("Comparison ",bad[1L]," ",estimates[[bad[1L]]])
  effects <- rbindlist(estimates)
  print(effects[group %in% c("complete","b1","b2") & assign==where & min_cg==10L &
        cohort %in% c("adult","adult_B1","adult_B2") & base=="hmc",
        .(group,assign,cohort,n,support,estimate,low,high,chr_low,chr_high)])
  name <- if (extra) "adjusted" else "main"
  path <- file.path(out,paste0("side_dna_resampled_",name,".tsv.gz"))
  write_precise(effects,path)
  cat("Saved",nrow(effects),"contrasts in",path,"\n")
}
