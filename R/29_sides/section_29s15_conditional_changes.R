# 29_sides/section_29s15_conditional_changes.R
# How much does the estimated side contrast move when we balance an additional measurement?
# Unit    one assay and weighting scheme on the same panel of flanking intervals
# Inputs  29s05, 29s09 and 29s11 assay panels, 29s02, 29s04 and 29s12 weights
# Outputs 29_sides/tables/ conditional plot, raw and additional effects with paired changes and library contrasts
# From research/R in mariner_env run
# Rscript 29_sides/section_29s15_conditional_changes.R

library(data.table)
setDTthreads(1L)
source("29_sides/dna_panels.R")
out <- side_root
d <- side_key()
weights <- fixed_sides(TRUE)
rna <- readRDS(file.path(out,"paired_flank_rna.rds"))$flanks
dna <- side_dna(d)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
schemes <- c("complete","z","rna","b1","b2","full_no_rna","full","full_K27","full_B2","raw",
             "without_k36","k36_only","no_pair1","with_ac","with_ub","baseline")
models <- lapply(weights,function(w)paste(w$scope[1L],w$region[1L],sep="/"))
names(weights) <- unlist(models,use.names=FALSE)
stopifnot(!anyDuplicated(names(weights)))

# 29s15.1  Place every version on identical genomic resamples ----
# A site excluded for missing measurements contributes zero to
# the numerator and to the mass. Keep the full chromosome draw
# in every model to make differences estimable draw by draw.
boot <- resample_sides(d$chrom)
change_after_matching <- function(band,assay,cohort,left,right,eligible,scale) {
  n <- ncol(left)%/%2L
  effects <- libraries <- list()
  for (scheme in schemes) {
    x <- weights[[paste(scheme,band,sep="/")]]
    selected <- paired_sides(x,d,eligible)
    w <- matrix(0,nrow(d),2L)
    w[selected$use,] <- selected$w
    a <- left
    b <- right
    a[!selected$use,] <- b[!selected$use,] <- 0
    stopifnot(all(is.finite(a+b)))
    arms <- oriented_pair(w,a,b)
    if (scale=="ratio") {
      value <- log2(colSums(arms$upper)/colSums(arms$lower))
      draws <- log2(boot(arms$upper)/boot(arms$lower))
    } else {
      value <- colSums(arms$upper-arms$lower)
      draws <- boot(arms$upper-arms$lower)/as.vector(boot(rowSums(w)))
    }
    if (scheme=="complete") {
      original <- value
      original_draws <- draws
    }
    # Pair the two estimators within each animal and each draw.
    # Subtracting independently calculated interval endpoints would
    # discard that dependence.
    key <- cbind(data.table(region=band,assay=assay,cohort=cohort,scheme=scheme),selected$stats)
    estimate <- library_effect(value,draws)
    shift <- library_effect(value-original,draws-original_draws)
    setnames(shift,paste0("minus_original_",names(shift)))
    effects[[scheme]] <- cbind(key,estimate,shift)
    libraries[[scheme]] <- cbind(key,data.table(genotype=rep(c("ctrl","mut"),each=n),sample=rep(seq_len(n),2L),
              value=value,original=original,difference=value-original))
  }
  list(effects=rbindlist(effects),samples=rbindlist(libraries))
}

# 29s15.2  Compare H3K27me3 pooled ratios and mean log differences ----
# Use all 16 orientations on the chosen distance band. The full_K27
# fit includes the plotted response as a balance covariate.
present <- rep(TRUE,nrow(d))
histone <- function(mode) {
  panel <- me3_panel(mode,d)
  values <- list()
  for (band in bands) for (age in age_labels) {
    i <- if (age=="P12") 1:8 else 9:16
    left <- panel$values[[band]]$left[,i]
    right <- panel$values[[band]]$right[,i]
    values[[length(values)+1L]] <- list(band,paste0("H3K27me3_",mode),age,left,right,present,"ratio")
    values[[length(values)+1L]] <- list(band,paste0("H3K27me3log_",mode),age,
                          log2(left+panel$pseudo),log2(right+panel$pseudo),present,"difference")
  }
  values
}

# 29s15.3  Compare RNA and both batches of adult DNA ----
# Require ten shared CpGs on the less-covered side. RNA uses log2
# CPM with an offset of 0.25. DNA uses percentage points.
additional <- list()
for (band in bands) {
  y <- rna[[band]]
  additional[[length(additional)+1L]] <- list(band,"RNA","adult",log2(y$left+.25),log2(y$right+.25),
                                               present,"difference")
  panel <- dna[[band]]
  enough <- pmin(panel$left$ncg,panel$right$ncg)>=10L
  cohorts <- c(batch1="adult_B1",batch2="adult_B2",pooled="adult",early="P12")
  assays <- c("5mCG"="mc","5hmCG"="hmc","sum"="sum")
  for (name in names(cohorts)) for (assay in names(assays)) {
    i <- dna_contrasts[[cohorts[[name]]]]
    mark <- assays[[assay]]
    additional[[length(additional)+1L]] <- list(band,assay,name,100*panel$left[[mark]][,i],
                            100*panel$right[[mark]][,i],enough,"difference")
  }
}
series <- list(plot=histone("plot"),raw=c(histone("map30"),histone("unique"),histone("mono")),
               additional=additional)
for (mode in names(series)) {
  estimates <- parallel::mclapply(series[[mode]],function(x)do.call(change_after_matching,x),mc.cores=workers)
  bad <- which(!vapply(estimates,is.list,TRUE))
  if (length(bad)) stop(mode," comparison ",bad[1L]," ",estimates[[bad[1L]]])
  effects <- rbindlist(lapply(estimates,"[[","effects"))
  samples <- rbindlist(lapply(estimates,"[[","samples"))
  print(effects[region=="outer" & scheme %in% c("complete","full","full_K27") & cohort %in% c("adult","pooled"),
                .(scheme,assay,estimate,minus_original_estimate,minus_original_low,minus_original_high)])
  prefix <- file.path(out,paste0("conditional_",mode))
  write_precise(effects,paste0(prefix,".tsv.gz"))
  write_precise(samples,paste0(prefix,"_samples.tsv.gz"))
  cat("Saved",nrow(effects),"conditional contrasts in",prefix,"\n")
}
