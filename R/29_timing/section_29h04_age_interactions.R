# 29_timing/section_29h04_age_interactions.R
# Does the H3K27me3 difference between the two H3K36me2 groups grow with age?
# Unit    a high-versus-low contrast within one H3K27me3 library, then mutant minus control at each age
# Inputs  29h02 six-pair and 29k13 earlier weights, 29h03 measurement panels
# Outputs 29_timing/tables/ individual library signals, interaction estimates and chromosome omissions
# From research/R in mariner_env run
# Rscript 29_timing/section_29h04_age_interactions.R

library(data.table)
setDTthreads(1L)
source("29_timing/age_effects.R")
out <- timing_root
d <- timing_cohort()
programs <- timing_weights(d)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
definitions <- list(plot="plot",raw=modes)
signals <- function(method) readRDS(file.path(out,"signals",paste0(method,".rds")))

# 29h04.1  Follow the primary high-to-low ratio within each age ----
# Divide weighted arithmetic means within a library before taking
# log2. A shared per-library multiplier cancels from this quantity.
first <- programs[["primary.base"]]
plots <- signals("plot")
ratio <- function(x,h,l) log2(as.vector(crossprod(h,x)/crossprod(l,x)))
example <- lapply(plots$signal,function(panel) {
  m <- panel$local
  value <- ratio(m,first$weights[,1],first$weights[,2])
  print(data.table(track=colnames(m),log2_ratio=value))
  value
})
print(age_effect(example$P12,example$adult))

# 29h04.2  Keep the other P12 half separate when fitting on one half ----
# All individual library measurements are exported. The paired test
# uses only the unconditioned half after matching on batch A or B.
# With both halves balanced the early result is only descriptive.
measure_area <- function(panel,w,region,metric) {
  difference <- startsWith(region,"local_minus_")
  area <- sub("^local_minus_","",region)
  keep <- if (area %in% c("outer","flank")) panel$clean else rep(TRUE,nrow(w$weights))
  h <- normalise_weights(w$weights[keep,1])
  l <- normalise_weights(w$weights[keep,2])
  results <- samples <- list()
  for (age in age_labels) {
    x <- panel$signal[[age]][[area]][keep,,drop=FALSE]
    high <- as.vector(crossprod(h,x))
    low <- as.vector(crossprod(l,x))
    stopifnot(all(is.finite(high+low)),all(high>0),all(low>0))
    if (metric=="ratio") {
      v <- log2(high/low)
    } else {
      v <- as.vector(crossprod(h-l,log2(x+panel$pseudo)))
    }
    if (difference) {
      # For the additional local signal restrict both measurements
      # to precisely the same eligible flanks before subtraction.
      local <- panel$signal[[age]]$local[keep,,drop=FALSE]
      if (metric=="ratio") v <- ratio(local,h,l)-v else
        v <- as.vector(crossprod(h-l,log2(local+panel$pseudo)-log2(x+panel$pseudo)))
    }
    use <- use_samples(age,w$rule)
    results[[age]] <- v[use]
    samples[[age]] <- data.table(stage=age,sample=colnames(x),rep=rep(1:4,2L),
             condition=rep(c("ctrl","mut"),each=4L),upper=high,lower=low,contrast=v,
             included=seq_along(v) %in% use)
  }
  list(test=age_effect(results$P12,results$adult),libraries=rbindlist(samples))
}

# 29h04.3  Omit each chromosome while preserving the original match ----
# Use this influence check only for the designated local ratio
# measurements. The comparison groups are not fitted again.
omit_chromosomes <- function(panel,w) {
  rbindlist(lapply(autos,function(chr) {
    keep <- d$chrom!=chr
    h <- normalise_weights(w$weights[keep,1])
    l <- normalise_weights(w$weights[keep,2])
    ratios <- lapply(age_labels,function(age)
       ratio(panel$signal[[age]]$local[keep,,drop=FALSE],h,l)[use_samples(age,w$rule)])
    test <- age_effect(ratios[[1L]],ratios[[2L]])
    test[,.(omitted=chr,early,adult,interaction)]
  }))
}
measure_program <- function(w,panel,method) {
  id <- data.table(population=w$population,rule=w$rule,mode=method)
  regions <- names(panel$signal$P12)
  if ("outer" %in% regions) regions <- c(regions,"local_minus_outer")
  if ("flank" %in% regions) regions <- c(regions,"local_minus_flank")
  tests <- libraries <- subtractions <- list()
  for (area in regions) {
    for (metric in c("ratio","meanlog")) {
      label <- cbind(id,data.table(region=area,summary=metric))
      measured <- measure_area(panel,w,area,metric)
      tests[[length(tests)+1L]] <- cbind(label,measured$test)
      if (startsWith(area,"local_minus_")) {
        # Only the difference is defined for this two-region statistic.
        fields <- c("stage","sample","rep","condition","contrast","included")
        subtractions[[metric]] <- cbind(label,measured$libraries[,..fields])
      } else libraries[[length(libraries)+1L]] <- cbind(label,measured$libraries)
    }
  }
  omissions <- if (method %in% c("plot","map30","unique","mono")) cbind(id,omit_chromosomes(panel,w)) else NULL
  list(effects=rbindlist(tests),libraries=rbindlist(libraries),omissions=omissions,
       differences=rbindlist(subtractions))
}

# 29h04.4  Report paired and unpaired uncertainty separately ----
for (source in names(definitions)) {
  results <- list()
  for (method in definitions[[source]]) {
    panel <- signals(method)
    estimates <- parallel::mclapply(programs,measure_program,panel=panel,method=method,mc.cores=workers)
    bad <- which(!vapply(estimates,is.list,TRUE))
    if (length(bad)) stop(method," ",names(programs)[bad[1L]]," ",estimates[[bad[1L]]])
    results <- c(results,estimates)
  }
  effects <- rbindlist(lapply(results,"[[","effects"))
  libraries <- rbindlist(lapply(results,"[[","libraries"))
  omissions <- rbindlist(lapply(results,"[[","omissions"))
  differences <- rbindlist(lapply(results,"[[","differences"))
  print(effects[population=="primary" & rule=="base" & region=="local" & summary=="ratio",
         .(mode,early,adult,interaction,low,high,unpaired_low,unpaired_high)])
  prefix <- file.path(out,paste0("timing_",source,"_"))
  write_precise(effects,paste0(prefix,"effects.tsv.gz"))
  write_precise(libraries,paste0(prefix,"libraries.tsv.gz"))
  write_precise(omissions,paste0(prefix,"omissions.tsv"))
  write_precise(differences,paste0(prefix,"local_differences.tsv.gz"))
}
cat("Saved raw and plotted age comparisons under",out,"\n")
