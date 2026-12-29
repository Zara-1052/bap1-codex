# 29_sides/section_29s18_central_non_cg.R
# Do the central summit groups differ in protected non-CG cytosines across chemistries?
# Unit    one 4,001 bp window, sequence class, mouse or group track and minimum coverage
# Inputs  29s16–17 per-chromosome context counts, 29h01–02 weighted summit groups
# Outputs 29_sides/tables/noncg/ center effects, denominator checks and per-library comparisons
# From research/R in mariner_env run
# Rscript 29_sides/section_29s18_central_non_cg.R

library(data.table)
setDTthreads(1L)
source("29_sides/non_cg_contrasts.R")
out <- ch_root
d <- timing_cohort()
comparisons <- Filter(function(x)x$population=="primary" && x$rule %in% c("base","RNA","balance_A","balance_B"),
                      timing_weights(d))
stopifnot(length(comparisons)==4L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29s18.1  Enforce minimum coverage in every requested library ----
# The two arms compare different sites. Restrict each independently
# and return its original retained mass even if the fit is unsupported.
test_centers <- function(y,key,panel,minimum) {
  present <- rowSums(panel$weights)>0
  mask <- present & rowSums(y$n<minimum)==0L
  w <- panel$weights[mask,,drop=FALSE]
  retained <- colSums(w)
  stats <- cbind(key,scope=panel$rule,min_n=minimum,n0=sum(present),n=sum(mask),
                         high_support=retained[1L],low_support=retained[2L])
  if (sum(mask)<50L || min(retained)<=0 || uniqueN(d$chrom[mask])<5L)
    return(list(effect=cbind(stats,reported=FALSE)))
  w <- sweep(w,2L,retained,"/")
  boot <- resample_sides(d$chrom[mask])
  comparison <- between_contrast(y$rate[mask,],w,boot)
  sizes <- y$n[mask,]
  effects <- cbind(stats,reported=TRUE,library_effect(comparison$point,comparison$sampled),
       ess_high=1/sum(w[,1L]^2),ess_low=1/sum(w[,2L]^2),
       upper_change=condition_shift(comparison$upper),lower_change=condition_shift(comparison$lower))
  detail <- data.table(library=colnames(sizes),n_windows=nrow(sizes),n_cytosines=colSums(sizes),
         median_cytosines=apply(sizes,2L,median),upper=comparison$upper,
         lower=comparison$lower,contrast=comparison$point)
  list(effect=effects,library=cbind(key,scope=panel$rule,min_n=minimum,detail))
}

# 29s18.2  Change sequence specificity without changing the site weights ----
# Each chemistry is reported separately for individual coverage,
# common sites and the pair of mice absent from the K36 labels.
for (experiment in c("pilot","combined")) {
  windows <- read_ch_windows(experiment)
  selected <- windows[ch_index(windows,d,"local","both")]
  methods <- if (experiment=="combined") "combined" else setdiff(names(ch_mice),"combined")
  designs <- expand.grid(context=names(ch_categories),method=methods,stringsAsFactors=FALSE)
  compare_context <- function(i) {
    context <- designs$context[i]
    method <- designs$method[i]
    y <- ch_rates(selected,method,context)
    key <- data.table(source=method,context=context)
    results <- list()
    for (panel in comparisons) {
      thresholds <- if (panel$rule=="base") c(1L,10L) else 10L
      for (minimum in thresholds)
        results[[length(results)+1L]] <- test_centers(y,key,panel,minimum)
    }
    list(effects=rbindlist(lapply(results,"[[","effect"),fill=TRUE),
         libraries=rbindlist(lapply(results,"[[","library")))
  }
  records <- parallel::mclapply(seq_len(nrow(designs)),compare_context,mc.cores=workers)
  bad <- which(!vapply(records,is.list,TRUE))
  if (length(bad)) stop(designs$method[bad[1L]]," ",records[[bad[1L]]])
  effects <- rbindlist(lapply(records,"[[","effects"),fill=TRUE)
  libraries <- rbindlist(lapply(records,"[[","libraries"))
  print(effects[scope=="base" & min_n==10L & context=="CAC",
                .(source,n,reported,estimate,low,high,chr_low,chr_high)])
  prefix <- file.path(out,paste0("side_noncg_",experiment))
  write_precise(effects,paste0(prefix,"_centers.tsv"))
  write_precise(libraries,paste0(prefix,"_central_libraries.tsv.gz"))
  cat("Saved",nrow(effects),"center comparisons at",prefix,"\n")
}
