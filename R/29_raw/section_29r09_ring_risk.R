# 29_raw/section_29r09_ring_risk.R
# After matching local context, how much more common is an ordered RING1B gain at an acquisition?
# Unit    a site supplying one binary event or continuous measurement in a refitted chromosome omission
# Inputs  29r08 event and context table, 29r06 adjustment definitions
# Outputs 29_raw/tables/ matched risks, all chromosome omissions, weights and jackknife intervals
# From research/R in mariner_env run
# Rscript 29_raw/section_29r09_ring_risk.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- raw_root
d <- readRDS(file.path(out,"ring_context.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
designs <- list(raw=character(),simple=ring_simple,context=ring_context,
  independent_ctrl=c(ring_context,"earlier_ctrl"),
  baseline_me3=c(ring_context,"earlier_ctrl","me3_c"),
  plus_K36=c(ring_context,"earlier_ctrl","me3_c","k36me2_d","e_me3_d"),
  control_only=c("atac_c","ub_c","ac_c","e_me3_c","me3_c","k36me2_c","earlier_ctrl","lnref","lntss","gc","pc_c"))
features <- c("ring_gain","map30_both_strict","recurring","confirmed","reproducible","map30_plus",
              "map30_minus","map30_all_negative","positive_plot","ring_d","balanced","earlier_ctrl",
              "primary_ctrl","me3_c","k36me2_d","e_me3_d")

# 29r09.1  Compute a risk ratio only for binary readouts ----
# The upper group consists of acquired sites. Its risk is the sum
# of the fitted acquisition weights at event-positive sites. Keep the
# observed case counts and the effective sample sizes side by side.
fit_risk <- function(x,model) {
  cols <- designs[[model]]
  design <- if (length(cols)) as.matrix(x[,..cols]) else matrix(0,nrow(x),0L)
  fit <- overlap_weights(x$relative_new,design)
  a <- fit$high
  b <- fit$low
  worst <- if (nrow(fit$balance)) max(abs(fit$balance$weighted_smd)) else 0
  case <- x$relative_new
  records <- lapply(features,function(name) {
    y <- x[[name]]
    binary <- is.logical(y)
    hi <- sum(a*y)
    lo <- sum(b*y)
    data.table(model,feature=name,n_new=sum(case),n_rest=sum(!case),
        n_positive_new=if (binary) sum(y[case]) else NA_real_,
        n_positive_rest=if (binary) sum(y[!case]) else NA_real_,
        ess_new=1/sum(a^2),ess_rest=1/sum(b^2),max_smd=worst,
        new=hi,rest=lo,effect=hi-lo,relative=if (binary && lo>0) hi/lo else NA_real_)
  })
  list(results=rbindlist(records),weights=data.table(landmark=x$landmark,w_new=a,w_rest=b))
}
initial <- fit_risk(d,"independent_ctrl")
print(initial$results[feature %in% c("ring_gain","reproducible","ring_d")])

# 29r09.2  Refit after removing each chromosome ----
# In contrast with the fixed-weight influence calculation, each
# omission changes the sites and the acquired-versus-rest match.
# Form ratio uncertainty on the natural log scale only when all
# nineteen deletions have a finite positive estimate.
add_interval <- function(full,omitted,field) {
  draws <- do.call(rbind,lapply(omitted,function(fit) fit$results[[field]]))
  usable <- colSums(!is.finite(draws))==0L
  if (field=="relative") usable <- usable & colSums(draws<=0,na.rm=TRUE)==0L
  values <- draws[,usable,drop=FALSE]
  point <- full[[field]][usable]
  limits <- data.table(min=apply(values,2L,min),max=apply(values,2L,max))
  if (field=="relative") {
    values <- log(values)
    point <- log(point)
  }
  k <- nrow(values)
  deviations <- sweep(values,2L,colMeans(values),"-")
  se <- sqrt(colSums(deviations^2)*(k-1L)/k)
  radius <- qt(.975,k-1L)*se
  lower <- point-radius
  upper <- point+radius
  if (field=="relative") {
    lower <- exp(lower)
    upper <- exp(upper)
  }
  limits[,c("low","high"):=list(lower,upper)]
  full[usable,(paste0(field,"_",names(limits))):=limits]
  full
}
estimate_model <- function(model) {
  full <- fit_risk(d,model)
  omitted <- setNames(lapply(autos,function(chr)fit_risk(d[chrom!=chr],model)),autos)
  for (fit in omitted) stopifnot(identical(fit$results$feature,full$results$feature))
  effects <- add_interval(full$results,omitted,"effect")
  effects <- add_interval(effects,omitted,"relative")
  weights <- rbindlist(lapply(c(list(all=full),omitted),"[[","weights"),idcol="omitted")
  summary <- rbindlist(lapply(omitted,"[[","results"),idcol="omitted")
  list(results=effects,weights=weights,omissions=summary)
}
fits <- parallel::mclapply(names(designs),estimate_model,mc.cores=workers)
names(fits) <- names(designs)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop("Failure for ",names(fits)[bad[1]]," ",fits[[bad[1]]])
effects <- rbindlist(lapply(fits,"[[","results"))
weights <- rbindlist(lapply(fits,"[[","weights"),idcol="model")
omissions <- rbindlist(lapply(fits,"[[","omissions"))
print(effects[feature %in% c("ring_gain","reproducible"),.(model,feature,ess_new,ess_rest,new,rest,
        relative,relative_low,relative_high)])
write_precise(effects,file.path(out,"ring_matched.tsv"))
write_precise(omissions,file.path(out,"ring_risk_omissions.tsv.gz"))
saveRDS(weights,file.path(out,"ring_risk_weights.rds"))
cat("Saved",nrow(effects),"risk and continuous contrasts under",out,"\n")
