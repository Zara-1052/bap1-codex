# 68_amount/split_contrasts.R
# Compare cohorts and window types while pairing the same screening
# assignment and omitted chromosome. Input arrays from 68nm04 contain
# one full estimate followed by 19 omissions, then term and response.
source("68_amount/estimate_slopes.R")
cohort_pairs <- list(c("adult_control","P12_control"),c("adult_mutant","adult_control"),
    c("mice","adult_control"),c("CBM3","CBM2"))
window_pairs <- list(c("loss","stable"),c("gain","stable"),c("loss","gain"),
    c("gain_both","gain_neither"),c("gain_ac_loss","gain_ac"),c("loss_ac_loss","loss_ac"),
    c("loss_ac_loss","gain_ac_loss"),c("P20_high","P20_low"))
read_fits <- function(version,kind) readRDS(file.path("68_amount/fits",paste0(version,"_",kind,".rds")))

# Split order and identical supports are required for a paired
# *sample* contrast. Groups need matching splits but differ in size.
pair_estimates <- function(a,b,op="-",same_support=TRUE) {
  stopifnot(identical(names(a$estimates),names(b$estimates)))
  if (same_support) stopifnot(all(a$support==b$support))
  estimates <- if (op=="average") Map(function(x,y) (x+y)/2,a$estimates,b$estimates) else
      Map("-",a$estimates,b$estimates)
  list(estimates=estimates,support=if (same_support) a$support else NULL)
}
# First average observations from the two mice, then compare
# cohorts, preserving each of the original four biological screens.
by_cohort <- function(fit) {
  m <- fit$meta
  groups <- list()
  for (group in unique(m$group)) {
    rows <- which(m$group==group)
    samples <- list()
    for (sample in unique(m$sample[rows])) {
      i <- rows[m$sample[rows]==sample]
      i <- i[order(m$split[i])]
      keys <- m$split[i]
      stopifnot(identical(keys,age_screens) || identical(keys,"00"))
      counts <- as.matrix(m[i,c("tiles","dyads")])
      rownames(counts) <- keys
      samples[[sample]] <- list(estimates=setNames(fit$estimates[i],keys),support=counts)
    }
    if ("CBM2" %in% names(samples)) {
      samples$mice <- pair_estimates(samples$CBM2,samples$CBM3,"average")
    }
    for (pair in cohort_pairs) {
      if (!all(pair %in% names(samples))) next
      comparison <- paste(pair,collapse="_minus_")
      samples[[comparison]] <- pair_estimates(samples[[pair[1]]],samples[[pair[2]]])
    }
    groups[[group]] <- samples
  }
  groups
}
# Each matrix has one row per omission and one column per response
# or term-response combination. Use t(18) on the genomic jackknife.
summarize_screens <- function(matrices) {
  central <- Reduce("+",matrices)/length(matrices)
  omissions <- central[-1,,drop=FALSE]
  spread <- sqrt(18/19*colSums(sweep(omissions,2,colMeans(omissions))^2))
  half <- qt(.975,18)*spread
  value <- central[1,]
  full <- lapply(matrices,function(x) x[1,])
  data.frame(value,lo=value-half,hi=value+half,
             split_lo=Reduce(pmin,full),split_hi=Reduce(pmax,full),row.names=NULL)
}
# Convert a single comparison to named response rows. Missing laboratory
# channels and unsupported shares are omitted from the release.
reported_slopes <- function(x,group,sample,version,kind) {
  arrays <- x$estimates
  terms <- dimnames(arrays[[1]])[[2]]
  labels <- expand.grid(term=terms,outcome=nano_outcomes,stringsAsFactors=FALSE)
  meta <- data.frame(model=sub(" .*","",labels$term),predictor=sub(".* ","",labels$term),
                     outcome=labels$outcome)
  omit <- if (!version %in% c("positive","mod5")) "share" else character()
  if (any(vapply(lab_ids,function(id) grepl(id,sample,fixed=TRUE),TRUE))) {
    omit <- c(omit,"failed","no_call","different","deleted","min_H","max_H")
  } else omit <- c(omit,"untyped")
  keep <- !meta$outcome %in% omit & !(meta$model=="orientation" & meta$outcome=="share_weighted")
  if (is.null(x$support) || grepl("_minus_",sample,fixed=TRUE)) {
    keep <- keep & meta$model %in% c("level","common","marginal","formation") &
                    meta$predictor %in% c("mean","TM","A","E1")
  }
  selected <- lapply(arrays,function(a) matrix(a,nrow=20)[,keep,drop=FALSE])
  rows <- data.frame(meta[keep,],summarize_screens(selected),group,sample,version,kind,row.names=NULL)
  if (!is.null(x$support)) {
    rows$tiles_min <- min(x$support[,"tiles"])
    rows$tiles_max <- max(x$support[,"tiles"])
    rows$dyads_min <- min(x$support[,"dyads"])
    rows$dyads_max <- max(x$support[,"dyads"])
  }
  rows
}
