# 29_coding/section_29c28_individual_balance.R
# Does the within-gene H3K27me3 contrast survive matching every comparison library?
# Unit    a high and low K36 block pair in one split, with one held-out H3K27me3 half
# Inputs  29c15–17 block signals and weights, 29c23 decomposition helpers
# Outputs 29_coding/tables/within_adjusted_* per-feature balance, assignments, outcomes and decompositions
# From research/R in mariner_env run
# Rscript 29_coding/section_29c28_individual_balance.R

library(data.table)
setDTthreads(1L)
source("29_coding/weighted_orientation.R")
source("29_coding/amount_components.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
profiles <- load_blocks("map30")
d <- profiles$blocks
out <- within_out
stage <- study_stage
if (stage=="all" && identical(Sys.getenv("BAP1_DROP_NORMAL"),"1")) {
  stage <- "ub"
  profiles$signal$normal <- NULL
}
rule <- switch(stage,initial="both",ub="combined",all="complete",stop("No rule for ",stage))
markers <- switch(stage,initial=c("ac","me1"),ub=c("ac","me1","ub"),all=c("ac","me1","ub","normal"))
draws <- chromosome_draws(d$chrom)
prior <- orientation_weights()
prefix <- file.path(out,paste0("within_adjusted_",stage,"_"))

# 29c28.1  Match individual raw and log heights in addition to summaries ----
# Include only the baseline controls of each age for H3K27me3.
# All observed acetylation and me1 samples enter the initial version.
# Contrasts forced to zero by these constraints are not outcomes.
individual_signals <- function(half) {
  values <- list()
  for (assay in c("early","adult",markers)) {
    x <- profiles$signal[[assay]]
    indices <- if (assay %in% c("early","adult")) halves[[half]][1:2] else seq_len(ncol(x))
    for (i in indices) {
      name <- profiles$samples[[assay]]$key[i]
      values[[paste0(name,"_raw")]] <- x[,i]
      values[[paste0(name,"_log")]] <- log2(.025+x[,i])
    }
  }
  as.matrix(as.data.table(values))
}

# 29c28.2  Balance K36 orientation and inspect each achieved signal gap ----
fit_split <- function(i,half,direct) {
  assignment <- nominate_blocks(profiles,"internal","k36",i)
  h <- assignment$pair$h
  l <- assignment$pair$l
  terms <- c("midpoint","GC","CG","hidden","unresolved","bp","first","last",
             paste0(c("early_ctrl_","adult_ctrl_"),half))
  for (marker in markers) terms <- c(terms,paste0(marker,c("_ctrl","_effect")))
  small <- features(d,terms,assignment$control)
  result <- list()
  for (method in c("summary","library")) {
    tag <- cbind(data.table(area="internal",driver="k36",mode="map30",match=rule,
                            balance=method,baseline=half),assignment$header)
    x <- if (method=="summary") small else cbind(small,direct)
    fit <- tryCatch(orientation_summary(d,assignment$pair,x),BalanceFailure=function(e)e)
    if (inherits(fit,"BalanceFailure")) {
      result[[method]] <- list(failures=cbind(tag,reason=conditionMessage(fit)))
      next
    }
    w <- fit$weights
    difference <- w[,1L]-w[,2L]
    gap <- as.vector(crossprod(difference,direct))
    if (method=="library") stopifnot(max(abs(gap))<1e-7)
    report <- cbind(tag,fit$info,data.table(training=sum(difference*assignment$assigned),
       validation=sum(difference*assignment$validation),count_imbalance=max(abs(gap)),features=ncol(x)))
    diagnostic <- data.table(variable=colnames(direct),difference=gap,
                            split=i-1L,baseline=half,balance=method)
    selected <- NULL
    if (stage!="all" || method=="library") {
      selected <- cbind(data.table(id=d$id[h],high=d$block[h],low=d$block[l],weight=w[h,1L],
             selected_gap=assignment$assigned[h]-assignment$assigned[l],
             held_gap=assignment$validation[h]-assignment$validation[l]),tag)
    }
    result[[method]] <- list(weights=w,support=report,imbalance=diagnostic,pairs=selected)
  }
  result
}
print(head(individual_signals("A")[,1:4]))
print(fit_split(1L,"A",individual_signals("A"))$library$support)

# 29c28.3  Pool only complete sets of 36 assignments ----
# Measure the held-out early and adult ratios. Applying the 29c23
# decomposition only to these held samples avoids using a baseline
# comparison twice.
decompose_held <- function(w,half) {
  grouping <- gene_terms(d,w)
  keep <- halves[[opposite[[half]]]]
  summaries <- reports <- list()
  for (label in c("early","adult")) {
    arms <- gene_arms(profiles$signal[[label]][,keep],w,grouping$sum_by)
    stats <- amount_summary(grouping$genes,arms,profiles$samples[[label]][keep])$stats
    reports[[label]] <- amount_records(data.table(outcome=label,baseline=half),stats)
    summaries[[label]] <- stats
  }
  early <- summaries$early
  adult <- summaries$adult
  support <- copy(adult$support)
  support[,any_zero:=NA_integer_]
  interaction <- list(center=adult$center-early$center,jack=adult$jack-early$jack,support=support,
       omit=rbind(sweep(adult$omit,2L,early$center,"-"),sweep(-early$omit,2L,adult$center,"+")))
  reports$interaction <- amount_records(data.table(outcome="adult_minus_early",baseline=half),interaction)
  rbindlist(reports)
}
fits <- results <- weights <- contributions <- list()
for (half in names(halves)) {
  direct <- individual_signals(half)
  splits <- parallel::mclapply(1:36,fit_split,half=half,direct=direct,mc.cores=workers)
  bad <- which(!vapply(splits,is.list,TRUE))
  if (length(bad)) stop(half," split ",bad[1]," ",splits[[bad[1]]])
  for (method in c("summary","library")) {
    label <- paste(half,method)
    records <- lapply(splits,"[[",method)
    fits[[label]] <- records
    selected <- Filter(Negate(is.null),lapply(records,"[[","weights"))
    if (length(selected)<36L) {
      cat(label,"incomplete ensemble,",length(selected),"usable splits\n")
      next
    }
    w <- Reduce("+",selected)/36
    if (method=="summary") {
      previous <- block_assignments(d,prior,rule,half)
      stopifnot(max(abs(w-previous))<1e-9)
      readouts <- setdiff(names(profiles$signal),"k36")
    } else {
      readouts <- c("early","adult")
      contributions[[label]] <- decompose_held(w,half)
    }
    tag <- data.table(area="internal",driver="k36",mode="map30",match=rule,balance=method,
                      baseline=half,nomination="k36_ensemble")
    weights[[label]] <- cbind(arm_table(d,w),tag)
    results[[label]] <- assess_weights(profiles,w,tag,readouts,draws)
  }
}
all_fits <- do.call(c,unname(fits))
for (name in c("support","failures","imbalance","pairs")) {
  table <- rbindlist(lapply(all_fits,"[[",name),use.names=TRUE,fill=TRUE)
  if (!ncol(table)) table <- data.table(split=integer(),baseline=character(),balance=character(),reason=character())
  if (name=="support") print(table[,.(n=.N,ess=mean(ess),largest_gap=max(count_imbalance)),by=.(baseline,balance)])
  write_precise(table,paste0(prefix,name,if (name %in% c("support","failures")) ".tsv" else ".tsv.gz"))
}
effects <- rbindlist(lapply(results,"[[","effects"))
print(effects[readout=="adult" & measure=="ratio",.(baseline,balance,estimate,low,high)])
write_precise(effects,paste0(prefix,"effects.tsv"))
write_precise(rbindlist(lapply(results,"[[","samples")),paste0(prefix,"samples.tsv.gz"))
write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
if (length(contributions)) write_precise(rbindlist(contributions),paste0(prefix,"decomposition.tsv"))
cat("Saved full-library balance tests in",out,"\n")
