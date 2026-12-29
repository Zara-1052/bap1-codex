# 29_k36/section_29k13_independent_replicates.R
# Does selection in two H3K36 library pairs predict a response in different pairs?
# Unit    an active H2AK119ub gain in either outer quarter of a paired H3K36 contrast
# Inputs  29d1 eligible sites and 29l0 sample-level signals from 03b and 34b
# Outputs 29_k36/tables/splits/ assignments, overlap weights, diagnostics and available-case readouts
# From research/R in mariner_env run
# Rscript 29_k36/section_29k13_independent_replicates.R

library(data.table)
setDTthreads(1L)
source("29_k36/replicate_panels.R")
out <- split_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
adjustments <- c("loc","expression","region")
scopes <- c("training","holdout","all")

# 29k13.1  Select, match baseline and validate on different pairs ----
# Pair numbers here identify library columns. They do not establish
# a litter relationship. Keep one control for matching, choose two
# of the remaining pairs for selection and test in all others.
pair_splits <- function(n) {
  choices <- list()
  for (b in seq_len(n)) {
    remaining <- setdiff(seq_len(n),b)
    for (select in combn(remaining,2L,simplify=FALSE)) {
      validate <- setdiff(remaining,select)
      choices[[length(choices)+1L]] <- list(select=select,baseline=b,validate=validate)
    }
  }
  choices
}
d <- matching_population("training")
panels <- k36_panels(d)
first <- pair_splits(dim(panels$k36me2)[3L])[[1L]]
print(first)
print(panels$k36me2[1L,,])
# The selected change averages differences of log2(1 + height)
# values. Holding out me2 pair 4 leaves five pairs, versus six for
# me3. The alternate mark's control here still uses every primary
# track. See 29k18 for a shared-animal baseline alternative.
split_sites <- function(sites,assays,mark,split) {
  x <- copy(sites)
  a <- assays[[mark]]
  other <- assays[[setdiff(k36_marks,mark)]]
  difference <- a[,2,]-a[,1,]
  x[,score:=ordered_mean(difference[,split$select,drop=FALSE])]
  x[,baseline:=a[,1,split$baseline]]
  x[,validation:=ordered_mean(difference[,split$validate,drop=FALSE])]
  x[,other_baseline:=ordered_mean(other[,1,])]
  rna <- assays$rna
  x[,rna_start:=ordered_mean(rna[,rna_fit])]
  x[,rna_test_c:=ordered_mean(rna[,rna_held])]
  x[,rna_test_m:=ordered_mean(rna[,rna_held+7L])]
  x[,rna_test:=rna_test_m-rna_test_c]
  outer_quarters(x,"score")
}
example <- split_sites(d,panels,"k36me2",first)
print(example[c("n","lower","upper")])
print(example$d[1:4,.(landmark,score,baseline,validation,rna_start,rna_test)])
print(colnames(split_design(example$d,"expression")))

# 29k13.2  Keep rejections and each split's exact group membership ----
# In this analysis only, the exported split indices start at zero
# within the included panel. The reported assay names remain in 29k02.
number_list <- function(x) paste(x-1L,collapse=",")
fit_split <- function(index,splits,sites,assays,mark) {
  split <- splits[[index]]
  arms <- split_sites(sites,assays,mark,split)
  q <- arms$d
  analysis <- list()
  for (adjustment in adjustments) {
    design <- split_design(q,adjustment)
    result <- tryCatch(overlap_weights(arms$high,design),BalanceFailure=function(e)e)
    id <- data.table(mark=mark,run=index-1L,mode=adjustment)
    if (inherits(result,"BalanceFailure")) {
      analysis[[adjustment]] <- list(details=cbind(id,data.table(success=FALSE,reason=conditionMessage(result))))
      next
    }
    h <- result$high
    l <- result$low
    quality <- data.table(success=TRUE,select=number_list(split$select),baseline=split$baseline-1L,
        validate=number_list(split$validate),n=nrow(sites),n_upper=sum(arms$high),n_lower=sum(!arms$high),
        high_cut=arms$upper,low_cut=arms$lower,ess_high=1/sum(h^2),ess_low=1/sum(l^2),
        max_high=max(h),max_low=max(l),worst_imbalance=max(abs(result$balance$weighted_smd)))
    means <- split_means(q,h,l)
    analysis[[adjustment]] <- list(details=cbind(id,quality),effects=cbind(id,means),
                        weights=data.table(index=arms$rows,upper=arms$high,w_high=h,w_low=l))
  }
  analysis
}

# 29k13.3  Average weights over successful splits at the same site ----
# A site can fall into opposite arms in different splits. The two
# averaged columns need not be disjoint. Never drop a zero-weight
# site before matching to the library matrices in the next section.
for (scope in scopes) {
  d <- matching_population(scope)
  panels <- k36_panels(d)
  estimates <- details <- pooled <- list()
  prefix <- file.path(out,paste0("k36_",scope,"_"))
  for (mark in k36_marks) {
    splits <- pair_splits(dim(panels[[mark]])[3L])
    fits <- parallel::mclapply(seq_along(splits),fit_split,splits=splits,sites=d,assays=panels,
                               mark=mark,mc.cores=workers)
    bad <- which(!vapply(fits,is.list,TRUE))
    if (length(bad)) stop(mark," split ",bad[1L]," ",fits[[bad[1L]]])
    individual <- do.call(c,unname(fits))
    details[[mark]] <- rbindlist(lapply(individual,"[[","details"),fill=TRUE)
    estimates[[mark]] <- rbindlist(lapply(individual,"[[","effects"))
    weights <- list()
    for (adjustment in adjustments) {
      values <- matrix(0,nrow(d),2L)
      used <- 0L
      for (fit in fits) {
        a <- fit[[adjustment]]$weights
        if (is.null(a)) next
        values[a$index,] <- values[a$index,]+as.matrix(a[,.(w_high,w_low)])
        used <- used+1L
      }
      stopifnot(used>0L)
      values <- values/used
      stopifnot(all(abs(colSums(values)-1)<1e-12))
      weights[[adjustment]] <- data.table(landmark=d$landmark,w_high=values[,1],w_low=values[,2],
                                          mark=mark,mode=adjustment)
      cat(scope,mark,adjustment,used,"successful splits from",length(fits),"\n")
    }
    pooled[[mark]] <- rbindlist(weights)
    saveRDS(list(landmark=d$landmark,splits=splits,arms=lapply(individual,"[[","weights")),
            paste0(prefix,mark,"_assignments.rds"))
  }
  effects <- rbindlist(estimates)
  weights <- rbindlist(pooled)
  print(effects[outcome %in% c("validation","me3_d","rna_test"),.(mean_diff=mean(diff)),by=.(mark,mode,outcome)])
  write_precise(rbindlist(details,fill=TRUE),paste0(prefix,"splits.tsv"))
  write_precise(effects,paste0(prefix,"effects.tsv.gz"))
  write_precise(weights,paste0(prefix,"weights.tsv.gz"))
  saveRDS(weights,paste0(prefix,"weights.rds"))
}
cat("Saved K36 assignments and effects under",out,"\n")
