# 25_ring1b/section_25ag2_tied_ratios.R
# Can a zero centred RING1B difference look directional after taking logarithms?
# Unit    One held-out peak and the central reference ratio(s) in its decile.
# Inputs  25x3 endpoint counts, 25ae strata and 25ag selected peak masks.
# Outputs 25_ring1b/tables/support/ exact ties, changes in agreement and alternative effects.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25ag2_tied_ratios.R

library(data.table)
setDTthreads(1L)
source("25_ring1b/peak_responses.R")
root <- "25_ring1b/tables"
out <- file.path(root,"support")
inputs <- readRDS(file.path(root,"measurements.rds"))
profiles <- readRDS(file.path(out,"heldout_inputs.rds"))
peaks <- readRDS(file.path(out,"peak_effects.rds"))
reported <- fread(file.path(out,"heldout.tsv"))

# 25ag2.1  Test direction without subtracting nearly equal logarithms ----
# The library scales cancel within a pair. Denote the half-count
# adjusted ratio by A/B, with integer A=2*mutant+1 and B=2*control+1.
# A centred log ratio is zero when (A/B)^2 equals the product of
# the two middle reference ratios, including the same ratio twice
# for an odd-sized reference. Check the integer products at any
# potential tie, reaching a decision without a numerical tolerance.
compare_ratio <- function(mut,ctrl,reference,bin) {
  a <- 2*mut+1
  b <- 2*ctrl+1
  ratio <- a/b
  answer <- numeric(length(a))
  for (group in sort(unique(bin))) {
    use <- which(bin==group)
    ref <- use[reference[use]]
    sorted <- ref[order(ratio[ref])]
    j <- sorted[ceiling(length(ref)/2)]
    k <- sorted[floor(length(ref)/2)+1L]
    lhs <- a[use]^2*b[j]*b[k]
    rhs <- b[use]^2*a[j]*a[k]
    # Larger products may be rounded, but are unambiguous if
    # separated by more than 16 floating-point units.
    close <- abs(lhs-rhs)<=16*.Machine$double.eps*pmax(lhs,rhs)
    # At the few high-coverage ties, cancel factors in the
    # cross-products before multiplication to keep integers exact.
    gcd <- function(x,y) {
      while (y!=0) {
        remainder <- x%%y
        x <- y
        y <- remainder
      }
      x
    }
    for (h in which(close & pmax(lhs,rhs)>=2^53)) {
      u <- use[h]
      left <- c(a[u],a[u],b[j],b[k])
      right <- c(b[u],b[u],a[j],a[k])
      for (m in 1:4) for (n in 1:4) {
        divisor <- gcd(left[m],right[n])
        left[m] <- left[m]/divisor
        right[n] <- right[n]/divisor
      }
      lhs[h] <- prod(left)
      rhs[h] <- prod(right)
    }
    stopifnot(all(lhs[close]<2^53),all(rhs[close]<2^53))
    answer[use] <- sign(lhs-rhs)
  }
  answer
}

# 25ag2.2  Identify every moved sign under both logarithm implementations ----
# These decisions affect the strict > 0 test. They do not change
# the DESeq2 call or the peak set used to define the sample pairs.
comparisons <- effects <- list()
for (key in names(profiles)) {
  version <- strsplit(key," ",fixed=TRUE)[[1L]][1L]
  method <- strsplit(key," ",fixed=TRUE)[[1L]][2L]
  record <- profiles[[key]]
  rows <- match(record$profiles$peak,peaks$key)
  d <- peaks[rows]
  historical <- record$profiles$change[,1:4]
  counts <- if (method=="with_duplicates") inputs$paired$withdup else
    if (version=="historical") inputs$paired$dedup else inputs$paired$whole
  depths <- if (method=="with_duplicates") inputs$depth$frag_all_q15 else inputs$depth$frag_dedup_q15
  counts <- counts[rows,]
  strata <- record$profiles$bin
  noncalls <- d$call=="other"
  native <- pair_changes(log_cpm(counts,setNames(depths,inputs$depth$library)),
                         strata,noncalls,named_pairs[1:4])
  exact <- vapply(1:4,function(i)
    compare_ratio(counts[,named_pairs$num[i]],counts[,named_pairs$den[i]],noncalls,strata),
    numeric(nrow(d)))
  colnames(exact) <- colnames(historical)
  moved <- which(sign(native)!=exact | sign(historical)!=exact | exact==0L,arr.ind=TRUE)
  comparisons[[key]] <- data.table(version,method,peak=d$key[moved[,1]],pair=colnames(exact)[moved[,2]],
      old=historical[moved],native=native[moved],exact=exact[moved])
  stopifnot(all(comparisons[[key]]$exact==0L))
  wanted <- version
  tests <- reported[version==wanted & counts_for_eval==paste0("fragments_",method)]
  effects[[key]] <- rbindlist(lapply(seq_len(nrow(tests)),function(i) {
    test <- tests[i]
    label <- paste0(test$call_design,"_",test$norm,"_frag ",test$direction)
    mask <- record$masks[[label]]
    pair <- test$eval_pair
    sgn <- if (test$direction=="up") 1 else -1
    eligible <- mask$selected
    baseline <- mask$reference
    stopifnot(length(eligible)==test$n_calls)
    cbind(test,data.table(native_fraction=mean(sgn*native[eligible,pair]>0),
        exact_fraction=mean(sgn*exact[eligible,pair]>0),exact_background=mean(sgn*exact[baseline,pair]>0),
        exact_signed_effect=mean(sgn*ifelse(exact[eligible,pair]==0,0,historical[eligible,pair]))))
  }))
}
ties <- rbindlist(comparisons)
results <- rbindlist(effects)
results[,difference:=exact_fraction-frac_same_dir]
print(ties[,.(ties=.N,rounded_in_source=sum(old!=0),rounded_in_R=sum(native!=0)),by=.(version,method)])
print(results[,.(changed=sum(difference!=0),max_difference=max(abs(difference)),
                  majority_changes=sum((exact_fraction>.5)!=(frac_same_dir>.5))),by=version])
write_precise(ties,file.path(out,"exact_ties.tsv.gz"))
write_precise(results,file.path(out,"tie_effects.tsv"))
cat("Saved all exact strict-direction decisions in",out,"\n")
