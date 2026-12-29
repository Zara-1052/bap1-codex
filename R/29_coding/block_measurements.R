# 29_coding/block_measurements.R
# Two non-overlapping half assignments for the three 8-library panels.
# Every high and low member remains in the same gene on both halves.
source("shared/precision.R")
source("shared/decimal_input.R")
source("29_polycomb/chromosome_draws.R")
source("29_polycomb/overlap_weights.R")
halves <- list(A=c(1L,2L,5L,6L),B=c(3L,4L,7L,8L))
opposite <- c(A="B",B="A")
block_width <- 25000L
study_stage <- match.arg(Sys.getenv("BAP1_BLOCK_STAGE","initial"),c("initial","all","ub","normal"))
study_tables <- "29_coding/tables"
within_out <- if (study_stage=="initial") study_tables else file.path(study_tables,"extension")
stage_name <- function(stem,label,compressed=FALSE) {
  file.path(within_out,paste0(stem,"_",study_stage,"_",label,if (compressed) ".tsv.gz" else ".tsv"))
}

# Split columns at the baseline-to-comparison boundary. Replicate
# order within the two groups must already agree.
group_change <- function(signal) {
  n <- ncol(signal)%/%2L
  stopifnot(2L*n==ncol(signal))
  rowMeans(signal[,n+seq_len(n),drop=FALSE]-signal[,seq_len(n),drop=FALSE])
}
# The original orientation tests compare small changes strictly
# against zero. Apply the old elementary log2 to preserve the final
# bit at cancellations, leaving all normalization arithmetic in R.
historical_log <- function(signal) {
  np <- reticulate::import("numpy",convert=FALSE)
  value <- as.numeric(reticulate::py_to_r(np$log2(as.numeric(signal))))
  dim(value) <- dim(signal)
  dimnames(value) <- dimnames(signal)
  value
}

# Generate all 3! x 3! disjoint roles among six replicate numbers.
# Replicates 1-3 are male and replicates 4-6 female. One of each
# supplies selection, a second pair balance, and the third validation.
k36_roles <- function() {
  permute3 <- function(x) {
    do.call(rbind,lapply(x,function(first) {
      rest <- setdiff(x,first)
      rbind(c(first,rest),c(first,rev(rest)))
    }))
  }
  male <- permute3(1:3)
  female <- permute3(4:6)
  plans <- list()
  for (a in 1:6) for (b in 1:6)
    plans[[length(plans)+1L]] <- list(selected=c(male[a,1L],female[b,1L]),
        control=c(male[a,2L],female[b,2L]),checked=c(male[a,3L],female[b,3L]))
  plans
}

# For each gene take the most and least changed blocks in transcript
# order. Resolve tied extremes toward the TSS using the *first*
# position at ten decimals. Drop a gene if both extremes coincide.
block_pair <- function(d,area,score=NULL) {
  support <- d$expressed
  if (area=="internal") support <- support & d$internal
  if (area=="whole") support <- support & d$bp==block_width
  ids <- which(support)
  z <- data.table(i=ids,id=d$id[ids],ordinal=d$ordinal[ids],total=d$n_full[ids])
  if (is.null(score)) {
    first <- z[ordinal==1L,.(id,h=i)]
    last <- z[ordinal==total,.(id,l=i)]
    same <- first[id %in% last$id]
    h <- same$h
    l <- last$l[match(same$id,last$id)]
    tie_high <- tie_low <- 0L
  } else {
    z[,score10:=round(score[ids]*1e10)/1e10]
    selected <- z[,.(h=i[which.max(score10)],l=i[which.min(score10)],
                    hi=sum(score10==max(score10)),lo=sum(score10==min(score10))),by=id]
    selected <- selected[h!=l]
    h <- selected$h
    l <- selected$l
    tie_high <- sum(selected$hi>1L)
    tie_low <- sum(selected$lo>1L)
    stopifnot(all(score[h]>score[l]))
  }
  stopifnot(all(d$id[h]==d$id[l]),!anyDuplicated(d$id[h]),all(h!=l))
  list(h=h,l=l,tie_high=tie_high,tie_low=tie_low)
}
