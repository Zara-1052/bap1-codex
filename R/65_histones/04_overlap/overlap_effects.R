# 65_histones/04_overlap/overlap_effects.R
# Effect calculations for 65t3–6. All widths are in BED base pairs.
source("31_panels/overlap_measures.R")

# Membership and response are determined together. Among reciprocal
# partners, an additional, weaker overlap must not change the partner label.
population <- function(x,choice) {
  rows <- switch(choice,all=rep(TRUE,nrow(x)),target=x$measured,reciprocal=x$paired)
  d <- x[rows,]
  d$gain <- if (choice=="reciprocal") d$partner_label=="up" else d$up>0
  d$loss <- if (choice=="reciprocal") d$partner_label=="dn" else d$dn>0
  stopifnot(!anyNA(d$gain),!anyNA(d$loss))
  d
}

# qcut drops duplicated width boundaries. Unlike 31's previous panel,
# a chromosome with constant width is assigned to a single stratum.
width_strata <- function(d) {
  width <- d$end-d$start
  bin <- integer(nrow(d))
  for (ix in split(seq_len(nrow(d)),d$chrom)) {
    w <- width[ix]
    if (length(unique(w))>1L) bin[ix] <- width_decile(w)-1L
  }
  stopifnot(!anyNA(bin))
  bin
}

# Compare one query label with every other tested row, including the
# opposite direction. The first row is the observation, followed by
# 10,000 chromosome counts with repeated chromosomes kept together.
four_cells <- function(d,case,hit,weights) {
  total <- by_autosome(cbind(hits=case & hit,n=case,ref_hits=!case & hit,ref_n=!case)*1.0,d$chrom)
  rbind(colSums(total),weights%*%total)
}
odds <- function(x) log_odds(x[,"hits"],x[,"n"],x[,"ref_hits"],x[,"ref_n"])
range95 <- function(x) unname(quantile(x,c(.025,.975),na.rm=TRUE,type=7))

# Within each chromosome and width bin, estimate the reference rate
# using rows outside the query group. Both sides must have observations.
balanced_cells <- function(d,case,hit,bin) {
  strata <- data.frame(chrom=d$chrom,bin)
  totals <- aggregate(data.frame(a=as.numeric(case),m=as.numeric(!case),
      h=as.numeric(case & hit),r=as.numeric(!case & hit)),strata,sum)
  totals$included <- totals$a>0 & totals$m>0
  totals$expected <- ifelse(totals$included,totals$r*totals$a/totals$m,NA_real_)
  totals[order(totals$chrom,totals$bin),]
}

# The matched quantity has percentage point units. It has a different
# denominator and interpretation than the raw log2 odds ratio.
effect <- function(d,case,hit,bin,weights,allow_sparse=FALSE) {
  cells <- four_cells(d,case,hit,weights)
  y <- cells[1,]
  stopifnot(y["n"]>0,y["ref_n"]>0)
  log2or <- odds(cells)
  limits <- range95(log2or[-1])
  summary <- data.frame(hits=y[1],n=y[2],ref_hits=y[3],ref_n=y[4],
       pct=100*y[1]/y[2],ref_pct=100*y[3]/y[4],log2OR=log2or[1],low=limits[1],high=limits[2])
  strata <- balanced_cells(d,case,hit,bin)
  use <- strata[strata$included,]
  totals <- matrix(0,19L,3L)
  if (nrow(use)) totals <- by_autosome(use[c("a","h","expected")],use$chrom)
  matched <- colSums(totals)
  null <- weights%*%totals
  missing <- sum(null[,1]==0)
  if (!allow_sparse && (matched[1]<=0 || missing>0)) {
    print(strata); stop("Some draws have no matched reference")
  }
  difference <- 100*(matched[2]-matched[3])/matched[1]
  draws <- 100*(null[,2]-null[,3])/null[,1]
  interval <- if (missing==0) range95(draws) else c(NA_real_,NA_real_)
  adjusted <- data.frame(matched_n=matched[1],matched_hits=matched[2],matched_expected=matched[3],
      matched_difference_pp=difference,matched_low=interval[1],matched_high=interval[2])
  list(summary=cbind(summary,adjusted),strata=strata,empty_draws=missing)
}

# One query can touch both target directions. Keep this intersection
# explicit while calculating the within-query difference of percentages.
within_query <- function(d,case,weights) {
  counts <- by_autosome(cbind(n=case,up=case & d$gain,dn=case & d$loss,
                        both=case & d$gain & d$loss)*1.0,d$chrom)
  observed <- colSums(counts)
  drawn <- weights%*%counts
  valid <- drawn[,1]>0
  stopifnot(observed[1]>0,mean(valid)>.99)
  limits <- range95(100*(drawn[valid,2]-drawn[valid,3])/drawn[valid,1])
  data.frame(n=observed[1],up=observed[2],dn=observed[3],both=observed[4],
    up_pct=100*observed[2]/observed[1],dn_pct=100*observed[3]/observed[1],
    difference_pp=100*(observed[2]-observed[3])/observed[1],
    lo=limits[1],hi=limits[2],usable_draws=sum(valid))
}
