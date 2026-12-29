# 69_granule_dna/strand_estimators.R
# The first row of each result retains all 19 autosomes. The remaining
# rows delete one autosome at a time, with the sample preparations fixed.
source("69_granule_dna/measurement_tables.R")
source("45_acquisition/genomic_intervals.R")

# Each dyad has weight one regardless of read depth. Missing autosomes
# contribute a zero sum and zero sites before a chromosome is left out.
site_means <- function(chr,y) {
  values <- cbind(sites=1,as.matrix(y))
  stopifnot(nrow(values)==length(chr),all(is.finite(values)),!is.unsorted(chr))
  parts <- matrix(0,19L,ncol(values),dimnames=list(autosomes,colnames(values)))
  parts[unique(chr),] <- rowsum(values,chr,reorder=FALSE)
  sums <- jack_totals(parts)
  stopifnot(all(sums[,1]>0))
  sums[,-1,drop=FALSE]/sums[,1]
}

# Use the opposite physical side when the A direction is negative.
# "Higher" and "lower" denote the proposed high and low sequence score.
# The observed percentage may be smaller on the proposed high side.
oriented_rates <- function(profile,ids,direction) {
  stopifnot(all(abs(direction[ids])==1L))
  high <- profile[ids,,"plus"]
  low <- profile[ids,,"minus"]
  reverse <- direction[ids]<0L
  high[reverse,] <- profile[ids[reverse],,"minus"]
  low[reverse,] <- profile[ids[reverse],,"plus"]
  list(higher=high,lower=low,gap=high-low)
}

# Conditional odds compare discordant draws from the two sides of the
# same CpG. Average the two directional probabilities first, then take
# their log ratio. Signed H estimates cannot serve as probabilities.
gap_estimates <- function(chr,rates,odds=TRUE) {
  values <- cbind(rates$higher,rates$lower,rates$gap)
  if (odds) {
    favor <- rates$higher*(1-rates$lower/100)
    oppose <- rates$lower*(1-rates$higher/100)
    values <- cbind(values,favor,oppose)
  }
  avg <- site_means(chr,values)
  out <- list(higher=avg[,1:2],lower=avg[,3:4],gap=avg[,5:6])
  stopifnot(max(abs(out$higher-out$lower-out$gap))<1e-8)
  if (odds && min(avg[,7:10])>0) out$conditional_log2 <- log2(avg[,7:8]/avg[,9:10])
  out
}

# Estimate the strand slope for both ages in one solve. A new X'X
# and X'Y are required after each deletion. Seven columns include the
# intercept and the two displaced sequence controls.
strand_regression <- function(chr,x,y,check=FALSE) {
  stopifnot(ncol(x)==7L,ncol(y)==2L,nrow(x)==length(chr),nrow(y)==length(chr),
            !is.unsorted(chr),all(is.finite(y)))
  groups <- split(seq_along(chr),factor(chr,levels=1:19))
  moments <- lapply(groups,function(ids) {
    a <- x[ids,,drop=FALSE]
    crossprod(a,cbind(a,y[ids,,drop=FALSE]))
  })
  full <- Reduce("+",moments)
  blocks <- c(list(full=full),setNames(lapply(moments,function(z) full-z),autosomes))
  coefficients <- lapply(blocks,function(z) {
    xx <- z[,1:7]
    if (kappa(xx,exact=TRUE)>1e4) stop("Ill-conditioned strand model")
    solve(xx,z[,8:9])
  })
  if (check) {
    direct <- lm.fit(x,y)
    stopifnot(direct$rank==7L,max(abs(direct$coefficients-coefficients$full))<1e-8)
  }
  # Return both age coefficients for each term, with deletions as rows.
  terms <- lapply(seq_len(ncol(x)),function(j)
    do.call(rbind,lapply(coefficients,function(b) b[j,])))
  list(estimates=setNames(terms,colnames(x)),crossproducts=simplify2array(blocks))
}

# Merged-strand totals weight the two sides by observed coverage within
# a CpG. The resulting dyads still contribute equally to the mean.
merged_estimates <- function(sites,measure,ids,scope) {
  chr <- sites$id$chrom[ids]
  bs <- measure$merged[ids,c("P7_BS","P21_BS")]
  values <- cbind(bs,sites$reference[ids,])
  if (scope=="any") {
    ox <- measure$merged[ids,c("P7_OxBS","P21_OxBS")]
    values <- cbind(values,ox)
  }
  avg <- site_means(chr,values)
  out <- list(T=list(total=avg[,1:2],Methbase=avg[,3:4],vs_Methbase=avg[,1:2]-avg[,3:4]))
  if (scope=="any") {
    out$M <- list(total=avg[,5:6])
    out$H <- list(total=avg[,1:2]-avg[,5:6],negative=site_means(chr,100*(bs<ox)))
  }
  out
}
age_changes <- function(estimates) {
  stopifnot(identical(dim(estimates),c(20L,2L)))
  cbind(P7=estimates[,1],P21=estimates[,2],change=estimates[,2]-estimates[,1])
}
