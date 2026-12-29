# 29_shipman/profile_ratios.R
# Rows are the retained windows, columns are independent readouts.
# Fixed weights always refer to this exact row order. First obtain
# weighted mean signals, then take a high/low ratio within library.
source("29_shipman/extreme_windows.R")
profile_ratios <- function(chrom,weights,measure) {
  measure <- as.matrix(measure)
  a <- weights$high
  b <- weights$low
  stopifnot(length(chrom)==nrow(measure),length(a)==length(chrom),length(b)==length(chrom),
            all(is.finite(measure)),all(measure>=0))
  parts <- function(x) rowsum(x,chrom,reorder=FALSE)
  high_by_chr <- parts(measure*a)
  low_by_chr <- parts(measure*b)
  mass_high <- as.numeric(parts(a))
  mass_low <- as.numeric(parts(b))
  if (max(mass_high,mass_low)>=.7) stop("A single chromosome supplies at least 70% of one group")
  high <- colSums(high_by_chr)
  low <- colSums(low_by_chr)
  # The assignment and within-stratum weights are fixed when omitting
  # a chromosome. Divide by the mass on the remaining chromosomes.
  leave_high <- -sweep(high_by_chr,2L,high,"-")/(1-mass_high)
  leave_low <- -sweep(low_by_chr,2L,low,"-")/(1-mass_low)
  stopifnot(min(high,low,leave_high,leave_low)>0)
  list(high=high,low=low,log2_ratio=log2(high/low),omitted=log2(leave_high/leave_low))
}

# This half width measures variation over chromosome deletions.
# One deletion statistic is the mean log ratio across libraries.
chromosome_limit <- function(deleted) {
  n <- length(deleted)
  se <- sqrt((n-1)/n*sum((deleted-mean(deleted))^2))
  qt(.975,n-1L)*se
}
summarize_ratios <- function(x) {
  value <- x$log2_ratio
  estimate <- mean(value)
  omitted <- rowMeans(x$omitted)
  half <- chromosome_limit(omitted)
  data.table(log_ratio=estimate,ratio=2^estimate,n_libraries=length(value),
      library_min=min(value),library_max=max(value),chrom_low=estimate-half,
      chrom_high=estimate+half,chrom_min=min(omitted),chrom_max=max(omitted))
}

# Compare independent library sets. Each observation is one library's
# log2 spatial ratio and each group has its own sample variance.
welch_effect <- function(input,ip) {
  x <- c(var(input)/length(input),var(ip)/length(ip))
  effect <- mean(ip)-mean(input)
  df <- sum(x)^2/sum(x^2/(c(length(input),length(ip))-1L))
  width <- qt(.975,df)*sqrt(sum(x))
  data.table(effect,low=effect-width,high=effect+width,df)
}
