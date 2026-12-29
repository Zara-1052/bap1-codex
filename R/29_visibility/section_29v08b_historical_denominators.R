# 29_visibility/section_29v08b_historical_denominators.R
# Why was the mask interval missing for the original held-out chromosomes?
# Unit    one paired arm contrast and its sampled chromosomes under each denominator rule
# Inputs  29v08 enrolled weights and 29w03 unit roster
# Outputs 29_visibility/historical/ mask_weighted_hidden_first.tsv and draw_impact.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v08b_historical_denominators.R

# Historical calculation. Use 29v08 for the corrected definition.
library(data.table)
setDTthreads(1L)
source("29_sides/shared_contrasts.R")
source("29_visibility/fragment_visibility.R")
units <- fread(file.path(window_path,"mask_units.tsv.gz"))[,row:=.I]
weights <- fread(file.path(out,"mask_weights.tsv.gz"))
updated <- fread(file.path(out,"mask_weighted_hidden.tsv"))
dest <- "29_visibility/historical"
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
fields <- c("family","model","area")

# 29v08b.1  Restore absent sites at zero mass ----
# The original acquired and gene comparisons already subset their
# observations. The remaining comparisons drew chromosomes from
# the entire roster of summits or flanks, including unused sites.
former_draws <- function(d) {
  family <- d$family[1]
  area <- d$area[1]
  rows <- d$row
  if (family=="summit" && d$model[1]!="acquired") rows <- units[panel=="summit",row]
  if (family=="sides") rows <- units[region==area & panel %in% c("left","right"),row]
  j <- match(d$row,rows)
  stopifnot(!anyNA(j))
  w <- matrix(0,length(rows),2L)
  w[j,] <- as.matrix(d[,.(upper,lower)])
  x <- units[rows]
  boot <- resample_sides(x$chrom)
  mass <- boot(w)
  point <- colSums(w*x$hidden_fraction)
  fraction <- boot(w*x$hidden_fraction)/mass
  delta <- fraction[,1L]-fraction[,2L]
  # NumPy quantile returned two missing limits for even a single
  # undefined value. Excluding only failed draws would condition
  # on their support and answer a different question.
  empty <- which(!is.finite(delta))
  q <- if (length(empty)) c(NA_real_,NA_real_) else as.numeric(quantile(delta,c(.025,.975)))
  cbind(d[1L,..fields],data.table(n=nrow(x),positive=sum(rowSums(w)>0),upper_n=sum(w[,1]>0),
      lower_n=sum(w[,2]>0),ess_upper=1/sum(w[,1]^2),ess_lower=1/sum(w[,2]^2),
      upper=point[1],lower=point[2],difference=point[1]-point[2],chr_low=q[1],chr_high=q[2],
      chromosomes=uniqueN(x$chrom),draws=nrow(mass),empty=length(empty),
      first_empty=if (length(empty)) min(empty)-1L else NA_integer_))
}
former <- rbindlist(lapply(split(weights,by=fields),former_draws))
write_precise(former[,names(updated),with=FALSE],file.path(dest,"mask_weighted_hidden_first.tsv"))

# 29v08b.2  Trace both the number of sites and the consequence for intervals ----
check <- merge(former,updated,by=fields,suffixes=c("_first","_current"))
impact <- check[,.(family,model,area,chromosomes,draws,empty,first_empty,extra_rows=n_first-n_current,
     difference_first,difference_current,change=difference_current-difference_first,
     chr_low_first,chr_high_first,chr_low_current,chr_high_current)]
print(impact[empty>0L])
print(impact[,.(fewer_rows=sum(extra_rows>0),restored=sum(is.na(chr_low_first) & !is.na(chr_low_current)),
    max_difference=max(abs(change)))])
write_precise(impact,file.path(dest,"draw_impact.tsv"))
cat("Saved the superseded comparison and denominator changes in",dest,"\n")
