# 29_marker_signals/section_29ms04_proxy_shifts.R
# How much does the apparent one-pair signal differ from the measured genotype contrast?
# Unit    one candidate track or site difference under common chromosome resampling
# Inputs  29ms02 exclusive support and 29ms03 signed site values
# Outputs 29_marker_signals/tables/ me1_proxy_support.tsv and me1_proxy_shifts.tsv
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms04_proxy_shifts.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/proxy_tracks.R")
source("29_sides/shared_contrasts.R")
out <- marker_root
grid <- fread(file.path(out,"me1_proxy_grid.tsv"))
candidates <- fread(file.path(out,"me1_proxy_candidates.tsv"))
sites <- as.data.table(tsv_decimal(file.path(out,"me1_proxy_sites_decimal.tsv.gz")))

# 29ms04.1  Compare proportions among bins exclusive to a candidate ----
# Pool all other preparations before forming each denominator.
# Independently compare just the other three of the same genotype.
# Every draw keeps the track and fragment sources together.
groups <- split(grid,by=c("assay","mode"),sorted=TRUE)
support <- list()
for (d in groups) {
  chosen <- d[nominated==TRUE]
  stopifnot(uniqueN(chosen$chrom)==5L,uniqueN(d$candidate)==8L,
            uniqueN(chosen$candidate)==1L,chosen$candidate[1L] %in% candidates$nomination)
  boot <- resample_sides(chosen$chrom)
  for (comparison in c("all","same_genotype")) {
    other <- d[!nominated & (comparison=="all" | match_genotype)]
    totals <- other[,.(hits=sum(exclusive_positive),n=sum(exclusive)),by=chrom]
    totals <- totals[match(chosen$chrom,chrom)]
    counts <- cbind(chosen$exclusive_positive,chosen$exclusive,totals$hits,totals$n)
    observed <- colSums(counts)
    a <- observed[1L]/observed[2L]
    b <- observed[3L]/observed[4L]
    sampled <- boot(counts)
    first <- sampled[,1L]/sampled[,2L]
    second <- sampled[,3L]/sampled[,4L]
    stopifnot(all(is.finite(first+second)),all(second>0))
    difference <- as.numeric(quantile(first-second,c(.025,.975)))
    ratio <- as.numeric(quantile(first/second,c(.025,.975)))
    support[[length(support)+1L]] <- data.table(assay=d$assay[1L],mode=d$mode[1L],comparison=comparison,
        nominated=chosen$candidate[1L],hits=observed[1L],n=observed[2L],other_hits=observed[3L],
        other_n=observed[4L],fraction=a,other_fraction=b,diff=a-b,low=difference[1L],high=difference[2L],
        rr=a/b,rr_low=ratio[1L],rr_high=ratio[2L],n_draw=nrow(sampled))
  }
}
report <- rbindlist(support)
print(report[,.(assay,mode,comparison,fraction,other_fraction,diff,low,high)])

# 29ms04.2  Resolve the shift into same-date and between-date components ----
# The sign tally here retains zeros in the denominator, unlike
# 29ms03's conditional fraction among nonzero measurements.
sites[,candidate_minus_joint:=candidate_pair-full_panel]
sites[,candidate_minus_disjoint:=candidate_pair-other_pairs]
terms <- setdiff(names(sites),c("landmark","chrom","center","held","primary"))
sets <- list(all=rep(TRUE,nrow(sites)),selected=sites$primary,held=sites$primary & sites$held)
contrasts <- list()
for (label in names(sets)) {
  use <- sets[[label]]
  x <- sites[use]
  boot <- resample_sides(x$chrom)
  n <- as.vector(boot(rep(1,nrow(x))))
  stopifnot(min(n)>0)
  for (term in terms) {
    v <- x[[term]]
    samples <- as.vector(boot(v))/n
    bounds <- as.numeric(quantile(samples,c(.025,.975)))
    contrasts[[length(contrasts)+1L]] <- data.table(panel=label,variable=term,n=nrow(x),
       nchrom=uniqueN(x$chrom),mean=mean(v),low=bounds[1L],high=bounds[2L],median=median(v),
       negative=sum(v<0),positive=sum(v>0),same_proxy_sign=sum(v*x$k27me1_d>0),n_draw=length(n))
  }
}
shifts <- rbindlist(contrasts)
print(shifts[panel=="selected",.(variable,mean,low,high,negative,positive)])
write_precise(report,file.path(out,"me1_proxy_support.tsv"))
write_precise(shifts,file.path(out,"me1_proxy_shifts.tsv"))
cat("Saved support and collection comparisons in",out,"\n")
