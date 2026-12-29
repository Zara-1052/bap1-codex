# 64_atac/section_64q_background.R
# Does surrounding non-peak DNA shift with the strongest regional changes?
# Unit    A 10 kb autosomal bin outside the peak flanks, then one 2 Mb neighborhood.
# Inputs  64a library order, 64d all-fragment Q15 grid, 64b full peaks and 64p regional tests.
# Outputs 64_atac/regional/{background_support.tsv.gz,background_by_date.tsv,
#         background_summary.tsv,regional_bins_2Mb_with_background.tsv,
#         reported_strict.tsv,bed_strict.tsv} and background.rds.
# From research/R in mariner_env run   Rscript 64_atac/section_64q_background.R

suppressPackageStartupMessages({library(GenomicRanges);library(data.table)})
source("shared/precision.R")
folder <- "64_atac/tables"
out <- "64_atac/regional"
data.table::setDTthreads(1L)
samples <- read.delim(file.path(folder,"libraries.tsv"))
peaks <- read.delim(file.path(folder,"universe_fullpeak_autosomal.tsv.gz"))
grid <- read.delim(file.path(folder,"bins10k.tsv.gz"))
counts <- data.table::fread(file.path(folder,"counts_bins10k_q15.tsv.gz"),data.table=FALSE)
regional <- read.delim(file.path(out,"regional_bins_2Mb.tsv"))
stopifnot(identical(grid$rid,counts$rid),identical(samples$library,names(counts)[-1]))
M <- as.matrix(counts[samples$library])

# 1. A bin's left edge is start-1 in BED. Historical selection
# excluded even a bin touching the right boundary of the padded
# peak. Contrast this with positive overlap under the same start,
# then restore the zero-based start of the source BED as well.
flank <- 5000L
ranges <- with(grid,GRanges(chr,IRanges(start,end)))
background <- function(start_shift,right_extra) {
  interval <- with(peaks,GRanges(chr,IRanges(start+start_shift-flank,end+flank+right_extra)))
  GenomicRanges::countOverlaps(ranges,interval,ignore.strand=TRUE)==0L
}
grid$mb2 <- (grid$start-1L)%/%2000000L
grid$reported <- background(0L,1L)
grid$reported_strict <- background(0L,0L)
grid$bed_strict <- background(1L,0L)
choices <- c("reported","reported_strict","bed_strict")
print(colSums(grid[choices]))
print(head(subset(grid,reported!=bed_strict)))
write_precise(grid,file.path(out,"background_support.tsv.gz"))

# 2. Measure the fraction of the library's eligible background in
# each neighborhood. A 10 kb fragment can cover two adjacent bins
# and both entries are retained. Sum library fractions within a
# genotype, add 1e-9, then take the log2 mutant-control ratio.
region_signal <- function(keep) {
  annotations <- grid[keep,c("chr","mb2")]
  m <- M[keep,,drop=FALSE]
  key <- paste(annotations$chr,annotations$mb2)
  j <- match(unique(key),key)
  region <- annotations[j,]
  region$n_bg_bins <- tabulate(match(key,unique(key)),nbins=nrow(region))
  local <- rowsum(m,key,reorder=FALSE)
  stopifnot(identical(rownames(local),key[j]))
  totals <- colSums(m)
  fraction <- sweep(local,2L,totals,"/")
  difference <- function(date) {
    use <- samples$date==date
    m <- rowSums(fraction[,use & samples$genotype=="mut"])
    c <- rowSums(fraction[,use & samples$genotype=="ctrl"])
    log2((m+1e-9)/(c+1e-9))
  }
  region$bg_log2_mut_ctrl_250310 <- difference(250310L)
  region$bg_log2_mut_ctrl_250731 <- difference(250731L)
  region$bg_log2_mean <- (region$bg_log2_mut_ctrl_250310+region$bg_log2_mut_ctrl_250731)/2
  region$bg_frags <- rowSums(local)
  region$eligible <- region$n_bg_bins>=20L & region$bg_frags>=2000L
  eligible <- region$bg_log2_mean[region$eligible]
  region$bg_z <- ifelse(region$eligible,(region$bg_log2_mean-mean(eligible))/sd(eligible),NA_real_)
  list(region=region,totals=totals,counts=local,fraction=fraction)
}
results <- lapply(setNames(choices,choices),function(choice) region_signal(grid[[choice]]))
saveRDS(results,file.path(out,"background.rds"))

# 3. Standardize over all qualified neighborhoods, including those
# with fewer than ten peaks. Keep the peak scan sorted by its median
# and explicitly mark where the background could not be estimated.
summary <- measurements <- list()
for (choice in choices) {
  d <- results[[choice]]$region
  measurements[[choice]] <- data.frame(rule=choice,d)
  b <- d[d$eligible,setdiff(names(d),"eligible")]
  j <- match(paste(regional$Peak_Chr,regional$bin),paste(b$chr,b$mb2))
  stopifnot(!anyDuplicated(paste(b$chr,b$mb2)))
  joined <- data.frame(regional,mb2=regional$bin,b[j,setdiff(names(b),"mb2")],row.names=NULL)
  summary[[choice]] <- data.frame(rule=choice,background_bins=sum(grid[[choice]]),
    eligible_regions=nrow(b),mean=mean(b$bg_log2_mean),sd=sd(b$bg_log2_mean),outliers=sum(abs(b$bg_z)>4),
    both=sum(!is.na(j)),r=cor(joined$med,joined$bg_log2_mean,use="complete.obs"))
  print(b[abs(b$bg_z)>4,])
  name <- if (choice=="reported") "regional_bins_2Mb_with_background" else choice
  write_precise(joined,file.path(out,paste0(name,".tsv")))
}
summary <- do.call(rbind,summary)
print(summary)
write_precise(summary,file.path(out,"background_summary.tsv"))
write_precise(do.call(rbind,measurements),file.path(out,"background_by_date.tsv"))
cat("Saved autosomal neighborhood contrasts and all eligibility decisions in",out,"\n")
