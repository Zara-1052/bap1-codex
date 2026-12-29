# 64_atac/section_64p_regional_scan.R
# Are local clusters of accessibility changes larger than for random sets of peaks?
# Unit    One bin containing at least ten tested full peaks on any chromosome.
# Inputs  The complete 64b text table, including non-significant regions and chrX/Y.
# Outputs 64_atac/regional/{regional_bins_2Mb,regional_bins_1Mb,draws,bin_summary,
#         top100_calls,first_attempt}.tsv, peak_bins.tsv.gz and nulls.rds.
# From research/R in mariner_env run   Rscript 64_atac/section_64p_regional_scan.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/formats.R")
folder <- "64_atac/tables"
out <- "64_atac/regional"
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
full <- readRDS(file.path(folder,"reports.rds"))$full
path <- subset(read.delim(file.path(folder,"runs.tsv")),run=="full")$source
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(20261219L)
reader <- reticulate::import("pandas",convert=FALSE)
# Retain the same text-to-double conversion before comparing
# random medians at exact equality, including half-way positions.
original <- reticulate::py_to_r(reader$read_table(path,usecols=as.list(
  c("Peak_Chr","Peak_Start","Peak_End","Conc_ctrl","Conc_mut","Fold","FDR"))))
stopifnot(identical(full$Peak_Chr,original$Peak_Chr),all(full$Peak_Start==original$Peak_Start),
          all(full$Peak_End==original$Peak_End),all(sign(full$Fold)==sign(original$Fold)),
          all((full$FDR<.05)==(original$FDR<.05)))
peak <- data.table::as.data.table(original)
peak[,rid:=seq_len(.N)-1L]
peak[,sig:=FDR<.05]
peak[,up:=sig & Fold>0]
peak[,dn:=sig & Fold<0]
peak[,bin2:=Peak_Start%/%2000000L]
peak[,bin1:=Peak_Start%/%1000000L]
write_precise(as.data.frame(peak),file.path(out,"peak_bins.tsv.gz"))
center <- median(peak$Fold)
cat(nrow(peak),"regions with median Fold",center,"\n")

# 1. Work out the original 2 Mb test first. Assign each peak
# according to its numerical BED start. Sparse bins are excluded
# from testing but their peaks remain eligible for the null.
bin_summary <- function(bin) {
  d <- data.table::copy(peak)
  d$bin <- bin
  b <- d[,.(n=.N,med=median(Fold),up=sum(up),dn=sum(dn)),by=.(Peak_Chr,bin)]
  data.table::setorder(b,Peak_Chr,bin)
  as.data.frame(b[n>=10])
}
groups <- bin_summary(peak$bin2)
print(head(groups))
# The abandoned attempt requested the entire draw matrix without
# replacement. It exceeded the number of peaks on the first bin.
attempt <- data.frame(available=nrow(peak),n=groups$n[1],draws=20000L)
attempt$requested <- attempt$n*attempt$draws
attempt$possible <- attempt$requested<=attempt$available
write_precise(attempt,file.path(out,"first_attempt.tsv"))

# 2. The corrected source draws peak indices with replacement.
# A single median distribution is reused for all bins of size n
# at this resolution. Keep the draws in their generated order
# through each median and save the fingerprint of all row IDs.
draw_null <- function(n,size_mb) {
  draws <- if (n<400L) 20000L else 5000L
  shape <- reticulate::tuple(draws,as.integer(n))
  ids <- array_from_file(rng$choice(nrow(peak),size=shape,replace=TRUE))
  stopifnot(all(dim(ids)==c(draws,n)),min(ids)>=0,max(ids)<nrow(peak))
  values <- matrix(peak$Fold[ids+1L],nrow=draws,ncol=n)
  med <- matrixStats::rowMedians(values)
  bytes <- writeBin(as.integer(t(ids)),raw(),size=4L,endian="little")
  key <- digest::digest(bytes,algo="sha256",serialize=FALSE)
  list(median=med,record=data.frame(size_mb,n,draws,indices=length(ids),sha256=key))
}

# 3. Use the absolute departure from the whole-table median as
# the two-sided statistic. BH applies separately at each resolution.
# The 1 Mb test continues the same random stream but has a new
# cache. No spatial correlation is preserved by this null.
nulls <- draws <- summaries <- list()
for (size in c(2L,1L)) {
  if (size==1L) groups <- bin_summary(peak$bin1)
  label <- function(n) paste0("Mb",size,"_n",n)
  sizes <- unique(groups$n)
  cat(length(sizes),"distinct peak counts for",size,"Mb\n")
  for (n in sizes) {
    sampled <- draw_null(n,size)
    nulls[[label(n)]] <- sampled$median
    draws[[label(n)]] <- sampled$record
  }
  groups$perm_p <- vapply(seq_len(nrow(groups)),function(i) {
    distribution <- nulls[[label(groups$n[i])]]
    extreme <- abs(distribution-center)>=abs(groups$med[i]-center)
    (1+sum(extreme))/(1+length(distribution))
  },numeric(1))
  groups$perm_q <- p.adjust(groups$perm_p,method="BH")
  groups$z_med <- (groups$med-mean(groups$med))/sd(groups$med)
  groups$start_Mb <- groups$bin*size
  groups <- groups[order(-groups$med),]
  hit <- groups$perm_q<.05
  summaries[[as.character(size)]] <- data.frame(size_mb=size,bins=nrow(groups),selected=sum(hit),
        positive=sum(hit & groups$med>0),negative=sum(hit & groups$med<0),
        up=sum(groups$up[hit]),down=sum(groups$dn[hit]))
  print(head(groups,3L))
  write_precise(groups,file.path(out,paste0("regional_bins_",size,"Mb.tsv")))
}
saveRDS(nulls,file.path(out,"nulls.rds"))
write_precise(do.call(rbind,draws),file.path(out,"draws.tsv"))
summary <- do.call(rbind,summaries)
print(summary)
write_precise(summary,file.path(out,"bin_summary.tsv"))

# 4. Which chromosome supplies the smallest probabilities?
# These rank by adjusted probability, unlike the mate screen
# which ranks the gains by their effect size.
ranked <- peak[order(FDR)][1:100]
print(table(ranked$Peak_Chr))
write_precise(as.data.frame(ranked[,.(Peak_Chr,Peak_Start,Peak_End,Conc_ctrl,Conc_mut,Fold,FDR)]),
              file.path(out,"top100_calls.tsv"))
cat("Saved clustered-call statistics and resampling evidence in",out,"\n")
