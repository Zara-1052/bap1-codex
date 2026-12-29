# 24_offsets/section_24zb_early_bins.R
# Which 50 bp bins enter a possible new normalization after changing a label?
# Unit is a 50 bp bin in a single early H2A.Zac or H2A.Zub library.
# Inputs are 02b plotted signals, original 24p immediate inputs, the 24q
# masks and the 24za identity alternatives. Outputs are compact per-chromosome
# height counts and membership diagnostics in tables/identity/bins.
# Working directory is research/R
# Rscript 24_offsets/section_24zb_early_bins.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("24_offsets/height_distributions.R")
root <- "24_offsets/tables"
out <- file.path(root,"identity/bins")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
assignment <- fread(file.path(root,"identity/assignments.tsv"),na.strings="NA")
samples <- fread(file.path(root,"sets.tsv"),colClasses="character")[match(assignment$track,track)]
versions <- c("recorded","exchange","exclude")
marks <- c("zac","zub")
chromosomes <- c(mouse_autosomes,"chrX")
requested <- Sys.getenv("BAP1_CHROMATIN_CHROMOSOMES")
if (nzchar(requested)) chromosomes <- strsplit(requested,",",fixed=TRUE)[[1L]]
stopifnot(identical(samples$track,assignment$track),all(samples$mark==assignment$recorded),
          all(file.exists(samples$base_path)))

# 24zb.1  Retain the frequency of every distinct input height ----
# The scale factor operates on the score of a native run. Multiple
# input heights can round to the same plotted value. Check whether
# every occurrence of the same input has the same plotted height.
paired_heights <- function(x,y,mask,autosome) {
  values <- unique(x)
  n <- length(values)
  index <- match(x,values)
  shown <- y[match(values,x)]
  conflict <- which(shown[index]!=y)
  if (length(conflict)) {
    print(head(data.table(bin=conflict-1L,input=x[conflict],first=shown[index[conflict]],other=y[conflict])))
    stop("One input height has several plotted values")
  }
  stopifnot(min(x)>=0,min(y)>=0)
  eligible <- !mask$inclusive
  readable <- as.integer(mask$non_n)>=25L
  # Group base counts without giving equal weight to partial bins.
  weighted <- rowsum(as.numeric(as.integer(mask$non_n)),index,reorder=FALSE)
  non_n <- numeric(n)
  non_n[as.integer(rownames(weighted))] <- weighted[,1L]
  data.table(input=values,plotted=shown,all_bins=tabulate(index,n),
      unmasked=tabulate(index[eligible],n),readable=tabulate(index[readable],n),
      manual_removed=tabulate(index[readable & eligible],n),non_n=non_n,autosome=autosome)
}

# 24zb.2  Compare the nonzero populations before calculating p99 ----
# Every unmasked positive bin from a track must enter its own group.
# Only the number of retained zeros changes with the other libraries.
# Count those shared populations separately for inputs and plotted files.
for (chr in chromosomes) {
  mask <- readRDS(file.path(root,"mask",paste0(chr,".rds")))
  positive <- displayed <- list()
  for (mode in versions) for (assay in marks) {
    key <- paste(mode,assay,sep="_")
    positive[[key]] <- displayed[[key]] <- logical(mask$n)
  }
  frequency_counts <- list()
  for (i in seq_len(nrow(samples))) {
    track <- samples$track[i]
    x <- expand_signal(read_signal_runs(samples$base_path[i],chr,mask$length),mask$n)
    y <- if (chr=="chrX") expand_signal(read_signal_runs(samples$path[i],chr,mask$length),mask$n) else
         as.numeric(read_track(chr,track,bins))
    stopifnot(length(x)==mask$n,length(y)==mask$n)
    frequency_counts[[track]] <- paired_heights(x,y,mask,chr!="chrX")
    for (mode in versions) {
      group <- assignment[[mode]][i]
      if (is.na(group)) next
      key <- paste(mode,group,sep="_")
      positive[[key]] <- positive[[key]] | x>0
      displayed[[key]] <- displayed[[key]] | y>0
    }
  }
  support <- rbindlist(lapply(versions,function(mode) {
    rbindlist(lapply(marks,function(assay) {
      key <- paste(mode,assay,sep="_")
      original <- paste("recorded",assay,sep="_")
      keep <- positive[[key]] & !mask$inclusive
      before <- positive[[original]] & !mask$inclusive
      plotted <- displayed[[key]] & !mask$inclusive
      data.table(chrom=chr,version=mode,mark=assay,base_bins=sum(keep),plotted_bins=sum(plotted),
                 added=sum(keep & !before),removed=sum(before & !keep),different=sum(keep!=plotted))
    }))
  }))
  summary <- rbindlist(frequency_counts,idcol="track")
  saveRDS(list(support=support,heights=summary),file.path(out,paste0(chr,".rds")))
  cat(chr,nrow(summary),"distinct input heights,",sum(summary$all_bins),"positions measured\n")
  print(support)
}

