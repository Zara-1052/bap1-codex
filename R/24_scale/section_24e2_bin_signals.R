# 24_scale/section_24e2_bin_signals.R
# Where are the bins that set the lab scale, and which regions inherit it?
# Unit: a 50 bp bin, its control class, and each region to which it belongs.
# Inputs: 02b signals, original BigWigs, 22a labels, 22d midpoint counts,
# 24c paired coverage, 24d region coordinates and 24e1 track identities.
# Outputs: tables/trace/chromosomes/*.rds, including every ordered region
# sum and the joint frequencies of signal, class and full-peak overlay.
# Working directory: research/R
# Rscript 24_scale/section_24e2_bin_signals.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("22_ubiquitin/bin_annotations.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
out <- file.path(peak_result_dir("24_scale","tables"),"trace")
coverage <- Sys.getenv("BAP1_SCALE_BINS","24_scale/tables/trace/coverage")
dest <- file.path(out,"chromosomes")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
midpoints <- "22_ubiquitin/tables/midpoints"
labels <- file.path(overlay_root,"labels")
catalog <- fread("24_scale/tables/trace/version_hashes.tsv",na.strings="NA")
libs <- catalog$lib
sizes <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
mask <- fread("/media/rs_256/normalization/master_files/manual.mask.ultimate.bed",
              header=FALSE,select=1:3,col.names=c("chrom","start","end"))
regions <- readRDS(file.path(out,"eligibility.rds"))
chromosomes <- c(mouse_autosomes,"chrX")
focus <- Sys.getenv("BAP1_GRID_CHROMOSOMES")
if (nzchar(focus)) chromosomes <- intersect(chromosomes,strsplit(focus,",",fixed=TRUE)[[1L]])
stopifnot(length(chromosomes)>0L,identical(libs,sort(libs)))
cat(nrow(mask),"manual mask intervals covering",sum(mask$end-mask$start),"BED bases\n")

# 24e2.1  Recover continuous chromosome profiles ----
# Rtracklayer converts each zero-based interval to a closed GRanges
# interval. A gap contributes zero. Preserve any final partial bin.
track_bins <- function(path,chr,size) {
  target <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size))
  d <- rtracklayer::import.bw(path,which=target)
  begin <- IRanges::start(d)-1L
  stopifnot(all(begin%%50L==0L))
  first <- begin%/%50L
  n <- (IRanges::end(d)-1L)%/%50L + 1L-first
  signal <- numeric(ceiling(size/50))
  signal[rep(first,n)+sequence(n)] <- rep(d$score,n)
  signal
}
height_matrix <- function(chr,size) {
  plotted <- vapply(seq_along(libs),function(i) {
    if (chr=="chrX") track_bins(catalog$plotted[i],chr,size) else
      read_track(chr,catalog$track[i],bins)
  },numeric(ceiling(size/50)))
  initial <- plotted
  for (i in which(catalog$input_hash!=catalog$plotted_hash))
    initial[,i] <- track_bins(catalog$input[i],chr,size)
  colnames(plotted) <- colnames(initial) <- libs
  list(rnorm=plotted,input=initial)
}

# 24e2.2  Keep the full empirical distribution, including ties at zero ----
# A given height can occur in several classes. Tabulate those combinations
# so that the exact high quantiles and their composition can be examined
# across all chromosomes without retaining a second genome-wide matrix.
height_frequency <- function(x,lab,ovl) {
  score <- unique(x)
  n <- length(score)
  code <- match(x,score)+n*(lab+9L*ovl)
  count <- tabulate(code,nbins=n*36L)
  nonempty <- which(count>0L)
  group <- (nonempty-1L)%/%n
  data.table(height=score[(nonempty-1L)%%n+1L],lab=group%%9L,ovl=group%/%9L,bins=count[nonempty])
}
integrals <- function(x,lab,ovl) {
  group_total <- function(code,n) {
    s <- rowsum(x,code)
    values <- numeric(n)
    values[as.integer(rownames(s))+1L] <- s[,1L]
    values
  }
  c(group_total(lab,9L),group_total(ovl,4L))
}
# Use every touched bin once per region, including regions overlapping each
# other. Sum in double precision from the whole-bin values for both genes
# and peaks. A fragment at a boundary can cover multiple region bins.
inside_regions <- function(x,query) {
  sums <- c(0,cumsum(as.double(x)))
  sums[pmin(query$b1,length(x))+1L]-sums[query$b0+1L]
}

# 24e2.3  Walk from one chromosome to its distinct normalizations ----
# The manual mask includes the bin at the BED end in this trace. Section
# 24a follows a separate script with a half-open mask. This mask is for
# learning the scale only. Class and region sums retain the masked bins.
for (chr in chromosomes) {
  size <- sizes[V1==chr,V2]
  n <- ceiling(size/50)
  signals <- height_matrix(chr,size)
  if (chr=="chrX") {
    label <- rep(8L,n)
    overlay <- integer(n)
  } else {
    lbl <- readRDS(file.path(labels,paste0(chr,".rds")))
    label <- lbl$lab
    overlay <- lbl$ovl
    pairs <- lapply(libs,function(lib) readRDS(file.path(coverage,paste0(lib,"_",chr,".rds"))))
    for (k in c("frag_all","frag_q30u")) {
      counts <- vapply(pairs,"[[",integer(n),k)
      colnames(counts) <- libs
      signals[[k]] <- counts
    }
    mids <- vapply(catalog$srr,function(srr)
      readRDS(file.path(midpoints,paste0(srr,"_",chr,".rds"))),integer(n))
    colnames(mids) <- libs
  }
  stopifnot(length(label)==n)
  masked <- overlap_bins(mask[chrom==chr,.(start,end=end+1L)],n)
  query <- regions[chrom==chr]
  frequencies <- class_sums <- by_region <- list()
  cat(format(Sys.time()),chr,n,"bins\n")
  for (k in names(signals)) {
    m <- signals[[k]]
    keep <- rowSums(m)>0 & !masked
    cat(k,sum(keep),"kept for setting the scale\n")
    if (chr==chromosomes[1L] && k=="rnorm")
      print(head(data.table(bin0=which(keep)-1L,ctrl1=m[keep,1],mut1=m[keep,7],
                            class=c(class_names,"chrX")[label[keep]+1L])))
    for (i in seq_along(libs)) {
      id <- paste(k,libs[i])
      hist <- height_frequency(m[keep,i],label[keep],overlay[keep])
      hist[,c("type","lib"):=list(k,libs[i])]
      frequencies[[id]] <- hist
      class_sums[[id]] <- data.table(type=k,lib=libs[i],field=1:13,
                                     total=integrals(m[,i],label,overlay))
    }
    if (nrow(query)) by_region[[k]] <- apply(m,2L,inside_regions,query=query)
  }
  if (nrow(query)) by_region$midpoint <- apply(mids,2L,inside_regions,query=query)
  # The four December plotting tracks provide a separate sensitivity.
  for (i in which(grepl("[56]$",libs))) {
    x <- track_bins(catalog$dec[i],chr,size)
    id <- paste0(libs[i],"_dec")
    class_sums[[id]] <- data.table(type="extra",lib=id,field=1:13,total=integrals(x,label,overlay))
  }

  # Paired input and output values let us test the two-decimal rounding
  # of *every* input score after the genome-wide percentile is known.
  scaled <- rbindlist(lapply(seq_along(libs),function(i) {
    x <- signals$input[,i]
    y <- signals$rnorm[,i]
    a <- unique(x)
    b <- unique(y)
    idx <- match(x,a) + length(a)*(match(y,b)-1L)
    values <- unique(idx)
    data.table(lib=libs[i],before=a[(values-1L)%%length(a)+1L],
               after=b[(values-1L)%/%length(a)+1L],bins=tabulate(match(idx,values),nbins=length(values)))
  }))
  concordance <- if (chr=="chr19") cor(signals$rnorm,signals$frag_all) else NULL
  trace <- list(chr=chr,n=n,masked=sum(masked),frequency=rbindlist(frequencies),
                totals=rbindlist(class_sums),key=query[,.(set,index)],region=by_region,
                scaled=scaled,chr19=concordance)
  saveRDS(trace,file.path(dest,paste0(chr,".rds")))
  cat(format(Sys.time()),"saved",chr,"in",dest,"\n")
  rm(signals,frequencies,trace,class_sums,by_region)
  gc()
}
