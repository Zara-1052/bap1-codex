# 25_ring1b/section_25aa_matrix_sources.R
# Which pair supplies the RING1B signal in the laboratory heatmap matrices?
# Unit    One BED window, one genotype and one 10 bp bin.
# Inputs  Challana RING1B matrices, BED files, bigWig links and the 25w1 roster.
# Outputs 25_ring1b/tables/heatmaps/ all input pairs, bins, profiles and ratios.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25aa_matrix_sources.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
base <- "/data2/rs_256/genomewide_plots/Challana"
out <- "25_ring1b/tables/heatmaps"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
libraries <- fread("25_ring1b/tables/libraries.tsv")
matrices <- sort(Sys.glob(file.path(base,"outputs/Ring1B_*","matrix_*.gz")))
tags <- basename(dirname(matrices))
names(matrices) <- tags
beds <- setNames(file.path(dirname(matrices),paste0(tags,".bed")),tags)
labels <- c("Ring1B_ctrl","Ring1B_mut")
links <- file.path(base,"Ring1B",paste0(labels,".bw"))
bw <- reticulate::import("pyBigWig",convert=FALSE)
stopifnot(length(matrices)==4L,!anyDuplicated(tags),all(file.exists(beds)))

# 25aa.1  Recover the physical files behind the generic names ----
# Each matrix names only a control and a mutant. Resolve the live
# symlink and require the underlying BAM basename to identify a
# unique library in the eight-sample panel. This checks the available
# files. The submitted artwork has no direct source receipt.
targets <- Sys.readlink(links)
identified <- match(sub("_norm_rnorm.bw$","",basename(targets)),basename(libraries$bamReads))
sources <- cbind(data.table(label=labels,link=links,target=targets),
                 libraries[identified,.(id,cond,pair,prep,index)])
print(sources[,!"link"])
stopifnot(!anyNA(identified),all(file.exists(targets)),all(sources$pair=="p4"),
          identical(sources$cond,c("ctrl","mut")))
write_precise(sources,file.path(out,"sources.tsv"))

# 25aa.2  Read original deepTools bins and confirm the principal labels ----
# BED order differs from matrix order. Use both coordinates and a
# within-coordinate occurrence index to avoid a many-to-many join.
matrix_data <- function(tag) {
  file <- matrices[[tag]]
  h <- gzfile(file,"rt")
  header <- jsonlite::fromJSON(sub("^@","",readLines(h,n=1)))
  close(h)
  b <- header$sample_boundaries
  stopifnot(identical(header$sample_labels,labels),all(b==c(0L,400L,800L)),
            all(header[["bin size"]]==10L),all(header[["ref point"]]=="center"),
            isTRUE(header[["missing data as zero"]]))
  tab <- fread(file,skip=1L,header=FALSE,na.strings=c("nan","NA","."))
  intervals <- tab[,.(chrom=V1,start=V2,end=V3)]
  bed <- fread(beds[[tag]],skip=1L,select=1:3,header=FALSE,col.names=c("chrom","start","end"))
  key <- c("chrom","start","end","occurrence")
  intervals[,occurrence:=seq_len(.N),by=.(chrom,start,end)]
  bed[,occurrence:=seq_len(.N),by=.(chrom,start,end)]
  intervals[,source_row:=.I]
  bed[,bed_row:=.I]
  index <- merge(intervals,bed,by=key,all=TRUE)
  setorder(index,source_row)
  if (anyNA(index)) {
    print(head(index[is.na(source_row) | is.na(bed_row)]))
    stop("The displayed matrix and BED do not contain the same set")
  }
  bins <- lapply(seq_along(labels),function(i)
    as.matrix(tab[,6L+seq.int(b[i]+1L,b[i+1L]),with=FALSE]))
  names(bins) <- labels
  list(header=header,index=index,values=bins)
}
example <- matrix_data(tags[1L])
print(example$header[c("sample_labels","sample_boundaries","upstream","downstream","body")])
print(head(example$index))

# 25aa.3  Read the underlying coverage at base resolution ----
# Both files use the centre of [start,end) with a 2 kb extension on
# each side. Sum 10 adjacent bases including zeros in coverage gaps.
# Read directly in BED order before reordering to the matrix.
direct_bins <- function(index,path) {
  track <- bw$open(path)
  on.exit(track$close())
  original <- index[order(bed_row)]
  centres <- (original$start+original$end)%/%2L
  if (any(centres<2000L)) stop("Left chromosome edge in the heatmap")
  values <- vapply(seq_len(nrow(original)),function(i) {
    signal <- reticulate::py_to_r(track$values(original$chrom[i],centres[i]-2000L,
                                   centres[i]+2000L,numpy=TRUE))
    signal[is.na(signal)] <- 0
    colMeans(matrix(as.numeric(signal),nrow=10L))
  },numeric(400L))
  t(values[,index$bed_row,drop=FALSE])
}

# 25aa.4  Compare ratios of pooled means and preserve every plotted point ----
# The central third is the original zero-based slice [133,266),
# hence columns 134 to 266. Average before taking a log ratio so
# individual zeros do not force a pseudocount.
report <- function(tag,x) {
  control <- x[[labels[1L]]]
  mutant <- x[[labels[2L]]]
  n <- ncol(control)
  middle <- seq.int(n%/%3L+1L,(2L*n)%/%3L)
  mc <- mean(control,na.rm=TRUE)
  mm <- mean(mutant,na.rm=TRUE)
  data.table(matrix=tag,regions=nrow(control),bins_per_sample=n,
    mean_ctrl=mc,mean_mut=mm,log2_mut_over_ctrl_all_bins=log2(mm/mc),
    log2_mut_over_ctrl_central_third=log2(mean(mutant[,middle],na.rm=TRUE)/
                                                 mean(control[,middle],na.rm=TRUE)))
}
matrix_results <- direct_results <- profile <- list()
for (tag in tags) {
  x <- if (tag==tags[1L]) example else matrix_data(tag)
  x$direct <- setNames(lapply(links,function(path)direct_bins(x$index,path)),labels)
  matrix_results[[tag]] <- report(tag,x$values)
  for (field in c("upstream","downstream","body")) {
    encoded <- paste0("[",paste(x$header[[field]],collapse=", "),"]")
    matrix_results[[tag]][,(field):=encoded]
  }
  direct_results[[tag]] <- report(tag,x$direct)
  profile[[tag]] <- rbindlist(lapply(labels,function(label)
    data.table(matrix=tag,sample=label,start_bp=seq(-2000L,1990L,by=10L),
       matrix_mean=colMeans(x$values[[label]],na.rm=TRUE),direct_mean=colMeans(x$direct[[label]]))))
  saveRDS(x,file.path(out,paste0(tag,".rds")))
  print(matrix_results[[tag]])
}
write_precise(rbindlist(matrix_results),file.path(out,"matrix_ratios.tsv"))
write_precise(rbindlist(direct_results),file.path(out,"direct_ratios.tsv"))
write_precise(rbindlist(profile),file.path(out,"profiles.tsv"))
cat("Saved both sources and all binned data in",out,"\n")
