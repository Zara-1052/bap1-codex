# 63_chromatin_identity/track_counts.R
# Decode intervals once per query. The numerical integration is done on
# the original runs in R. No zoom-level approximation is used.
read_runs <- function(reader,chrom,start,end) {
  values <- reader$intervals(chrom,as.integer(start),as.integer(end))
  if (is.null(values) || inherits(values,"python.builtin.NoneType")) return(matrix(numeric(),0,3L))
  np <- reticulate::import("numpy",convert=FALSE)
  reticulate::py_to_r(np$asarray(values,dtype="float64"))
}
track_unit <- function(reader) {
  v <- read_runs(reader,"chr14",30000000L,33000000L)[,3]
  positive <- v[v>0]
  scale <- min(positive)
  multiples <- positive/scale
  error <- max(abs(multiples-round(multiples))/pmax(multiples,1))
  c(unit=scale,unit_dev=error)
}
track_integral <- function(reader,chrom,start,end,unit) {
  runs <- read_runs(reader,chrom,start,end)
  if (!nrow(runs)) return(0)
  width <- pmin(runs[,2],end)-pmax(runs[,1],start)
  stopifnot(min(width)>0)
  bin_overlap <- runs[,3]*width/50
  # The source summed binary64 terms one by one from left to right.
  np <- reticulate::import("numpy",convert=FALSE)
  cumulative <- array_from_file(np$add$accumulate(array(bin_overlap)))
  tail(cumulative,1)/unit
}

# Whole-chromosome BigWig sums multiply each run by its width in
# binary32 before accumulating in binary64. Reproduce this distinction
# and retain the double-precision alternative for an independent check.
chromosome_integral <- function(reader,chrom,unit) {
  size <- reticulate::py_to_r(reader$chroms(chrom))
  if (is.null(size)) return(c(stored=NA_real_,double=NA_real_))
  runs <- read_runs(reader,chrom,0L,size)
  stopifnot(all(runs[,1]>=0),all(runs[,2]<=size))
  area <- runs[,3]*(runs[,2]-runs[,1])
  single <- readBin(writeBin(area,raw(),size=4L),numeric(),n=length(area),size=4L)
  c(stored=sum(single)/50/unit,double=sum(area)/50/unit)
}
count_track <- function(row) {
  reader <- reticulate::import("pyBigWig",convert=FALSE)$open(row$path)
  on.exit(reader$close())
  unit <- track_unit(reader)
  if (!is.finite(unit[1]) || unit[2]>1e-5) stop(row$library," failed unit check at ",unit[2])
  totals <- vapply(seq_len(nrow(locus_windows)),function(i) {
    region <- locus_windows[i,]
    track_integral(reader,region$chrom,region$start,region$end,unname(unit[1]))
  },0)
  coverage <- locus_sums(totals)
  names(coverage) <- paste0("bw_",names(coverage))
  sex <- vapply(c("chr19","chrX","chrY"),function(chr)
    chromosome_integral(reader,chr,unname(unit[1])),numeric(2))
  normalized <- sex[,c("chrX","chrY")]/sex[,"chr19"]
  cat(row$library,"core",round(coverage["bw_core"],2),"flank B",
      round(coverage["bw_Ldist"]+coverage["bw_R"],2),"\n")
  list(count=data.frame(row[c("library","role","path")],t(unit),t(coverage),
      bw_chrX_over_chr19=normalized["stored","chrX"],bw_chrY_over_chr19=normalized["stored","chrY"],
      row.names=NULL),
    areas=data.frame(library=row$library,chrom=colnames(sex),as.data.frame(t(sex)),row.names=NULL))
}
