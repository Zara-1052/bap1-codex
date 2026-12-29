# 23_peak_coordinates/section_23co07_peak_counts.R
# Which midpoint counts change when the full-width peak regains its first base?
# Unit    one autosomal peak and one adult library, with and without the readable mask
# Inputs  24na–nc panels, counts and masks under both start conventions
# Outputs changed library × peak cells, all peak identities with count totals, revised mask support
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co07_peak_counts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "24_normalization"
original <- file.path(study,"tables")
revised <- file.path(out,study)
old <- readRDS(file.path(original,"peaks.rds"))
new <- readRDS(file.path(revised,"peaks.rds"))
marks <- c("H2AK119ub","H3K27ac","H3K27me3")
assays <- paste0("adult_",marks)
depth <- c("","_ds1p45M_s1","_ds1p45M_s2","_ds1p45M_s3")

# 23co07.1  Map every peak by its original test and label ----
# The same physical peak has a new left edge. Use the workbook start as
# its permanent identifier. The other end and significance class stay
# fixed. Keep the row number for tracing positions in the count matrix.
peak_id <- function(panel) {
  a <- old[[panel]]
  b <- new[[panel]]
  stopifnot(nrow(a)==nrow(b),!anyDuplicated(a,by=c("chrom","start","end")),
            all(a$chrom==b$chrom & a$end==b$end & a$start-1L==b$start & a$label==b$label))
  a[,.(peak=.I,chrom,workbook_start=start,bed_start=b$start,end,label)]
}
print(head(peak_id(assays[1L])))

# 23co07.2  Does the first base contain any retained midpoints? ----
# These peak counts use an individual base, in contrast to the class
# overlay that first rounds outward to 50 bp. A single new base can
# receive several distinct templates with the same midpoint.
compare_counts <- function(panel,suffix="") {
  input <- file.path("matrices",paste0(panel,suffix,".rds"))
  a <- readRDS(file.path(original,input))
  b <- readRDS(file.path(revised,input))
  sites <- peak_id(panel)
  stopifnot(identical(a$libraries,b$libraries),identical(colnames(a$peaks),colnames(b$peaks)),
            nrow(sites)==nrow(a$peaks),nrow(sites)==nrow(b$peaks))
  delta <- b$peaks-a$peaks
  readable <- b$readable_peaks-a$readable_peaks
  if (any(delta<0L | readable<0L | readable>delta)) {
    print(sites[which(rowSums(delta<0L | readable<0L | readable>delta)>0)[1L]])
    stop("An extension cannot remove a midpoint")
  }
  changed <- which(delta>0L,arr.ind=TRUE)
  cells <- cbind(sites[changed[,1L]],name=colnames(delta)[changed[,2L]],
        as_read=a$peaks[changed],workbook=b$peaks[changed],
        added=delta[changed],added_readable=readable[changed])
  sites[,libraries:=rowSums(delta>0L)]
  sites[,added:=rowSums(delta)]
  sites[,added_readable:=rowSums(readable)]
  list(cells=cells,peaks=sites)
}
first <- compare_counts(assays[1L])
print(head(first$cells[order(-added)]))
data <- setNames(list(first),assays[1L])
for (panel in assays[-1L]) data[[panel]] <- compare_counts(panel)
# Three independent fragment draws apply only to H2AK119ub. Each draw
# uses identical fragment indices before and after restoring starts.
for (suffix in depth[-1L]) data[[paste0(assays[1L],suffix)]] <- compare_counts(assays[1L],suffix)
cells <- rbindlist(lapply(data,"[[","cells"),idcol="panel")
peaks <- rbindlist(lapply(data,"[[","peaks"),idcol="panel")
print(peaks[,.(n=.N,changed=sum(added>0),extra=sum(added),readable=sum(added_readable)),by=panel])
write_precise(cells,file.path(summary_dir,"normalization_changed_counts.tsv.gz"))
write_precise(peaks,file.path(summary_dir,"normalization_peak_support.tsv.gz"))

# 23co07.3  Which windows remain in the background reference? ----
# M6b excludes 50 bp bins within 10 kb of a tested adult H2AK119ub
# call. M4b requires an entire 10 kb window without a tested call or
# control core peak. Equal totals alone would miss exchanged windows.
masks <- list()
for (j in 1:19) {
  chr <- paste0("chr",j)
  file <- file.path("masks",paste0("adult_",chr,".rds"))
  a <- readRDS(file.path(original,file))
  b <- readRDS(file.path(revised,file))
  difference <- function(x,y,width,rule) {
    changed <- which(x!=y)
    if (!length(changed)) return(NULL)
    data.table(chrom=chr,start=(changed-1L)*width,end=changed*width,
               rule,as_read=as.integer(x[changed]),workbook=as.integer(y[changed]))
  }
  masks[[chr]] <- rbindlist(list(
    difference(a$overlay,b$overlay,50L,"overlay"),
    difference(a$far_nodb,b$far_nodb,50L,"M6b"),
    difference(a$bins10$peakfree,b$bins10$peakfree,10000L,"M4b")))
}
boundaries <- rbindlist(masks,fill=TRUE)
print(boundaries[rule!="overlay"])
write_precise(boundaries,file.path(summary_dir,"normalization_boundary_bins.tsv"))
cat("Saved added midpoint counts and shifted masks in",summary_dir,"\n")
