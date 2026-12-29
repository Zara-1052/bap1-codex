# 65_histones/01_runs/section_65a3_weighted_summits.R
# What evidence positions each P12 H2AK119ub summit, and which libraries can vote?
# Unit    One merged full-peak interval or resulting summit-centered window.
# Inputs  65a BED paths and 65a2 native unfiltered positions and heights.
# Outputs 65_histones/01_runs/early_ub/{merged.tsv.gz,support.rds,centers.tsv.gz,
#         summit_windows.tsv.gz,full_filter.tsv.gz}.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65a3_weighted_summits.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
folder <- "65_histones/01_runs/early_ub"
samples <- read.delim(file.path(folder,"samples.tsv"))
ids <- samples$SampleID
source_counts <- Sys.getenv("HISTONE_SUMMITS","unfiltered")
stopifnot(source_counts %in% c("unfiltered","extended"))
measurements <- file.path(folder,source_counts,paste0(ids,".rds"))
out <- if (source_counts=="unfiltered") folder else file.path(folder,"direct")
dir.create(out,showWarnings=FALSE)
window <- 200L
dictionary <- readRDS(file.path(folder,"initial.rds"))$chrmap
data.table::setDTthreads(1L)

# 1. Order all SEACR BED records except mitochondrial peaks. Form
# the union of strictly overlapping intervals. Successive BEDs
# touching at exactly one boundary are separate in this package.
merge_regions <- function(x) {
  d <- data.table::as.data.table(x)
  # Sort by the actual BAM chromosome dictionary used in the
  # object. A lexical byte sort places chr1_random after chr19.
  d[,chromosome:=match(chr,dictionary)]
  stopifnot(!anyNA(d$chromosome))
  data.table::setorder(d,chromosome,start,end)
  # A recentered interval on a short contig can start below
  # zero. Always begin a fresh run at a chromosome boundary.
  d[,last:=data.table::shift(cummax(end)),by=chr]
  d[,block:=cumsum(is.na(last) | start>=last)]
  regions <- d[,.(chr=chr[1L],start=min(start),end=max(end)),by=block]
  list(input=as.data.frame(d),merged=as.data.frame(regions))
}
bed <- setNames(lapply(samples$Peaks,read_bed),ids)
original <- data.table::rbindlist(bed,idcol="sample")
print(table(original$sample,mitochondrial=original$chr=="chrM"))
grouped <- merge_regions(original[chr!="chrM"])
all <- grouped$merged
support <- unclass(table(grouped$input$block,factor(grouped$input$sample,levels=ids)))>0L
all$libraries <- rowSums(support)
all$eligible <- all$libraries>=2L
print(table(all$libraries))
write_precise(all,file.path(out,"merged.tsv.gz"))
peaks <- all[all$eligible,]
called <- support[all$eligible,,drop=FALSE]

# 2. On the 125 bp extension pass, RPKM uses end minus start
# bases. Filter on the maximum library value. This test precedes
# the package blacklist but must not restrict the summit voters.
observed <- lapply(measurements,readRDS)
if (source_counts=="extended") {
  observed <- lapply(observed,function(d) {
    record <- as.list(d$measurement)
    record$libsize <- unname(d$qc["q15"])
    list(sample=ids[match(d$library,samples$library)],intervals=d$regions,reads=record)
  })
}
stopifnot(identical(vapply(observed,"[[","","sample"),ids))
k <- bed_key(peaks)
for (i in seq_along(ids)) {
  if (!identical(bed_key(observed[[i]]$intervals),k)) stop("Coverage order mismatch for ",ids[i])
}
measure <- function(field) {
  values <- do.call(cbind,lapply(observed,function(d) d$reads[[field]]))
  colnames(values) <- ids
  values
}
counts <- measure("counts")
summits <- measure("summits")
heights <- measure("heights")
totals <- as.numeric(measure("libsize"))
rpkm <- sweep(counts/((peaks$end-peaks$start)/1000),2L,totals/1e6,"/")
peak_maximum <- apply(rpkm,1L,max)
write_precise(data.frame(peaks,max_rpkm=peak_maximum,pass=peak_maximum>=1),
              file.path(out,"full_filter.tsv.gz"))
print(table(peak_maximum>=1))

# 3. A library supports a peak if it supplied at least one
# overlapping input BED. A supported summit has weight at least
# one, even if that library had no qualifying read inside.
# Use doubles for position × height even though both are integers.
weights <- pmax(heights,1.0)
weights <- weights*called
stopifnot(all(rowSums(weights)>0))
print(data.frame(id=ids,called=called[1,],summit=summits[1,],weight=weights[1,]))
center <- vapply(seq_len(nrow(peaks)),function(i) round(weighted.mean(summits[i,],weights[i,])),0)
stopifnot(!anyNA(center))
centers <- data.frame(block=peaks$block,chr=peaks$chr,center,
  start=center-window,end=center+window,n_voters=rowSums(called))
saveRDS(list(input=bed,support=support,called=called,counts=counts,rpkm=rpkm,
      summits=summits,heights=heights,weights=weights,totals=totals),
      file.path(out,"support.rds"))

# 4. The second pass treats the coordinates as one-based closed.
# A 200 bp radius therefore gives 401 bp before overlapping
# centered windows merge. Retain the original-to-final links.
links <- merge_regions(transform(centers,original=block))
recentered <- links$merged
centers$region <- links$input$block[match(centers$block,links$input$original)]
stopifnot(!anyNA(centers$region))
recentered$width <- recentered$end-recentered$start+1L
recentered$full_regions <- tabulate(centers$region,nbins=nrow(recentered))
print(table(recentered$full_regions))
write_precise(centers,file.path(out,"centers.tsv.gz"))
write_precise(recentered,file.path(out,"summit_windows.tsv.gz"))
cat("Saved the center and support of",nrow(recentered),"candidate windows in",out,"\n")
