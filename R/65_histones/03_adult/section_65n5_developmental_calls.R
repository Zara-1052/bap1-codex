# 65_histones/03_adult/section_65n5_developmental_calls.R
# Can the developmental H2AK119ub BED rows be reconstructed from
# the all-fragment SEACR calls and the laboratory blacklist?
# Unit    One source peak and zero or more surviving BED pieces.
# Inputs  Three whole-fragment SEACR BEDs, 250123blacklist.bed,
#         two lab directory trees and five DiffBind sample sheets.
# Outputs 65_histones/03_adult/tables/developmental/ with inventory,
#         parent assignments, lost rows and six-column surviving pieces.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65n5_developmental_calls.R

suppressPackageStartupMessages(library(GenomicRanges))
source("shared/precision.R")
out <- "65_histones/03_adult/tables/developmental"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
lab <- "/data/rs_256/workdir"
newer <- "/data2/rs_256/workdir"
peak_dirs <- c("seacr.aug12","seacr.aug12.all.frag","seacr.aug12.dedup","seacr.aug12.all.frag.dedup")
files <- c("Ring1B_instance.csv","K119ubsamples_instance.csv","K27acsamples_instance.csv",
           "K27me3samples_instance.csv","P12_K119ubsamples_instance.csv")
samples <- c("sorted_H2AK119ub_ctrl_1_early","sorted_H2AK119ub_ctrl_1_late",
             "sorted_H2AK119ub_ctrl_4_late")
data.table::setDTthreads(1L)

# 1. Inventory the four lab branches on each volume, including folders
# containing only scripts. Keep the actual first-row field counts.
directories <- c(file.path(lab,peak_dirs),file.path(newer,peak_dirs))
catalog <- do.call(rbind,lapply(directories,function(path) {
  names <- list.files(path,all.files=TRUE,no..=TRUE)
  data.frame(path,file=names,stringent=endsWith(names,"treat.stringent.sort.bed"))
}))
print(with(catalog,table(path,stringent)))
write_precise(catalog,file.path(out,"files.tsv"))
manifest <- do.call(rbind,lapply(files,function(file) {
  x <- read.csv(file.path(newer,"DPA/samplesheets",file),fileEncoding="UTF-8-BOM")
  paths <- trimws(x$Peaks)
  fields <- vapply(paths,function(p) {
    if (!file.exists(p)) return(NA_integer_)
    length(strsplit(readLines(p,n=1L,warn=FALSE),"\t",fixed=TRUE)[[1]])
  },integer(1))
  data.frame(sheet=file,sid=x$SampleID,path=paths,sorted=startsWith(basename(paths),"sorted_"),
             fields,row.names=NULL)
}))
print(with(manifest,table(sheet,fields,useNA="ifany")))
write_precise(manifest,file.path(out,"peak_files.tsv"))

# 2. Remove only the bases covered by a blacklist interval. A split
# copies the original area, height and location to each surviving piece.
# Convert a zero-based BED [s,e) to one-based [s+1,e] for overlap.
black <- read.table(file.path(lab,"blklist_subtract/250123blacklist.bed"),
                    col.names=c("chrom","start","end"))
mask <- GRanges(black$chrom,IRanges(black$start+1L,black$end))
subtract <- function(d) {
  q <- GRanges(d$chrom,IRanges(d$start+1L,d$end))
  chrom <- union(seqlevels(q),seqlevels(mask))
  seqlevels(q) <- chrom
  local <- mask
  seqlevels(local) <- chrom
  hit <- findOverlaps(q,local,ignore.strand=TRUE)
  index <- unique(queryHits(hit))
  free <- setdiff(seq_len(nrow(d)),index)
  pieces <- split(subjectHits(hit),queryHits(hit))
  outside <- data.frame(parent=free,start=d$start[free],end=d$end[free])
  cut <- lapply(index,function(i) {
    ranges <- ranges(local[pieces[[as.character(i)]]])
    left <- gaps(reduce(ranges),start=start(q)[i],end=end(q)[i])
    data.frame(parent=rep(i,length(left)),start=start(left)-1L,end=end(left))
  })
  rows <- rbind(outside,do.call(rbind,cut))
  rows <- rows[order(rows$parent,rows$start),]
  answer <- d[rows$parent,]
  answer$start <- rows$start
  answer$end <- rows$end
  d$pieces <- tabulate(rows$parent,nbins=nrow(d))
  d$masked <- seq_len(nrow(d)) %in% index
  list(source=d,remaining=answer)
}

# 3. Preserve the exact signal strings for the six-column comparison.
# Original laboratory subtractions are reserved for verification.
summaries <- list()
for (name in samples) {
  path <- file.path(lab,"seacr.aug12.all.frag",paste0(name,"_aligned_reads_treat.stringent.sort.bed"))
  bed <- read.delim(path,header=FALSE,quote="",colClasses=c("character","integer","integer",
          "character","character","character"),col.names=c("chrom","start","end","auc","maxsig","maxreg"))
  bed$line <- seq_len(nrow(bed))-1L
  result <- subtract(bed)
  print(head(subset(result$source,masked)))
  write_precise(result$source,file.path(out,paste0(name,"_parents.tsv.gz")))
  write_precise(result$remaining,file.path(out,paste0(name,"_pieces.tsv.gz")))
  summaries[[name]] <- data.frame(name,path,n=nrow(bed),intersect=sum(result$source$masked),
      dropped=sum(result$source$pieces==0),split=sum(result$source$pieces>1L),
      retained=nrow(result$remaining))
}
summary <- do.call(rbind,summaries)
print(summary[c("name","n","intersect","dropped","split","retained")])
write_precise(summary,file.path(out,"subtraction.tsv"))
cat("Saved developmental source rows and surviving pieces in",out,"\n")
