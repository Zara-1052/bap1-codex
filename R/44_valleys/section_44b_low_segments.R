# 44_valleys/section_44b_low_segments.R
# Which control regions contain sustained low modification?
# Unit: a disjoint run of CpGs in one control half and one threshold.
# Inputs: 44a pooled counts and zero-based autosomal reference sites.
# Outputs: 44_valleys/segments/*.tsv.gz and tables/segments_{check,all}.tsv.
# Working directory: research/R
# Rscript 44_valleys/section_44b_low_segments.R

source("shared/intervals.R")
source("44_valleys/segmentation.R")
tables <- "44_valleys/tables"
directory <- "44_valleys/segments"
dir.create(directory, recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
groups <- c("P12_1","P12_2","adult_1","adult_2")
thresholds <- c(.30,.50)
autosomes <- paste0("chr",1:19)
data.table::setDTthreads(1L)

# 1. The initial check used chromosome 19. Read-weighted M/N can exceed
# the cutoff used for the running mean. Inspect both estimates.
small <- read_discovery("chr19")
example <- low_segments(small,"chr19","P12_1",.30)
print(head(example))
cat(sum(example$pmeth>.30),"regions with pooled fraction above .30\n")

# 2. Use fixed thresholds across both stages. The large-valley count
# additionally restricts width, overall modification and reference CGs.
segment_autosome <- function(chr) {
  input <- read_discovery(chr)
  rows <- list()
  for (group in groups) for (cut in thresholds) {
    result <- low_segments(input,chr,group,cut)
    file <- sprintf("%s_%s_%d.tsv.gz",chr,group,round(100*cut))
    data.table::fwrite(result,file.path(directory,file),sep="\t",nThread=1L)
    valley <- with(result,type=="UMR" & end-start>=5000 & pmeth<=.15)
    rows[[file]] <- data.frame(chrom=chr,source=group,cut,file,n=nrow(result),umrs=sum(result$type=="UMR"),
       nmethyl=sum(result$N),valleys=sum(valley),md5=unname(tools::md5sum(file.path(directory,file))))
    cat(file,nrow(result),"low regions,",sum(valley),"large valleys\n")
  }
  do.call(rbind,rows)
}
segments <- parallel::mclapply(autosomes,segment_autosome,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(segments,is.data.frame,TRUE))
if (length(failed)) stop(autosomes[failed[1]]," ",segments[[failed[1]]])
manifest <- do.call(rbind,segments)
print(aggregate(cbind(n,umrs,valleys)~source+cut,manifest,sum))
data.table::fwrite(manifest,file.path(tables,"segments_all.tsv"),sep="\t")
data.table::fwrite(subset(manifest,chrom=="chr19"),file.path(tables,"segments_check.tsv"),sep="\t")
cat("Segment coordinates in",directory,"\n")
