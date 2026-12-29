# 46_ring_dna/section_46g_li_counts.R
# Which cortical CpGs retain measured count support in published P0 and P39 data?
# Unit: mm10 autosomal dyad and one published Li library.
# Inputs: 46e sample list, 01b mm10 positions and original allC if present.
# Otherwise use work/retained/ring_dna/li/GSM*.npz plus provenance receipts.
# Outputs: 46_ring_dna/li/<GSM>/chr*.rds, tables/li_counts{,_chromosome}.tsv.
# Working directory: research/R
# Rscript 46_ring_dna/section_46g_li_counts.R

source("shared/measurements.R")
source("shared/precision.R")
source("46_ring_dna/li_calls.R")
tables <- "46_ring_dna/tables"
folder <- "46_ring_dna/li"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
raw <- Sys.getenv("BAP1_LI_ALLC",file.path(work,"scratch/ring_dna/li"))
retained <- file.path(work,"retained/ring_dna/li")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
auto <- paste0("chr",1:19)
libraries <- read.delim(file.path(tables,"li_methylc_sources.tsv"),na.strings="NA")
published <- subset(libraries,published)
positions <- setNames(lapply(auto,function(chr) read_sites(chr)$pos),auto)
dir.create(folder,recursive=TRUE,showWarnings=FALSE)

# 1. The four superseded samples lack the manuscript designation. The
# first four published columns are P39 and represent two mice per library.
print(libraries[c("gsm","title","pooled","published")])
stopifnot(identical(published$gsm,paste0("GSM",c(6346236:6346239,5050891:5050898))),
          all(grepl("Control",published$title)==rep(c(TRUE,FALSE,TRUE,FALSE),c(2,2,6,2))))

# 2. The archive retained summed counts after checking reference cytosines.
# In this branch the strand choice cannot be reconstructed. A fresh allC
# file would instead invoke the raw reader, with the conversion in li_calls.R.
check_library <- function(i) {
  sample <- published[i, ]
  gsm <- sample$gsm
  source <- file.path(raw,sample$file)
  directory <- file.path(folder,gsm)
  dir.create(directory,showWarnings=FALSE)
  if (file.exists(source)) {
    input <- raw_li_counts(source,positions)
    counts <- input$counts
    data.table::fwrite(input$diagnostics,file.path(directory,"strands.tsv"),sep="\t")
    used <- "allC"
    sha <- digest::digest(file=source,algo="sha256")
  } else {
    path <- file.path(retained,paste0(gsm,".npz"))
    receipt <- jsonlite::read_json(file.path(retained,paste0(gsm,".json")))
    sha <- digest::digest(file=path,algo="sha256")
    stopifnot(receipt$gsm==gsm,receipt$sample==sample$title,receipt$allc==sample$url,sha==receipt$sha256)
    counts <- read_npz(path,auto)
    used <- "summed dyad counts"
  }
  by_chr <- list()
  for (chr in auto) {
    v <- counts[[chr]]
    stopifnot(nrow(v)==length(positions[[chr]]),ncol(v)==2L,min(v)>=0,
              all(v[,1]<=v[,2]),all(v==round(v)),mean(v[,2]>0)>=.75)
    if (max(v)<=.Machine$integer.max) storage.mode(v) <- "integer"
    colnames(v) <- c("modified","coverage")
    saveRDS(v,file.path(directory,paste0(chr,".rds")))
    by_chr[[chr]] <- data.frame(gsm,chrom=chr,max_coverage=max(v),reference=nrow(v),
                     covered=sum(v[,2]>0),m=sum(v[,1]),den=sum(v[,2]))
  }
  support <- do.call(rbind,by_chr)
  m <- sum(support$m)
  n <- sum(support$den)
  cat(gsm,used,n,"cytosine calls, resistant fraction",m/n,"\n")
  list(summary=data.frame(gsm,coverage=n,modified=m,rate=m/n,sample=sample$title,
                           allc=sample$url,used,sha256_input=sha),support=support)
}
results <- parallel::mclapply(seq_len(nrow(published)),check_library,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(published$gsm[bad[1]]," ",results[[bad[1]]])
write_precise(dplyr::bind_rows(lapply(results,"[[","summary")),file.path(tables,"li_counts.tsv"))
write_precise(dplyr::bind_rows(lapply(results,"[[","support")),file.path(tables,"li_counts_chromosome.tsv"))
cat("Saved cortical counts and coverage in",folder,"and",tables,"\n")
