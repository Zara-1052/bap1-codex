# 69_age_transfer/section_69at05_forward_reference.R
# Do strand, mate, position, observed base and quality agree on the forward genome?
# Unit    A paired placement sampled across eight possible event classes per lane.
# Inputs  69gd03 candidate placements, 69at01 run list, genomic probes and indexed mm10.
# Outputs 69_age_transfer/tables/{probes,chosen_probes}.tsv.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at05_forward_reference.R

suppressPackageStartupMessages(library(Rsamtools))
source("shared/precision.R")
source("69_strand_index/paired_placements.R")
source("69_granule_dna/read_blocks.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
fasta <- file.path(work,"reference_data/mm10.fa")
index_file <- read.delim(paste0(fasta,".fai"),header=FALSE)
size <- setNames(index_file$V2,index_file$V1)
blocks <- file.path(work,"retained/granule_dna/blocks")
out <- "69_age_transfer/tables"
lanes <- read.delim(file.path(out,"age_lanes.tsv"))
probes <- "69_granule_dna/probes"
classes <- expand.grid(retained=0:1,mate=0:1,strand=0:1)
max_cases <- 16L

# 1. Reject a spot with more than one chromosome, strand or fragment
# geometry. Recreate all eight deterministic samples in event order.
# Evenly spaced zero-based indices use the floor, including both ends.
selection <- reports <- list()
for (run in sort(lanes$run)) {
  folder <- file.path(blocks,run,"1")
  receipt <- jsonlite::read_json(file.path(folder,"receipt.json"))
  for (name in c("probe.tab","crosscheck.tsv")) {
    stopifnot(block_digest(file.path(folder,name))==receipt$parts[[name]])
  }
  reads <- decode_spots(readLines(file.path(folder,"probe.tab")),151L,1L)
  x <- readRDS(file.path(probes,paste0(run,".rds")))$calls
  x$source_row <- seq_len(nrow(x))-1L
  assignments <- unique(x[c("spot","chr","reverse","left","length")])
  exclude <- assignments$spot[duplicated(assignments$spot)]
  usable <- x[!x$spot %in% exclude,]
  for (j in seq_len(nrow(classes))) {
    key <- classes[j,]
    subset <- usable[usable$reverse==key$strand & usable$mate==key$mate & usable$retained==key$retained,]
    n <- nrow(subset)
    m <- min(n,max_cases)
    stopifnot(m>=2L)
    i <- floor((seq_len(m)-1L)*((n-1L)/(m-1L)))+1L
    i[m] <- n
    chosen <- subset[i,]
    reports[[length(reports)+1L]] <- data.frame(run,strand=key$strand,mate=key$mate+1L,
                                                retained=key$retained,checked=m)

    # 2. Keep the reference in forward coordinates. A reverse event
    # lies at the physical G of the forward CG. A disagreement between
    # mate and strand flips the cycle counted from the fragment start.
    contig <- paste0("chr",chosen$chr)
    physical <- chosen$pos+chosen$reverse
    start <- ifelse(chosen$reverse==0L,chosen$left,size[contig]-chosen$left-chosen$length)
    forward_cycle <- physical-start
    cycle <- ifelse(chosen$mate==chosen$reverse,forward_cycle,chosen$length-1L-forward_cycle)
    raw <- if (key$mate==0L) reads$a[chosen$spot] else reads$b[chosen$spot]
    phred <- if (key$mate==0L) reads$qa[chosen$spot] else reads$qb[chosen$spot]
    bases <- substring(raw,cycle+1L,cycle+1L)
    quality <- utf8ToInt(paste0(substring(phred,cycle+1L,cycle+1L),collapse=""))-33L
    expected <- (if (key$mate==0L) c("T","C") else c("A","G"))[chosen$retained+1L]
    if (!all(cycle==chosen$cycle & bases==expected & quality==chosen$quality)) {
      print(chosen)
      stop("Forward-coordinate check failed in ",run)
    }
    selection[[length(selection)+1L]] <- data.frame(run,chosen,physical,start,bases,row.names=NULL)
  }
}

# 3. Fetch both reference bases explicitly. Ranges start at one in
# the FASTA query, whereas pos denotes zero-based forward C.
trace <- do.call(rbind,selection)
ranges <- GRanges(paste0("chr",trace$chr),IRanges(start=trace$pos+1L,width=2L))
trace$reference <- as.character(scanFa(fasta,param=ranges))
stopifnot(all(trace$reference=="CG"),!anyDuplicated(trace[c("run","source_row")]))
print(head(trace))
write_precise(do.call(rbind,reports),file.path(out,"probes.tsv"))
write_precise(trace,file.path(out,"chosen_probes.tsv"))
cat("Saved",nrow(trace),"forward-reference checks in",out,"\n")
