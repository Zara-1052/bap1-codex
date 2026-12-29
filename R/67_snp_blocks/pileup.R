# 67_snp_blocks/pileup.R
# The independent read definition keeps unmarked duplicates, drops
# anomalous pairs and uses samtools overlap handling. BAQ is disabled.
# No reference FASTA is passed, so actual letters have to be counted.
pile_arguments <- c("mpileup","-B","-q","30","-Q","20","--ff",
                    "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY","-d","1000000",
                    "--no-output-ins","--no-output-ins","--no-output-del","--no-output-del","--no-output-ends")

# Regional read sets may be empty. The repeated suppression flags above
# remove indel sequences and start and end symbols. Keep a parser for
# the unsuppressed token form from the early extraction as well.
strip_insertions <- function(text) {
  while (grepl("[+-][0-9]",text)) {
    at <- regexpr("[+-][0-9]+",text)
    next_base <- at+attr(at,"match.length")
    length <- as.integer(substr(text,at+1L,next_base-1L))
    text <- paste0(substr(text,1L,at-1L),substring(text,next_base+length))
  }
  text
}
pile_numbers <- function(pile) {
  pile <- gsub("\\^.","",pile)
  indels <- grepl("[+-][0-9]",pile)
  if (any(indels)) pile[indels] <- vapply(pile[indels],strip_insertions,"")
  Biostrings::letterFrequency(Biostrings::BStringSet(toupper(pile)),letters=c("A","C","G","T"))
}

# Read bounded batches of pileup text. Chromosomes are identified by
# their original names and positions are 1-based.
pile_bases <- function(path,bed,region=NULL) {
  cmd <- paste("samtools",paste(pile_arguments,collapse=" "),"-l",shQuote(bed),
               if (length(region)) paste("-r",region) else "",shQuote(path))
  reader <- pipe(cmd,"rt")
  on.exit(if (isOpen(reader)) close(reader))
  records <- list()
  parsed <- 0L
  repeat {
    lines <- readLines(reader,n=100000L)
    if (!length(lines)) break
    x <- data.table::tstrsplit(lines,"\t",fixed=TRUE)
    positive <- which(x[[4]]!="0")
    parsed <- parsed+length(positive)
    if (!length(positive)) next
    values <- pile_numbers(x[[5]][positive])
    rows <- data.frame(chrom=x[[1]][positive],pos1=as.integer(x[[2]][positive]),values)
    records[[length(records)+1L]] <- rows[rowSums(values)>0L,]
  }
  status <- close(reader)
  on.exit(NULL)
  if (length(status) && status!=0L) stop("mpileup failed in ",path)
  counts <- if (length(records)) do.call(rbind,records) else
    data.frame(chrom=character(),pos1=integer(),A=integer(),C=integer(),G=integer(),T=integer())
  list(parsed=parsed,counts=counts)
}
# Sort the input only when the spike alignments were stored in original
# order. The location is private temporary storage, never a result path.
coordinate_path <- function(row,folder) {
  if (row$sorted) return(row$bam)
  path <- file.path(folder,paste0(row$lib,".bam"))
  args <- c("sort","-@","2","-m","1500M","-T",file.path(folder,paste0(row$lib,"_sort")),
            "-o",path,row$bam)
  stopifnot(system2("samtools",args)==0L,system2("samtools",c("index",path))==0L)
  path
}
