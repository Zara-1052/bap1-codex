# 54_tissue/bismark_calls.R
# Expand the CIGAR into a zero-based reference position for each
# sequenced base. Preserve insertions as missing positions and move
# the reference cursor past deletions. Hard clips consume neither.
bam_positions <- function(start,cigar) {
  operations <- regmatches(cigar,gregexpr("[0-9]+[MIDNSHP=X]",cigar))[[1]]
  stopifnot(identical(paste0(operations,collapse=""),cigar))
  op <- rep(sub("^[0-9]+","",operations),as.integer(sub("[^0-9]$","",operations)))
  pos <- start-1L+cumsum(op %in% c("M","D","N","=","X"))
  pos[op %in% c("I","S")] <- NA_integer_
  pos[op %in% c("M","=","X","I","S")]
}

# SAM stores a reverse read in reference order. XM has one symbol
# per query base and XG indicates which conversion was aligned.
bismark_records <- function(run,folder,samtools="samtools") {
  bam <- Sys.glob(file.path(folder,"*.bam"))
  report <- Sys.glob(file.path(folder,"*report.txt"))
  stopifnot(length(bam)==1L,length(report)==1L)
  log <- readLines(report)
  count <- function(label) {
    x <- log[startsWith(log,paste0(label,":"))]
    stopifnot(length(x)==1L)
    as.integer(sub("^[^:]+:","",x))
  }
  total <- count("Sequence pairs analysed in total")
  paired <- count("Number of paired-end alignments with a unique best hit")
  lost <- count("Sequence pairs which were discarded because genomic sequence could not be extracted")
  lines <- system2(samtools,c("view",shQuote(bam)),stdout=TRUE)
  fields <- strsplit(lines,"\t",fixed=TRUE)
  tag <- function(key) {
    vapply(fields,function(f) {
      hit <- f[startsWith(f,paste0(key,":Z:"))]
      stopifnot(length(hit)==1L)
      substring(hit,6L)
    },"")
  }
  column <- function(k) vapply(fields,"[[","",k)
  read <- data.frame(id=column(1),flag=as.integer(column(2)),name=column(3),
           start=as.integer(column(4))-1L,cigar=column(6),sequence=column(10),
           quality=column(11),marks=tag("XM"),genome=tag("XG"))
  stopifnot(nrow(read)==2L*(paired-lost),all(nchar(read$sequence)==151L),
            all(nchar(read$marks)==151L),all(startsWith(read$id,paste0(run,"."))))
  first <- seq(1L,nrow(read),2L)
  second <- first+1L
  stopifnot(all(bitwAnd(read$flag[first],64L)>0),all(bitwAnd(read$flag[second],128L)>0),
     all(read$id[first]==read$id[second]),all(read$name[first]==read$name[second]),
     all(read$genome[first]==read$genome[second]))
  positions <- Map(bam_positions,read$start,read$cigar)
  ends <- vapply(positions,function(p) max(p,na.rm=TRUE)+1L,0)
  left <- rep(pmin(read$start[first],read$start[second]),each=2)
  right <- rep(pmax(ends[first],ends[second]),each=2)
  reference_size <- c(phage_lambda=48502L,plasmid_puc19c=2686L)
  # Plus Z is C and reverse Z is G. The physical strand here
  # describes the fragment, independently of the individual read flag.
  calls <- data.table::rbindlist(lapply(seq_len(nrow(read)),function(i) {
    x <- read[i, ]
    marks <- strsplit(x$marks,"",fixed=TRUE)[[1]]
    order <- which(marks %in% c("Z","z") & !is.na(positions[[i]]))
    if (!length(order)) return(NULL)
    p <- positions[[i]][order]
    retained <- as.integer(marks[order]=="Z")
    reverse <- as.integer(x$genome=="GA")
    expected <- if (reverse==1) c("A","G") else c("T","C")
    stopifnot(all(strsplit(x$sequence,"",fixed=TRUE)[[1]][order]==expected[retained+1L]))
    start <- if (reverse==1) unname(reference_size[x$name])-right[i] else left[i]
    data.frame(name=x$name,spot=as.integer(sub(".*[.]","",x$id)),mate=2L-i%%2L,pos0=p,
       cycle=if (bitwAnd(x$flag,16L)>0) 151L-order else order-1L,retained,reverse,start,
       length=right[i]-left[i],phred=utf8ToInt(x$quality)[order]-33L,
       offset=if (reverse==1) right[i]-1L-p else p-left[i],cg=1L)
  }))
  metadata <- data.frame(run,bam=file_sha(bam),log=file_sha(report),paired,at_edge=lost,
                       measured=paired-lost,cg_raw=nrow(calls))
  list(calls=mark_control_duplicates(calls),report=metadata,total=total)
}
