# 69_strand_index/count_archives.R
# Count the seven Q20 policies and the four TKO quality subsets on
# exactly the same alternating-strand layout. NumPy only encodes NPZ.
source("69_strand_index/pack_observations.R")
source("shared/measurements.R")
source("shared/precision.R")

save_chromosome_counts <- function(counts,path) {
  np <- reticulate::import("numpy",convert=FALSE)
  encode <- function(m) {
    width <- count_storage(m)$storage_bits
    np$ascontiguousarray(m,dtype=if (width==16L) "uint16" else "uint32")
  }
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  do.call(np$savez_compressed,c(list(path),lapply(counts,encode)))
  check <- read_npz(path)
  stopifnot(setequal(names(counts),names(check)))
  for (name in names(counts)) {
    stopifnot(identical(dim(counts[[name]]),dim(check[[name]])))
    if (any(counts[[name]]!=check[[name]])) stop("Check failed on ",path," ",name)
  }
}

# An independent tall group-by check on sparse observations
# distinguishes modified and unmodified evidence on both strands.
check_site_counts <- function(e,positions,counts) {
  paired <- e[e$insert>0L, ]
  first <- paired[!duplicated(paired[c("position","strand","mate","offset","insert")]), ]
  by_position <- data.table::as.data.table(first)[,.(C=sum(retained),n=.N),by=.(position,strand,mate)]
  for (mate_id in 1:2) {
    rows <- by_position[by_position$mate==mate_id, ]
    i <- 2L*match(rows$position,positions)-1L+rows$strand
    a <- counts[[paste0("r",mate_id)]]
    stopifnot(!anyNA(i),!anyDuplicated(i),sum(a)==sum(rows$n),all(a[i,2]==rows$C),
              all(a[i,1]==rows$n-rows$C))
  }
}

# First pass. Count every event that passed quality in the original
# read order. The two half-run counts must partition the selected R1s.
count_endpoints <- function(e,pos) {
  flags <- paired_policies(e)
  counts <- lapply(flags,function(use) event_counts(e,pos,use))
  stopifnot(all(counts$r1==counts$r1_first+counts$r1_last))
  counts
}

# The quality rescan changes which events can be the first paired
# observation. Recompute first occurrences within each policy instead
# of reusing the first occurrence among all events.
count_quality <- function(e,pos,initial) {
  q <- quality_policies(e)
  saved <- list()
  for (sample in names(q)) {
    for (mate in 1:2) {
      name <- paste0("r",mate)
      m <- event_counts(e,pos,q[[sample]] & e$mate==mate)
      stopifnot(max(m)<65535L)
      if (sample=="q20") {
        expected <- initial[[name]]
        if (any(m!=expected)) {
          problem <- which(m!=expected,arr.ind=TRUE)[1, ]
          stop(name," quality rescan differs at ",pos[(problem[1]+1L)%/%2L]," column ",problem[2])
        }
      } else saved[[paste(name,sample,sep="_")]] <- m
    }
  }
  block <- data.table::as.data.table(e)[,.(size=.N,sum=sum(phred>=20L)),
                 by=.(block,mate,allele=retained,paired=insert>0L)]
  data.table::setorder(block,block,mate,allele,paired)
  list(counts=saved,blocks=as.data.frame(block))
}
