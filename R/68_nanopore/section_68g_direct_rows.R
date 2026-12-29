# 68_nanopore/section_68g_direct_rows.R
# Does an independent read at fixed coordinate suffixes recover the same strand counts?
# Unit: a mapped dyad with a zero-based mm39 forward C ending in 123.
# Inputs: four original compressed bedMethyl files, 68b map and 68d arrays.
# Outputs: 68_nanopore/tables/<sample>_validated.tsv
# Working directory: research/R
# Rscript 68_nanopore/section_68g_direct_rows.R

source("68_nanopore/nano_inputs.R")
samples <- read.delim(file.path(nano_tables,"samples.tsv"))
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
suffix <- 123L
# 1. The first pass keeps possible C and G positions without looking
# at any read counts. A reverse call anchors one base before its row.
sample_rows <- function(path) {
  pattern <- sprintf("^chr[1-9][0-9]?\t[0-9]+(%03d|%03d)\t",suffix,suffix+1L)
  tmp <- tempfile("direct_",fileext=".tsv")
  pipeline <- paste("gzip -dc",shQuote(path),"| LC_ALL=C grep -E",shQuote(pattern))
  status <- system2("bash",c("-o","pipefail","-c",shQuote(pipeline)),stdout=tmp)
  if (status!=0L) stop("Direct read failed on ",path)
  raw <- data.table::fread(tmp,header=FALSE,data.table=FALSE)
  stopifnot(ncol(raw)==18,all(raw$V6 %in% c("+","-")))
  raw$dyad <- raw$V2-as.integer(raw$V6=="-")
  raw[raw$dyad%%1000L==suffix, ]
}
# 2. Join h and m on the coordinate plus strand sign. This test never
# assumes the two modification rows were adjacent in the input.
check_sample <- function(i) {
  sample <- samples$sample[i]
  raw <- sample_rows(file.path(nano_downloads,samples$name[i]))
  results <- list()
  for (chr in autosomes) {
    source <- raw[raw$V1==chr, ]
    first <- source[source$V4=="h", ]
    second <- source[source$V4=="m", ]
    pair <- function(x) 2*x$dyad+as.integer(x$V6=="-")
    j <- match(pair(second),pair(first))
    stopifnot(!anyDuplicated(pair(second)),length(j)*2==nrow(source),!anyNA(j))
    direct <- cbind(first$V12[j],second$V12,second$V13,second$V15,second$V16,second$V17,second$V18)
    map <- read_nano_map(chr)
    use <- which(map$pos39%%1000L==suffix & map$strand!=0L)
    count <- read_nano_count(chr,sample)[use, , ,drop=FALSE]
    # Fill unobserved slots with zero. Compare the two rows in
    # opposite order for inversions, using every one of the seven fields.
    expected <- array(0L,dim(count))
    for (strand in 0:1) {
      k <- match(2*map$pos39[use]+strand,pair(second))
      known <- which(!is.na(k))
      expected[known,1L+strand, ] <- direct[k[known], ,drop=FALSE]
    }
    flip <- map$strand[use]== -1L
    expected[flip, , ] <- expected[flip,2:1, ,drop=FALSE]
    if (!all(expected==count)) {
      error <- which(expected!=count,arr.ind=TRUE)[1, ]
      stop(sample," ",chr," mm39 C ",map$pos39[use[error[1]]]," strand ",error[2]," field ",nano_fields[error[3]])
    }
    observed <- rowSums(count)>0
    stopifnot(all(!observed | map$visible[use]))
    results[[chr]] <- data.frame(sample,chrom=chr,dyads=length(use),visible=sum(map$visible[use]),
               observed=sum(observed),inverted=sum(flip & observed),validated_integers=length(count),
               valid_calls=sum(count[, ,1:3]))
  }
  report <- dplyr::bind_rows(results)
  write_precise(report,file.path(nano_tables,paste0(sample,"_validated.tsv")))
  cat(sample,sum(report$validated_integers),"checked integers\n")
  report
}
parts <- parallel::mclapply(1:4,check_sample,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
print(colSums(dplyr::bind_rows(parts)[3:8]))
