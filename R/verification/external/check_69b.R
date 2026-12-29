# Rscript verification/external/check_69b.R
# Compare every 64-bit key, strand and dyad regardless of hash-table
# order. Use unsigned 16-bit limbs for exact integer long division.
suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
words <- readRDS("69_strand_index/unique40.rds")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
file <- file.path(work,"retained/tet_reference/unique40.bin")
stopifnot(file.size(file)==nrow(words)*16L,identical(key(words),c("left","right")))
handle <- file(file,"rb")
decode_record <- function(n) {
  fields <- matrix(readBin(handle,integer(),n=8L*n,size=2L,signed=FALSE,endian="little"),8L)
  stopifnot(ncol(fields)==n,all(fields[8, ]==1L))
  # Divide the full code by 3^19. The remainder is the right
  # flank. The quotient ends in TG, or 2*3+1 in base three.
  left_and_center <- right <- numeric(n)
  for (k in 4:1) {
    a <- 65536*right+fields[k, ]
    digit <- floor(a/(3^19))
    right <- a-digit*3^19
    left_and_center <- 65536*left_and_center+digit
  }
  stopifnot(all(left_and_center %% 9==7))
  data.table(left=as.integer(left_and_center %/% 9),right=as.integer(right),
       pos0=fields[5, ]+65536L*fields[6, ],chrom=fields[7, ] %% 256L,strand=fields[7, ] %/% 256L)
}
seen <- rep(FALSE,nrow(words))
evidence <- list()
for (i in seq(1L,nrow(words),1000000L)) {
  z <- decode_record(min(1000000L,nrow(words)-i+1L))
  idx <- words[z,on=.(left,right),which=TRUE]
  if (anyNA(idx) || anyDuplicated(idx) || any(seen[idx])) {
    print(head(z[is.na(idx) | duplicated(idx) | seen[idx]]))
    stop("Key membership or multiplicity differs in block ",i)
  }
  seen[idx] <- TRUE
  ok <- z$pos0==words$pos0[idx] & z$chrom==words$chrom[idx] & z$strand==words$strand[idx]
  if (!all(ok)) {
    print(head(z[!ok]))
    stop("Target differs in block ",i)
  }
  evidence[[as.character(i)]] <- data.frame(start=i,checked=nrow(z),failed=sum(!ok))
  cat(i,nrow(z),"keys and coordinates agree\n")
}
close(handle)
stopifnot(all(seen))
write_precise(rbindlist(evidence),"verification/external/69b.tsv")
cat(sum(seen),"unique converted 40-mers verified\n")
