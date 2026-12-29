# 67_snp_blocks/section_67p2_regional_calls.R
# How does the minimum number of classical strains affect the evidence for a local haplotype?
# Unit    One library at one chromosome 8 or 14 Mb.
# Inputs  Retained four-digit regional sums or 67p full-site sums, 67b libraries and 67h animals.
# Outputs 67_snp_blocks/regional/{first,s11,k6}/window_calls.tsv.gz.
# From research/R run   Rscript 67_snp_blocks/section_67p2_regional_calls.R

source("shared/precision.R")
source("67_snp_blocks/review_calls.R")
input <- Sys.getenv("SNP_REGIONAL_INPUT","../reviews/opus_audit/snp_blocks/verify/results")
out <- Sys.getenv("SNP_REGIONAL_OUTPUT","67_snp_blocks/regional")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
animals <- read.delim("67_snp_blocks/tables/animals.tsv")
labels <- animal_labels(libraries,animals)
data.table::setDTthreads(1L)
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 1. Ignore all supplied calls, carrier labels and membership columns.
# k6 retained at least 6 of 11 classical strains. In s11 and its early
# version, k is always 11 and therefore nq equals the capped depth.
sums <- function(path,definition) {
  columns <- c("lib","chrom","mb","a","nn","nalt","n")
  if (definition!="first") columns <- c(columns,"nq")
  d <- data.table::fread(path,select=columns,data.table=FALSE)
  if (definition=="first") d$nq <- d$nn
  stopifnot(!anyDuplicated(d[c("lib","chrom","mb")]),all(d$nn>0L),all(d$nq>0))
  d[c("lib","chrom","mb","a","nn","nq","nalt","n")]
}
k6 <- sums(file.path(input,"k6/window_calls.tsv.gz"),"k6")
s11 <- sums(file.path(input,"s11/window_calls.tsv.gz"),"s11")
earlier <- file.path(input,"first/window_calls.tsv.gz")
if (!file.exists(earlier)) earlier <- file.path(input,"window_calls.tsv.gz")
first <- sums(earlier,"first")
example <- subset(k6,lib=="Ring1Bmut1" & chrom=="chr8" & mb %in% c(50L,61:64))
print(review_dosage(example,"k6"))

# 2. A minimum of 20 capped observations applies to all three
# versions. At k6, compare ALT / expected heterozygous fraction to
# 0.15 and 0.4. At s11, compare the ALT fraction to 0.05 and 0.15.
# Preserve the intermediate category and link samples only afterward.
branches <- list(first=first,s11=s11,k6=k6)
for (label in names(branches)) {
  calls <- review_dosage(branches[[label]],label)
  j <- match(calls$lib,labels$lib)
  if (anyNA(j)) stop("Unmapped library ",calls$lib[which(is.na(j))[1]])
  calls$genotype <- labels$genotype[j]
  calls$animal <- labels$animal[j]
  dest <- file.path(out,label)
  dir.create(dest,showWarnings=FALSE)
  write_precise(calls,file.path(dest,"window_calls.tsv.gz"))
  cat(label,"library-window measurements\n")
  print(with(calls,table(chrom,call)))
}
cat("Saved regional calls in",out,"\n")
