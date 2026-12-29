# Rscript verification/external/check_69g.R
# Require exact equality of every chromosome 1 count and its membership.
source("shared/formats.R")
source("shared/precision.R")
source("verification/core/compare.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
early <- file.path(work,"scratch/tet_reference/packing_test")
target <- file.path(early,"full/SRR13665300/chr1.npz")
x <- readRDS("69_strand_index/packing/counts.rds")
z <- read_npz(target)
stopifnot(setequal(names(x),names(z)))
results <- lapply(names(x),function(k) {
  a <- x[[k]]
  b <- z[[k]]
  stopifnot(identical(dim(a),dim(b)))
  bad <- which(a!=b,arr.ind=TRUE)
  data.frame(mode=k,rows=nrow(a),cells=length(a),sum=sum(a),failed=nrow(bad),
       first_row=if (nrow(bad)) bad[1,1] else NA_integer_)
})
report <- do.call(rbind,results)
print(report)
write_precise(report,"verification/external/69g.tsv")
stopifnot(all(report$failed==0L))
# Re-read the stored 64-bit words using byte weights independently
# of the 16-bit decoder. Preserve record order before duplicate tests.
events <- file.path(early,"SRR13665300.calls/chr1.ev")
n <- file.size(events)/8L
bytes <- matrix(as.numeric(readBin(events,"raw",n=8*n)),nrow=8)
flags <- colSums(bytes[1:4, ]*256^(0:3))
position <- colSums(bytes[5:8, ]*256^(0:3))
d <- data.frame(position,strand=floor(flags/2^31),mate=1+floor(flags/2^30)%%2,
   offset=floor(flags/2^25)%%32,insert=floor(flags/2^15)%%1024,block=floor(flags/2048)%%16,
   retained=floor(flags/1024)%%2,phred=flags%%1024)
key <- c("position","strand","mate","offset")
d$first_pair <- d$insert>0 & !duplicated(d[c(key,"insert")])
d$first_read <- !duplicated(d[key])
r <- read_tsv("69_strand_index/packing/paired_prefix.tsv.gz")
checks <- list(prefix=compare_tables(r[names(d)],head(d[d$mate==1, ],nrow(r)),"first mates"))
summary <- read_tsv("69_strand_index/packing/blocks.tsv")
q <- data.frame(block=d$block,mate=d$mate,hits=1L,n_C=d$retained,paired=d$insert>0,
                kept=d$first_pair,kept_C=d$retained*d$first_pair)
t <- aggregate(.~block+mate,q,sum)
checks$blocks <- compare_tables(summary,t,"blocks",c("block","mate"))
lengths <- data.frame(length=0:1000,n=tabulate(d$insert[d$first_pair]+1L,1001L))
checks$length <- compare_tables("69_strand_index/packing/lengths.tsv",lengths,"length")
save_comparison(do.call(rbind,checks),"verification/external/69g_order.tsv")
