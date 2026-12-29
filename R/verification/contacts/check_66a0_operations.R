# Rscript verification/contacts/check_66a0_operations.R
# Synthetic operation tests of the missing upstream path. No comparison
# below establishes historical read recovery.
suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/raw_CH.R")
setDTthreads(1L)
tmp <- tempdir()
fa <- file.path(tmp,"bounds.fa")
writeLines(c(">chr1","CAGTGACG",">phage_lambda","CAGTGACG"),fa)
invisible(indexFa(fa))
bed <- data.frame(chrom = "chr1",start = c(0L,4L),end = c(5L,7L))
a <- c("chrBase\tchr\tbase\tstrand\tcoverage\tfreqC\tfreqT",
 "a\tchr1\t1\tF\t5\t40\t60","b\tchr1\t5\tR\t4\t25\t75",
 "c\tchr1\t7\tF\t3\t0\t100","d\tphage_lambda\t1\tF\t10\t10\t90")
files <- file.path(tmp,c("test_CHH.methylKit.gz","test_CHG.methylKit.gz"))
for (i in 1:2) {
   f <- gzfile(files[i],"wt")
   writeLines(a,f)
   close(f)
}
x <- aggregate_deep(files,fa,bed,chunk = 2L)
print(x$CH$gene)
print(x$CA$gene)
stopifnot(all(x$CH$gene[,1] == c(4L,4L)),all(x$CA$gene[,1] == c(4L,2L)),
          all(x$CA$gene[,2] == c(18,8)),all(x$CA$gene[,3] == c(6,2)),x$CA$lambda == .1,
          all(x$CH$spike == c(2,20,2)))
b <- pilot_bedgraph(files,"emseq","chr1",chunk = 2L)
stopifnot(identical(b$start,c(0L,4L,6L)),all(b$end == c(1L,5L,7L)),all(b$signal == c(.4,.25,0)))
print(b)
files <- file.path(tmp,c("calls_CHH.txt.gz","calls_CHG.txt.gz"))
for (i in 1:2) {
    f <- gzfile(files[i],"wt")
    writeLines(c("Bismark","r1\t+\tchr1\t1\tH","r2\t+\tchr1\t1\th",
          "r3\t-\tchr1\t5\tX","r4\t+\tchr1\t7\tx"),f)
    close(f)
}
z <- pilot_bedgraph(files,"wgbs","chr1",chunk = 2L)
print(z)
stopifnot(identical(z$start,b$start),all(z$signal == c(.5,1,0)))
cat("Checked synthetic strand, overlap, rounding and coverage operations only.\n")
