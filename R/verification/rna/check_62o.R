# From research/R   Rscript verification/rna/check_62o.R
source("verification/rna/mixture_tables.R")
first <- readLines("../reviews/mixture_critique/logs/positions.log")
second <- paste("chr19 uppercase SHA256",read62("chr19_fasta.tsv")$sha256)
seq_record <- grep("chr19 uppercase SHA256",first,value=TRUE)
stopifnot(length(seq_record)==1L,seq_record %in% second)
d <- read62("chr19_intervals.tsv")
for (label in unique(d$track)) {
  row <- d[d$track==label,]
  expected <- grep(paste0("^",label," intervals"),first,value=TRUE)
  tab <- scan(text=gsub("[^0-9 ]"," ",sub("^.*intervals ","",expected)),quiet=TRUE)
  stopifnot(row$intervals[1]==tab[1],row$wide[1]==tab[3],row$longest[1]==tab[4],
            all(row$covered==tab[-(1:4)]))
}
write_checks(check62("chr19_check.tsv"),"verification/rna/62o.tsv")
