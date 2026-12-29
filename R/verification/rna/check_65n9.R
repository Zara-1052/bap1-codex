# From research/R in mariner_env run   Rscript verification/rna/check_65n9.R
# Check the displayed base pairs by direct interval expansion and inspect
# the PDF text independently. The whole region is a single mm10 BED row.
root <- "65_histones/03_adult/figures"
rows <- read.delim(file.path(root,"summit_heights.tsv"))
points <- read.delim(file.path(root,"summit_positions.tsv"))
directory <- file.path(Sys.getenv("LAB_1","/data/rs_256"),"workdir/seacr.aug12.all.frag")
base <- file.path(directory,paste0(unique(rows$library),"_aligned_reads_treat"))
reference <- read.delim(paste0(base,".stringent.bed"),header = FALSE)
old <- reference[endsWith(reference$V6,"-"), ][1, ]
span <- seq.int(old$V2,old$V3-1L)
stopifnot(all(rows$chrom == old$V1),identical(rows$position0,span))
graph <- read.delim(paste0(base,"_integer.bdg"),nrows = 100000L,header = FALSE)
stopifnot(graph$V1[1] == old$V1,any(graph$V1 == old$V1 & graph$V2 >= old$V3))
overlap <- subset(graph,V1 == old$V1 & V2 < old$V3 & V3 > old$V2)
signal <- numeric(length(span))
for (i in seq_len(nrow(overlap))) {
  x <- overlap[i, ]
  signal[span >= x$V2 & span < x$V3] <- x$V4
}
tied <- range(span[signal == max(signal)])
expected <- c(tied[1],floor((sum(tied)+1L)/2),tied[2])
stopifnot(sum(signal) == old$V4,max(signal) == old$V5,
          all(signal == rows$fragments),all(rows$offset == span-old$V2),
          all(rows$at_max == (signal == max(signal))),
          all(points$position0 == expected),all(points$offset == expected-old$V2),
          all(points$fragments == signal[match(expected,span)]))
text <- system2("pdftotext",c(shQuote(file.path(root,"summit_positions.pdf")),"-"),stdout = TRUE)
stopifnot(all(points$point %in% text),any(grepl("895 bp",text,fixed = TRUE)),
          any(grepl("Distance from the start",text,fixed = TRUE)))
print(points)
cat(length(span),"positions with total area",sum(signal),"and maximum",max(signal),"match.\n")
