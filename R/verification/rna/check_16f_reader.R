# From research/R in mariner_env run   Rscript verification/rna/check_16f_reader.R
# A local H3K27ac track tests the interval reader only. It does not enter
# any external RNA measurement. Compare 80 exact sums from the file decoder.
suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("16_external_rna/track_integrals.R")
path <- "/data2/codex/work/downloads/nuclear/GSE339012_H3K27ac_IVEd8_ctrl.bigwig"
regions <- read.delim("16_external_rna/tables/coverage_intervals.tsv.gz")
x <- filter(regions,chrom == "chr1",end < 13000000)
stopifnot(nrow(x) >= 80L)
example <- integrate_track(path,x,tile = 1000000L)
d <- example$diagnostic
print(head(d))
cat(nrow(d),"exact sums, largest absolute difference",max(abs(d$direct-d$integrated)),"\n")
write.table(d,"verification/rna/16f_reader.tsv",sep = "\t",quote = FALSE,row.names = FALSE)
