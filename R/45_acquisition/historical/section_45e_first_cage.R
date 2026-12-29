# 45_acquisition/historical/section_45e_first_cage.R
# Why did the initial CAGE import stop before it could classify starts?
# Unit: an autosomal FANTOM5 peak in original chromosome traversal order.
# Input: 45e complete retained peak boundaries.
# Output: 45_acquisition/historical/cage_width_failures.tsv.gz
# Working directory: research/R
# Rscript 45_acquisition/historical/section_45e_first_cage.R
# Historical diagnostic only. The primary chapter uses complete spans.

tables <- "45_acquisition/tables"
historical <- "45_acquisition/historical"
peaks <- readRDS(file.path(tables,"cage.rds"))
# The old assertion expected a single base in the highlighted interval.
# It stopped at the first failure, so no downstream estimates resulted.
one_base <- function(x) {
  stopifnot(x$strand %in% c("+","-"), x$thick_start>=x$start, x$thick_start<x$end,
            x$thick_end==x$thick_start+1)
}
fail <- which(peaks$thick_end!=peaks$thick_start+1)
first <- peaks[fail[1], ]
print(first[c("chrom","start","end","label","thick_start","thick_end")])
attempt <- try(one_base(first),silent=TRUE)
stopifnot(inherits(attempt,"try-error"))
cat(as.character(attempt),"\n")
# Accept a positive-width highlighted range inside the peak. The complete
# peak defines the distance test, independent of its highlighted width.
valid <- with(peaks,strand %in% c("+","-") & start<=thick_start & thick_start<thick_end & thick_end<=end)
stopifnot(all(valid))
diagnostic <- peaks[fail,c("chrom","start","end","label","thick_start","thick_end","listed","positive")]
print(table(diagnostic$thick_end-diagnostic$thick_start))
cat(length(fail),"violations among",nrow(peaks),"rows. All have valid full spans.\n")
data.table::fwrite(diagnostic,file.path(historical,"cage_width_failures.tsv.gz"),sep="\t")
