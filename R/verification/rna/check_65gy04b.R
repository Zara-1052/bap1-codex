# From research/R in mariner_env run   Rscript verification/rna/check_65gy04b.R
# Require the printed fields after matching their exact decimal formats.
# The first table stops at its assertion. Only the second proceeds to fits.
history <- readLines("../reviews/opus_audit/gst_young/verify/logs/lab_counts.log")
first <- read.delim("65_gst_young/historical/minimum_counts.tsv")
second <- read.delim("65_gst_young/tables/lab_factors.tsv")
headings <- grep("lib +f +max_dev_from_integer",history)
stopifnot(length(headings) == 2L,any(history == "AssertionError: normalized counts are not integer multiples"))
assess <- function(d,i) {
  original <- read.table(text = history[headings[i]+seq_len(nrow(d))],header = FALSE,
                         colClasses = "character",row.names = 1L)
  names(original) <- c("lib","f","max_dev_from_integer","n_zero","total_raw","f_over_mean")
  printed <- data.frame(lib = d$lib,f = sprintf("%.6f",d$f),
      max_dev_from_integer = sprintf("%.6e",d$max_dev_from_integer),n_zero = as.character(d$n_zero),
      total_raw = sprintf("%.1f",d$total_raw),f_over_mean = sprintf("%.6f",d$f_over_mean))
  errors <- rowSums(printed != original)
  if (any(errors)) print(cbind(printed[errors > 0, ],original[errors > 0, ]))
  data.frame(stage = c("initial","revised")[i],lib = d$lib,unequal_fields = errors,
             total = d$total_raw,logged = as.numeric(original$total_raw),
             error = d$total_raw-as.numeric(original$total_raw))
}
check <- rbind(assess(first,1L),assess(second,2L))
print(check)
readr::write_tsv(check,"verification/rna/65gy04b.tsv")
stopifnot(nrow(check) == 28L,all(check$unequal_fields == 0),
          identical(first$corrected,second$total_raw),all((first$noninteger > 0) == (second$k == 2L)))
