# Rscript verification/external/check_41a_tracks.R
# Compare each historical run quantile at NumPy's eight decimal printout.
source("verification/core/compare.R")
observed <- read_tsv("41_development/tables/purkinje_values.tsv")
log <- readLines("../logs/pc_files.log")
at <- grep("[.]bw [0-9]+$", log)
expected <- do.call(rbind,lapply(at, function(i) {
  id <- sub(" .*","",log[i])
  j <- min(which(seq_along(log) > i & grepl(" width ",log)))
  first <- if (startsWith(log[j],"[")) j else j - 1
  printed <- sub("\\] width .*", "", paste(log[first:j],collapse = " "))
  values <- scan(text=sub("^\\[", "", printed),what = numeric(),quiet = TRUE)
  stopifnot(length(values)==5,grepl("width [1.]", log[j],fixed=TRUE))
  data.frame(file=id,chrom="chr1",widths=1,percentile=c("0%","25%","50%","95%","100%"),fraction=values)
}))
stopifnot(all(sign(observed$fraction)==sign(expected$fraction)),all(observed$file==expected$file))
save_comparison(compare_tables(observed[names(expected)],expected,"Purkinje",c("file","percentile"),
                               "fraction",rtol=1e-8),"verification/external/41a_tracks.tsv")
