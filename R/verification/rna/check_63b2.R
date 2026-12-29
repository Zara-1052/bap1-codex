# From research/R in mariner_env run   Rscript verification/rna/check_63b2.R
# All library IDs, units and deviations should agree with the saved
# binary32 BigWig inputs. The first error was logged to four decimals.
folder <- "../reviews/opus_audit/genotype_sweep_chromatin"
prior <- read.delim(file.path(folder,"bigwig_counts.tsv"))
stage <- read.delim("63_chromatin_identity/historical/bin_heights.tsv")
note <- readLines(file.path(folder,"count_bigwig.log"))[1L]
library_name <- sub(".*stopped at ([^,]+),.*","\\1",note)
expected <- sub(".*absolute dev ([0-9.]+)[)].*","\\1",note)
first <- stage[startsWith(stage$library,library_name), ]
print(first,digits = 14)
stopifnot(nrow(first) == 1L,sprintf("%.4f",first$absolute) == expected)
diff <- data.frame(library = stage$library,unit_error = stage$unit-prior$unit,
  relative_error = stage$max_relative-prior$unit_dev,above = stage$above_revised_limit)
readr::write_tsv(diff,"verification/rna/63b2.tsv")
stopifnot(identical(stage$library,prior$library),nrow(stage) == 156L,
          all(diff$unit_error == 0),all(abs(diff$relative_error) < 1e-20),all(diff$above == 0))
cat(sum(stage$positive_runs),"positive intervals and",nrow(diff),"historical track summaries.\n")
