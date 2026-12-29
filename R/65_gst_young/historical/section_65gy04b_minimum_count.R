# 65_gst_young/historical/section_65gy04b_minimum_count.R
# Does the smallest reported adult GST value always represent one fragment?
# Unit    One normalized August peak count per laboratory library
# Inputs  August normalized matrix, 65ga03 integer matrix and 65gy04 depth factors
# Outputs 65_gst_young/historical/{minimum_counts,first_discrepancies}.tsv
# Historical check only. From research/R in mariner_env run
# Rscript 65_gst_young/historical/section_65gy04b_minimum_count.R

source("65_gst_runs/input_tables.R")
out <- "65_gst_young/historical"
pd <- reticulate::import("pandas",convert = FALSE)
# Preserve the historical CSV decimal conversion at half-integers.
reported <- reticulate::py_to_r(pd$read_csv(table_file("aug",TRUE),index_col = 0L))
recovered <- read_gst("raw_aug.rds")
factor_table <- read_gst("lab_factors.tsv",young_tables)
raw <- recovered$raw
stopifnot(identical(peak_key(reported),peak_key(recovered$interval)),
          identical(colnames(raw),factor_table$lib),!anyDuplicated(peak_key(reported)))

# 1. Trace the second September mutant through the failed assumption.
# If the smallest positive entry represented one fragment then every
# other positive entry in that column would be a multiple of it.
example <- reported$S4mut2
candidate <- example/min(example[example > 0])
ambiguous <- abs(candidate-round(candidate)) >= 1e-3
print(head(data.frame(reported[ambiguous,key],possible_count = candidate[ambiguous],
                      restored_count = raw[ambiguous,"S4mut2"])))

# 2. Compare the old multiplier (1/minimum) with the smallest multiple
# that makes the entire column integral in 65gy04. Rounding before the
# failed test produced printed diagnostic sums. Those were never fits.
measurement <- as.matrix(reported[factor_table$lib])
first <- apply(measurement,2,function(x) 1/min(x[x > 0]))
old_scale <- sweep(measurement,2,first,"*")
earlier <- round(old_scale)
updated <- sweep(measurement,2,factor_table$f,"*")
stopifnot(all(round(updated) == raw))
summary <- data.frame(lib = names(first),f = as.numeric(first),
    max_dev_from_integer = apply(abs(old_scale-earlier),2,max),
    n_zero = colSums(measurement == 0),total_raw = colSums(earlier),
    f_over_mean = first/mean(first),k = factor_table$k,
    noninteger = colSums(abs(old_scale-earlier) >= 1e-3),
    changed = colSums(earlier != raw),corrected = colSums(raw),
    difference = colSums(raw)-colSums(earlier),row.names = NULL)
cat("Historical integrality test",max(summary$max_dev_from_integer) < 1e-3,"\n")
print(summary[summary$k != 1L, ])
offending <- which(summary$noninteger > 0L)
cases <- do.call(rbind,lapply(offending,function(i) {
  j <- which(abs(old_scale[,i]-earlier[,i]) >= 1e-3)[1L]
  data.frame(library = summary$lib[i],reported[j,key],normalized = measurement[j,i],
    under_old_rule = old_scale[j,i],printed_as_integer = earlier[j,i],restored = raw[j,i])
}))
print(cases)
readr::write_tsv(summary,file.path(out,"minimum_counts.tsv"))
readr::write_tsv(cases,file.path(out,"first_discrepancies.tsv"))
cat(sum(summary$changed),"entries differ from the rejected trial. Saved tables in",out,"\n")
