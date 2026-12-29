# 16_external_rna/decimal_import.R
# Recover the archived TSV writer and parser for measured doubles. A
# parser can change a rank even for two positive, almost equal effects.
# All ratios, models and ranks are computed in R. Only serialization of
# the supplied numerical vector uses the original file software.
historical_import <- function(x) {
  pd <- reticulate::import("pandas",convert = FALSE)
  io <- reticulate::import("io",convert = FALSE)
  table <- pd$DataFrame(reticulate::dict(value = reticulate::r_to_py(x)))
  text <- table$to_csv(index = FALSE,sep = "\t")
  recovered <- pd$read_table(io$StringIO(text),skip_blank_lines = FALSE)
  as.numeric(reticulate::py_to_r(recovered[["value"]]$to_numpy()))
}
