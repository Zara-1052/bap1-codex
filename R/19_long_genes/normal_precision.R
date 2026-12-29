# 19_long_genes/normal_precision.R
# A decimal round trip can change a control-balance optimizer's stopping
# point. Rebuild the needed Sepp columns from the R donor estimates, using
# the exact sequence of printed imports before 19e. See 15b and 15c for
# selection, normalization and the original full-precision summaries.
source("16_external_rna/decimal_import.R")

import_state_columns <- function(genes,folder = "15_cell_identity/tables") {
  pd <- reticulate::import("pandas",convert = FALSE)
  np <- reticulate::import("numpy",convert = FALSE)
  source_values <- reticulate::py_to_r(pd$read_table(
    file.path(folder,"sepp_specificity_donors.tsv.gz"),float_precision = "round_trip"))
  log_cpm <- function(x) as.numeric(reticulate::py_to_r(np$log2(x+1)))
  # The source passed donor means through specificity, wide reference,
  # then long gene tables. Each intermediate used a new text parser.
  transfer <- function(x,n) {
    for (i in seq_len(n)) x <- historical_import(x)
    x
  }
  ages <- c(adult = "adult (9 weeks)",P14 = "P14",P7 = "P7")
  for (age in names(ages)) {
    d <- filter(source_values,state == "GC_defined",stage == ages[[age]])
    d$specificity <- log_cpm(d$gc_cpm)-log_cpm(d$other_cpm)
    donors <- split(d,d$donor)
    stopifnot(length(donors) == 2L,identical(donors[[1]]$gid,donors[[2]]$gid))
    id <- match(genes$gid,donors[[1]]$gid)
    for (field in c("gc_cpm","specificity")) {
      mean <- (donors[[1]][[field]]+donors[[2]][[field]])/2
      column <- paste0(age,"_GC_defined_",if (field == "gc_cpm") "mean_gc_cpm" else "specificity")
      historical <- transfer(mean,3L)[id]
      stopifnot(all(is.na(historical) == is.na(genes[[column]])),
                max(abs(genes[[column]]-historical),na.rm = TRUE) < 1e-9)
      genes[[column]] <- historical
    }
  }
  normal <- reticulate::py_to_r(pd$read_table(file.path(folder,"sepp_normal_development.tsv.gz")))
  for (contrast in c("P7_diff2_vs_GCP","P14_defined_vs_diff2","adult_vs_P14_defined")) {
    d <- normal[normal$contrast == contrast, ]
    genes[[paste0(contrast,"_logFC")]] <- transfer(d$logFC,2L)[match(genes$gid,d$gid)]
  }
  genes
}
