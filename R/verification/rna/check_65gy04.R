# From research/R   Rscript verification/rna/check_65gy04.R
source("verification/rna/gst_checks.R")
files <- c(fc_libraries="fc_libraries",fc_totals="fc_totals_vs_auditor",lab_factors="lab_adult_sizefactors",
           fc_sizefactors="libsize_vs_lab_sizefactors",lab_comparison="lab_vs_auditor_counts",
           fc_comparison="fc_vs_lab_counts")
checks <- list()
for (stem in names(files)) {
  d <- read_gst(paste0(stem,".tsv"),young_tables)
  checks[[stem]] <- check_gst(old_young,paste0(files[[stem]],".tsv"),d,
                         if(stem=="fc_comparison") "lab_lib" else "lib",TRUE,tol=1e-12)
}
finish_gst(checks,"y04")
