# From research/R run   Rscript verification/rna/check_15fg.R
source("verification/rna/check_table.R")
labels <- c("strong_markers","strong_scores","strong_effects","unfiltered_effects","unfiltered_scores",
            "by_mouse_region","by_region","by_mouse","by_sub","codetection",
            "codetection_by_sample","codetection_by_subtype","ambient_regions")
checks <- lapply(labels,function(label) {
  file <- paste0(label,".tsv")
  key <- if (label == "by_sub") "sub" else NULL
  compare_sheet(file.path("15_cell_identity/tables",file),
                file.path("../investigations/cell_identity/results",file),file,
                key = key,atol = 1e-12,rtol = 5.01e-10,signed = "delta",hits = "p")
})
write_checks(do.call(rbind,checks),"verification/rna/15fg.tsv")
ambient <- read.delim("15_cell_identity/tables/ambient_diagnostics.tsv")
limit <- read.delim("15_cell_identity/tables/composition_limits.tsv")
stopifnot(abs(ambient$maximum_fraction_under_proportional_transfer[1] - .022026143361500296) < 1e-12,
          max(abs(ambient$correlation-c(.6572229773495971,.5018501387604071,.63415491347346))) < 1e-12,
          abs(limit$all_UBCs_removed_log2 - (-.0724466275467973)) < 1e-9,
          abs(limit$required_share-.6349001356154492) < 1e-9,
          abs(limit$required_odds_ratio - 33.767598828817306) < 1e-7)
cat("Matched the additional printed regional correlations and composition-only bounds\n")
