# Rscript verification/core/regions.R
source("verification/core/compare.R")
# TSV output has 15-digit decimal precision. For fold changes, FDRs and
# concentrations use only a relative tolerance. Require exact zeros.
# Subtracting normalized scores near zero can lose a few digits so also
# allow 2e-15 absolute specifically on PC1 arithmetic.
ref <- "../results/core"
tables <- "03_regions/tables"
regions <- c("genes", "islands", "ub", "atac", "me3", "ac", "ring", "P13_pc1", "adult_pc1")
checks <- lapply(regions, function(name) {
  file <- paste0(name, ".tsv.gz")
  scores <- c("Conc", "Conc_mut", "Conc_ctrl", "Fold", "FDR")
  pc <- grepl("_pc1", name)
  if (pc) scores <- c(paste0("ctrl_M",1:3), paste0("mut_M",1:3), "difference", "padj", "wt", "mutant", "delta")
  old <- read_tsv(file.path(ref, file))
  new <- read_tsv(file.path(tables, file))
  compare_tables(new, old, name, numeric_fields = intersect(names(old), scores),
                 atol = if (pc) 2e-15 else 0, rtol = 8e-15)
})
sources <- compare_tables(file.path(tables, "region_sources.tsv"), file.path(ref, "region_sources.tsv"),
                          "sources", "path")
save_comparison(rbind(sources, do.call(rbind, checks)), "verification/core/regions.tsv")
