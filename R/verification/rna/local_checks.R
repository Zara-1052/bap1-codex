# Field-level comparisons for local RNA tables. Match full keys and write
# each field's first discrepancy and maximum difference, including failures.
source("verification/rna/check_table.R")
out <- "18_local_rna/tables"
ref <- "../investigations/local_rna/results"
v <- "verification/rna"
local_sheet <- function(file,key = NULL,fit = FALSE) {
  a <- file.path(out,file)
  b <- file.path(ref,file)
  if (endsWith(file,".rds")) {
    a <- readRDS(a)
    b <- read_parquet(sub(".rds$",".parquet",b))
  }
  tol <- if (fit) 1e-9 else 1e-12
  compare_sheet(a,b,file,key,atol = tol,rtol = tol,hits = c("padj","hostmodel_padj"),
                signed = c("effect","lo","hi","effect_count","effect_focal","effect_frag","effect_outward",
                           "effect_plus_step","effect_minus_step","logeffect_frag","effect_log","host_log2FC"))
}
