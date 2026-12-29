# From research/R in mariner_env run   Rscript verification/rna/check_60q.R
source("verification/rna/check_table.R")
source("60_composition/library_grid.R")
out <- "60_composition/tables"
reference <- "../investigations/composition/results"
original <- file.path(retained_allc,"dyads/context.parquet")
context <- readRDS(file.path(out,"tile_activity.rds"))
checks <- list(compare_sheet(context,read_parquet(original,names(context)),"context",atol = 0,rtol = 0))
for (kind in c("sum","mod")) {
  for (field in c("effects","support","profiles","libraries")) {
    file <- paste0("transfer_",field,"_",kind,if (field == "libraries") ".tsv.gz" else ".tsv")
    checks[[file]] <- compare_sheet(file.path(out,file),file.path(reference,file),file,atol = 1e-9,rtol = 1e-9,
       signed = c("active_pp","comparison_pp","contrast","lo","hi","chr025","chr975","disparity"))
  }
  base <- paste0("transfer_tiles_",kind)
  before <- read_parquet(file.path(reference,paste0(base,".parquet")))
  now <- readRDS(file.path(out,paste0(base,".rds")))
  checks[[base]] <- compare_sheet(now,before,base,atol = 1e-9,rtol = 1e-9,signed = c("strength"))
}
write_checks(do.call(rbind,checks),"verification/rna/60q.tsv")
