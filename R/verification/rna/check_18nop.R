# From research/R run   Rscript verification/rna/check_18nop.R
source("verification/rna/local_checks.R")
checks <- rbind(local_sheet("tile_direction_contrasts.tsv",c("split","subset","metric","comparison")),
    local_sheet("tile_DNA_by_RNA.tsv.gz",c("split","direction","subset","flag","selection","weighting","metric")),
    local_sheet("RNA_zero_radius.tsv",c("population","split","direction","subset","group","width","metric")))
zero <- readRDS(file.path(out,"zero_radius_membership.rds"))
tile <- readRDS(file.path(out,"tile_per_window.rds"))
summit <- read.delim(file.path(out,"per_site.tsv.gz"))
stopifnot(all(zero$tile[["500"]] == tile$zero_both),all(zero$summit[["1000"]] == summit$zero_both),
          identical(summit$site_id,zero$site_id))
write_checks(checks,file.path(v,"18nop.tsv"))
