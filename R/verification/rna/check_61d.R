# From research/R in mariner_env   Rscript verification/rna/check_61d.R
source("verification/rna/state_tables.R")
a <- read61("panels.rds")
b <- read61("panels.parquet",archived61)
stopifnot(all(a$panel_id==b$panel_id),all(lengths(a$ordered_ids)==lengths(b$ordered_ids)))
assignments <- function(p) data.frame(panel_id=rep(p$panel_id,p$number),
  cre=unlist(p$ordered_ids,use.names=FALSE))
checks <- list(check61("panels.ordered_ids",assignments(a),assignments(b)))
a$ordered_ids <- b$ordered_ids <- NULL
checks$panels <- check61("panels.parquet",a,b)
checks$mapping <- check61("source_mapping.parquet",read61("source_mapping.rds"))
checks$support <- check61("support.tsv")
checks$profiles <- check61("normal.tsv.gz")
write_checks(do.call(rbind,checks),"verification/rna/61d.tsv")
