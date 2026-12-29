# From research/R run   Rscript verification/rna/check_18u.R
source("verification/rna/local_checks.R")
k <- c("site_id","strand","left","right")
checks <- rbind(local_sheet("tile_case_profiles.tsv.gz",c("site_id","strand","sample","start")),
  local_sheet("tile_case_junctions.tsv.gz",c(k,"sample")),local_sheet("tile_case_junctions_pooled.tsv",k))
write_checks(checks,file.path(v,"18u.tsv"))
