# Rscript verification/chromatin/check_21f.R from research/R
# Every locus ID, distance band, denominator and count must match exactly.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "21_variant/tables"
sources <- fread(file.path(out,"arm_sources.tsv"))
registered <- fread("../investigations/variant/results/arm_sources.tsv")
compare_tables("21f_sources", sources, registered[,names(sources),with=FALSE],"track")
sites <- fread(file.path(out,"raw_arm_sites.tsv.gz"))
checks <- rbindlist(lapply(sources$track, function(track) {
  values <- readRDS(file.path(out,"raw_arms",paste0(track,".rds")))
  expected <- read_parquet(file.path(work,"retained/variant",paste0(track,".parquet")))
  stopifnot(nrow(expected)==nrow(values),all(sites$id==expected$id),all(sites$band==expected$band))
  cols <- colnames(values)
  errors <- colSums(values != as.matrix(expected[,cols,drop=FALSE]))
  if (any(errors>0)) stop(track, " mismatched at ", paste(cols[errors>0], collapse=","))
  cat(track,nrow(values),"pairs and",length(values),"counts exact\n")
  data.table(track=track, field=cols, rows=nrow(values), different=errors)
}))
fwrite(checks,"verification/chromatin/21f_arm_counts.tsv",sep="\t")
