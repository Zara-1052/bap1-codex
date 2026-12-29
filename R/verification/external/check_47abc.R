# Rscript verification/external/check_47abc.R
# Exact coordinates, features, file digests, completion and masks. R
# 50 bp cumulative sums may retain more precision before subtracting
# chromosome offsets. Bound absolute grid error at 1e-8 signal units.
# Native BigWig integral uses double cumulative sums in source order.
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(2L)
tables <- "47_progression/tables"
original <- "../investigations/progression/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/progression")
x <- readRDS(file.path(tables,"reference_signal.rds"))
y <- readRDS(file.path(tables,"independent_measurements.rds"))
checks <- list()
for (tag in names(x)[6:ncol(x)]) {
  ref <- read_parquet(file.path(retained,paste0(tag,".parquet")))
  data <- x[setdiff(names(ref),"hash")]
  checks[[tag]] <- compare_tables(data,ref[names(data)],tag,numeric_fields=tag,atol=1e-8)
}
keys <- c("chrom","start","end","id","panel")
for (tag in c("P20_IP","P7_IP","P7_input","P21_IP","P21_input")) {
  values <- read_parquet(file.path(retained,paste0("control_",tag,".parquet")))
  checks[[tag]] <- compare_tables(y[c(keys,tag)],values,tag,numeric_fields=tag,atol=1e-13)
}
for (file in c("reference_sources.tsv","independent_qc.tsv","reference_signal.tsv.gz","independent_measurements.tsv.gz")) {
  current <- read_tsv(file.path(tables,file))
  prior <- read_tsv(file.path(original,file))
  fields <- setdiff(names(current),c(keys,"cre","artifact","clean"))
  decimal <- if (file=="reference_sources.tsv") "maximum_error" else if (file=="independent_qc.tsv") character() else fields
  checks[[file]] <- compare_tables(current,prior[names(current)],file,numeric_fields=decimal,
                                  atol=if (startsWith(file,"reference")) 1e-8 else 1e-12)
}
grid <- subset(x,panel!="previous")
paired <- merge(grid[c(keys,"d14")],y[c(keys,"P20_IP")],by=keys)
stopifnot(nrow(paired)==nrow(grid),all(abs(paired$d14-paired$P20_IP)<=1e-7+1e-6*abs(paired$d14)))
cat(nrow(paired),"same positions checked by both approaches, largest difference",
    max(abs(paired$d14-paired$P20_IP)),"\n")
save_comparison(do.call(rbind,checks),"verification/external/47abc.tsv")
