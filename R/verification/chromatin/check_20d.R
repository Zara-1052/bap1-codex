# Rscript verification/chromatin/check_20d.R from research/R
# Exact coordinate order and multiplicities and all six by three count columns.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
fr <- "../investigations/fragments/results"
path <- "20_fragments/tables/site_counts"
libraries <- fread(file.path(path, "libraries.tsv"))
sites <- readRDS(file.path(path, "panels.rds"))$sites
assays <- unique(libraries$assay)
if (nzchar(Sys.getenv("BAP1_COUNT_ASSAY"))) assays <- Sys.getenv("BAP1_COUNT_ASSAY")
for (tag in assays) {
  meta <- libraries[assay == tag]
  totals <- rbindlist(lapply(file.path(path, paste0(meta$sample, ".tsv")), fread))
  m <- merge(meta, totals, by = "sample")
  m[, c("public_name","run_accession","collection_date") := list(sample,run,collection)]
  m[, c("collection","run") := NULL]
  original <- fread(file.path(fr, paste0(tag,"_libraries.tsv")))
  compare_tables(paste0("20d_",tag,"_libraries"), m, original[, !"src"][, !"digest"], "sample")
  checks <- rbindlist(lapply(meta$sample, function(k) {
    values <- readRDS(file.path(path, paste0(k, ".rds")))
    expected <- read_parquet(file.path(work, "retained/fragments/counts", paste0(k, ".parquet")))
    stopifnot(nrow(values) == nrow(expected), nrow(expected) == nrow(sites),
              identical(colnames(values), setdiff(names(expected),names(sites))))
    for (field in names(sites)) {
      if (!all(sites[[field]] == expected[[field]])) stop("Key mismatch in ", k, " ", field)
    }
    errors <- vapply(colnames(values), function(field) {
      delta <- values[,field] - expected[[field]]
      if (any(delta != 0L)) {
        i <- which(delta != 0L)[1L]
        print(sites[i])
        stop(field, " differs by ", delta[i], " in ", k)
      }
      sum(delta != 0L)
    }, numeric(1))
    cat(k, nrow(values), "sites,", length(values), "counts, all exact\n")
    data.table(sample = k, field = names(errors), n = nrow(values), different = errors)
  }))
  fwrite(checks, file.path("verification/chromatin", paste0("20d_",tag,"_counts.tsv")), sep = "\t")
}
