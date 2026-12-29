# Rscript verification/contacts/check_66n2.R
# All labels, query intervals, row multiplicities and widths are exact.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "66_noncg/fragments"
prior <- "/data2/codex/work/retained/noncg/frag_counts"
data <- readRDS(file.path(out,"queries.rds"))
checks <- list(check_columns(fread(file.path(out,"metadata.tsv")),fread(file.path(prior,"meta.tsv")),"labels"))
for (ch in names(data$intervals)) {
    item <- data$intervals[[ch]]
    checks[[ch]] <- check_columns(item$membership$historical,read_parquet(file.path(prior,paste0(ch,".parquet"))),ch)
    for (m in item$membership) {
        stopifnot(all(item$coordinates$start[m$index] == m$start),all(item$coordinates$end[m$index] == m$end))
    }
}
write_comparisons(checks,"66n2.tsv")
