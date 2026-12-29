# Rscript verification/external/check_87t0102.R
# Require every recorded coordinate, sample, midpoint count and
# input identity exactly. Reconnect the earlier count audit by
# panel plus source index, then verify chromosome and center.
source("verification/core/compare.R")
source("87_activity_history/history_counts.R")
data.table::setDTthreads(1L)
prior <- "../reviews/opus_audit/astra_timing/results/counts"
review <- "../reviews/synthesis_activity/results"
source <- "../investigations/fragments/results"
checks <- read_tsv("../reviews/opus_audit/fix_rerun/results/fragments_validation.tsv")
current <- read_tsv(file.path(history_tables,"libraries.tsv"))
sites <- load_history("sites")
proper <- load_history("proper")
matrix <- load_history("matrix")
tests <- list()
tests$counts <- compare_tables(matrix,read_parquet(file.path(review,"matrix.parquet")),"recount")
tests$identities <- compare_tables(current,file.path(review,"libraries.tsv"),"metadata")
summary <- read_tsv(file.path(prior,"libraries.tsv"))
for (i in seq_len(nrow(current))) {
  s <- current[i, ]
  path <- file.path(history_work,s$fragment_file)
  if (s$age=="adult" || s$mark=="ac") {
    name <- if (s$age=="adult") paste0(s$run_accession,"_complete.json") else paste0(s$sample,"_bam.json")
    data <- jsonlite::read_json(file.path(source,name))
    stopifnot(data$sha256==s$sha256,data$accession==s$run_accession)
    labels <- c(data$label,data$name)
    stopifnot(s$sample %in% labels)
    file <- reticulate::import("pyarrow.parquet",convert=FALSE)$ParquetFile(path)
    stopifnot(reticulate::py_to_r(file$metadata$num_rows)==data$autosomes)
    file$close()
    if (s$mark=="ac") stopifnot(data$autosomes==summary$total_all[match(s$sample,summary$sample)])
  } else {
    j <- match(basename(path),checks$library)
    stopifnot(as.logical(checks$pass[j]),tools::md5sum(path)==checks$md5_new[j])
  }
}
ac <- current[current$mark=="ac", ]
j <- match(ac$sample,summary$sample)
stopifnot(all(summary$sha256[j]==ac$sha256),all(summary$total_unique[j]==ac$total))
for (tag in c("all","unique")) {
  expected <- read_tsv(file.path(prior,paste0("counts_",tag,".tsv.gz")))
  q <- if (tag=="all") proper else matrix
  id <- match(paste(expected$panel,expected$source_index),paste(sites$panel,sites$source_index))
  stopifnot(!anyNA(id),!anyDuplicated(id))
  tests[[tag]] <- compare_tables(q[id,names(expected)],expected,paste(tag,"Opus"))
}
cat(nrow(sites),"complete positions and",length(id),"prior shared sites,",length(id)*nrow(ac),"core values per filter\n")
save_comparison(do.call(rbind,tests),"verification/external/87t0102.tsv")
