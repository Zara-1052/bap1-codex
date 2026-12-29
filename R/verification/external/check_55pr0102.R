# Rscript verification/external/check_55pr0102.R
# Compare all eligible starts, 64 pool measurements, nine continuous
# columns and four chromatin flags against the isolated replay.
# Transform logs allow 1e-13. Other inputs and bin/case decisions
# must match exactly, including zero weights and the order of rows.
source("verification/core/compare.R")
source("shared/formats.R")
source("55_pool_review/pool_assignments.R")
legacy <- "verification/external/iterations/55pr"
data.table::setDTthreads(1L)
checks <- list()
for (chr in autosomes) {
  grid <- readRDS(grid_file(chr))
  ref <- read_npz(file.path(legacy,paste0("grid_",chr,".npz")))
  stopifnot(all(grid$chrom==chr),!anyDuplicated(grid$start))
  x <- as.data.frame(lapply(grid[ref$columns],as.numeric))
  y <- setNames(as.data.frame(ref$values),ref$columns)
  checks[[chr]] <- compare_tables(x,y,chr,numeric_fields=grep("^log_",ref$columns,value=TRUE),atol=1e-13)
  cat(chr,nrow(x),"grid rows\n")
}
save_comparison(dplyr::bind_rows(checks),"verification/external/55pr01.tsv")
results <- list()
for (file in list.files("55_pool_review/binned",pattern="[.]rds$",full.names=TRUE)) {
  name <- sub("[.]rds$","",basename(file))
  x <- readRDS(file)
  y <- read_npz(file.path(legacy,paste0(name,".npz")))
  stopifnot(setequal(names(x),names(y)))
  for (field in names(x)) {
    a <- as.vector(x[[field]])
    b <- as.vector(y[[field]])
    stopifnot(length(a)==length(b),!anyNA(a),!anyNA(b))
    error <- which(a!=b)
    results[[paste(name,field)]] <- data.frame(name,field,n=length(a),changed=length(error),
          max_abs=max(abs(a-b)),at=error[1],value=a[error[1]],expected=b[error[1]])
  }
}
records <- dplyr::bind_rows(results)
print(aggregate(cbind(n,changed)~field,records,sum))
write_precise(records,"verification/external/55pr02.tsv")
stopifnot(nrow(records)==64L*5L,sum(records$changed)==0L)
