# Check the raw estimates as read, including all float32 and missing cells.
source("verification/core/compare.R")
source("shared/formats.R")
compare_windows <- function(tables, retained, panel, windows) {
  requests <- read_parquet(file.path(retained,"requests.parquet"))
  checks <- list()
  for (win in windows) {
    x <- readRDS(file.path(tables, paste0(win, ".rds")))
    ref <- read_parquet(file.path(retained, paste0(win, ".parquet")))
    key <- paste(panel, win, sep = "_")
    checks[[paste0(key,"_requests")]] <- compare_tables(x[names(requests)],
        requests[requests$window == win, ], paste0(key,"_requests"))
    checks[[key]] <- compare_tables(x, ref, key)
    cat(key, nrow(x), ncol(x), "fields,", sum(x$ncg), "common CpG-window pairs\n")
  }
  do.call(rbind, checks)
}
