# Rscript verification/chromatin/check_staging.R from research/R
# Synthetic receipt integrity only. No read or alignment is claimed here.
# The original staging test intentionally unlinked files in both orders.
# This check uses immutable snapshots and performs no deletion.
library(jsonlite)
library(digest)
engine <- "../investigations/fragments/align.py"
registered <- fromJSON("../investigations/masking/results/full/implementation.json")
stopifnot(digest(engine, file = TRUE, algo = "sha256") == registered$engine)
raw_hash <- function(x) digest(x, algo = "sha256", serialize = FALSE)
fixture <- c("0001.trim1.fq.gz","0001.trim2.fq.gz","fastp.json","fastp.html")
original <- setNames(lapply(paste("staging test", fixture), charToRaw), fixture)
mate_hashes <- vapply(original[1:2], raw_hash, character(1))
accept_stage <- function(snapshot, expected) {
  if (!identical(vapply(snapshot[names(expected)], raw_hash, character(1)), expected))
    stop("Mate content changed")
  TRUE
}
staged <- original
stopifnot(accept_stage(staged, mate_hashes), accept_stage(staged, mate_hashes))
different <- staged
different[[1L]] <- charToRaw("fail if consumed")
rejection <- tryCatch(accept_stage(different, mate_hashes), error = conditionMessage)
stopifnot(identical(rejection, "Mate content changed"), identical(original, staged))
cat(rejection, "and was rejected. The unchanged version passes repeated reads.\n")
source_counts <- data.frame(ch = 1L, left = 3000200L, span = 105L, mapq = 36L, fwd_r1 = 0L)
stopifnot(nrow(source_counts) == 1L, sum(source_counts$mapq >= 30L) == 1L)
cat("Synthetic count and staging identity checks only. Link behavior and cleanup untested.\n")
