# Rscript verification/external/check_68e.R
# All file identities, sample-to-run assignments and archive sizes must
# agree with the retained metadata. No requests to external archives.
source("verification/core/compare.R")
source("68_nanopore/nano_inputs.R")
old <- "../investigations/nanopore/results"
ev <- list()
for (file in c("archive.tsv","archive_sources.tsv","source_files.tsv")) {
  ev[[file]] <- compare_tables(file.path(nano_tables,file),file.path(old,file),file)
}
label <- "supplement_tables.txt"
stopifnot(digest::digest(file=file.path(nano_tables,label),algo="sha256")==
            digest::digest(file=file.path(nano_downloads,label),algo="sha256"))
# The initial script asserted a count of twelve, before any archive
# header query. Retain and verify its failure separately from the release.
observed <- read_tsv(file.path(nano_tables,"archive_counts.tsv"))
before <- "../investigations/nanopore/provenance/initial/archive.py"
stopifnot(any(grepl("assert len(ids)==12",readLines(before),fixed=TRUE)))
problem <- tryCatch({stopifnot(observed$observed==12L);NULL},error=function(e) conditionMessage(e))
stopifnot(!is.null(problem),observed$mouse==8L,observed$commercial==5L,observed$observed==13L)
cat("Historical assumption failed as expected:",problem,"\n")
save_comparison(do.call(rbind,ev),"verification/external/68e.tsv")
