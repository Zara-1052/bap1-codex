# Rscript verification/contacts/replay_38m_portable.R
# Run the historical portable checker in a private copy, without exposing
# external input directories to the script as relative paths. Its numerical
# operations are independently implemented in check_38m34.R.
source("shared/formats.R")
source("verification/contacts/compare.R")
relative <- "reviews/synthesis_gene_check"
old <- file.path("..", relative)
scratch <- file.path(tempdir(), "readback", "research")
target <- file.path(scratch, relative)
dir.create(target, recursive = TRUE)
stopifnot(all(file.copy(file.path(old, c("code", "results")), target, recursive = TRUE)))
sources <- fread("verification/contacts/38m_original_inputs.tsv")
for (id in sources$path) {
    destination <- file.path(scratch, id)
    if (file.exists(destination)) next
    dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(file.path("..", id), destination))
}
paths <- list()
for (doc in list.files(old, pattern = "\\.md$", full.names = TRUE)) {
    text <- paste(readLines(doc), collapse = "\n")
    href <- regmatches(text, gregexpr("(?<=\\]\\()[^)]+(?=\\))", text, perl = TRUE))[[1]]
    files <- file.path(dirname(doc), sub("#.*", "", href))
    paths[[doc]] <- data.table(document = basename(doc), link = href, exists = file.exists(files))
}
links <- rbindlist(paths)
stopifnot(all(links$exists))
fwrite(links, "verification/contacts/38m_original_links.tsv", sep = "\t")
print(links[, .N, by = document])
cat("Private copy bytes", sum(file.size(list.files(scratch, recursive = TRUE, full.names = TRUE))), "\n")
recheck <- function() {
    here <- setwd(scratch)
    on.exit(setwd(here))
    status <- system2(Sys.getenv("RETICULATE_PYTHON"), c("-I", "-B", file.path(target, "code/verify.py")))
    stopifnot(status == 0L)
}
recheck()
