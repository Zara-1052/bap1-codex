# Rscript verification/contacts/check_39_sources.R
# Verify all file identities recorded for the partner review, not only
# the inputs that travel in the research tree. Read source text and
# syntax only. No original results are opened for writing.
source("shared/formats.R")
source("verification/contacts/compare.R")
base <- normalizePath("../reviews/synthesis_partner_check")
roots <- c(research = normalizePath(".."), work = Sys.getenv("WORK", "/data2/codex/work"),
           repos = Sys.getenv("REPOS", "/data2/codex/repos"),
           cool = file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool"))
registered <- list.files(file.path(base, "results"), pattern = "_inputs.tsv$", full.names = TRUE)
inputs <- unique(rbindlist(lapply(registered, fread)))
stopifnot(!anyDuplicated(inputs, by = c("root", "path")))
paths <- file.path(roots[inputs$root], inputs$path)
hash <- function(path) strsplit(system2("sha256sum", shQuote(path), stdout = TRUE), " ")[[1]][1]
inputs[, observed_bytes := file.size(paths)]
inputs[, observed_sha := vapply(paths, hash, "")]
inputs[, checked := bytes == observed_bytes & observed_sha == sha256]
print(inputs[, .(n = .N, matched = sum(checked)), by = root])
fwrite(inputs, "verification/contacts/39_partner_sources.tsv", sep = "\t")
stopifnot(all(inputs$checked), inputs[root == "research", .N] == 18L)
# Preserve both historical source snapshots. Sampling used the first
# version of the metric helper but not its failing cutoff comparison.
runs <- c("portable", "contacts", "dna", "pairs", "sampling", "rerank", "rerank_chromosomes")
source_rows <- list()
for (tag in runs) {
    log <- readLines(file.path(base, "logs", paste0(tag, ".log")))
    stopifnot(startsWith(tail(log, 1L), "exit=0"))
    signatures <- grep("^[a-f0-9]{64}  code/", log, value = TRUE)
    for (signature in signatures) {
        file <- substring(signature, 67L)
        if (tag == "sampling" && file == "code/metrics.py") file <- "logs/metrics_direct.py.txt"
        observed <- hash(file.path(base, file))
        source_rows[[paste(tag, file)]] <- data.table(log = tag, file, sha256 = substr(signature, 1L, 64L),
                                                       observed, matched = observed == substr(signature, 1L, 64L))
    }
}
versions <- rbindlist(source_rows)
fwrite(versions, "verification/contacts/39_partner_versions.tsv", sep = "\t")
stopifnot(all(versions$matched))
# Syntax checks are isolated from the numerical evidence.
ast <- reticulate::import("ast", convert = FALSE)
programs <- list.files(file.path(base, "code"), pattern = "\\.py$", full.names = TRUE)
for (path in programs) ast$parse(paste(readLines(path), collapse = "\n"))
stopifnot(system2("bash", c("-n", shQuote(file.path(base, "code/run.sh")))) == 0L)
links <- list()
for (path in list.files(base, pattern = "\\.md$", full.names = TRUE)) {
    content <- paste(readLines(path), collapse = "\n")
    href <- regmatches(content, gregexpr("(?<=\\]\\()[^)]+(?=\\))", content, perl = TRUE))[[1]]
    expanded <- normalizePath(file.path(base, href), mustWork = FALSE)
    links[[path]] <- data.table(document = basename(path), href, exists = file.exists(expanded),
        local = startsWith(expanded, paste0(roots["research"], "/")))
}
links <- rbindlist(links)
fwrite(links, "verification/contacts/39_partner_links.tsv", sep = "\t")
stopifnot(all(links$exists), all(links$local))
cat("Checked", length(programs), "programs,", nrow(versions), "logged signatures and", nrow(links), "links\n")
