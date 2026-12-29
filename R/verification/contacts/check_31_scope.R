# Rscript verification/contacts/check_31_scope.R
# Read-only source and header review. The later supplement files may differ
# from the frozen identity list. The historical PDFs and run data stay separate.
suppressPackageStartupMessages({
    library(data.table)
    library(jsonlite)
    library(xml2)
    library(digest)
})
paper <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/paper")
supplement <- file.path(paper, "Supplementary")
prior <- "../reviews/paper_supplement"
patterns <- paste(c("label[-_ ]shuffle", "ls_test", "rhyper", "randomizeRegions", "crosswisePermTest",
                    "resampleRegions", "regioneR", "workdir/overlap", "log2OR", "p_perm", "perm_p",
                    "n_perm", "\\bpermut\\w*", "[.]shuffle[(]", "S1_overlap_cmpt"), collapse = "|")
paths <- list.files(supplement, recursive = TRUE, full.names = TRUE,
                    pattern = "[.](r|py|ipynb|sh|md|tsv|csv)$", ignore.case = TRUE)
read_lines <- function(path, n = -1L) {
    x <- readLines(path, n = n, warn = FALSE)
    if (!length(x)) return("")
    paste0(paste(x, collapse = "\n"), "\n")
}
catalogue <- rbindlist(lapply(paths, function(file) {
    ext <- tolower(tools::file_ext(file))
    if (ext == "ipynb") {
        cells <- fromJSON(file, simplifyVector = FALSE)$cells
        text <- paste(vapply(cells, function(x) paste0(x$source, collapse = ""), character(1)), collapse = "\n")
        scope <- "cell source"
    } else if (ext %in% c("tsv", "csv")) {
        text <- read_lines(file, 1L)
        scope <- "header"
    } else {
        text <- read_lines(file)
        scope <- "full"
    }
    matches <- regmatches(text, gregexpr(patterns, text, ignore.case = TRUE, perl = TRUE))[[1L]]
    data.table(path = substring(file, nchar(paper) + 2L), scope, matches = paste(sort(unique(matches), method = "radix"), collapse = ", "),
               scanned_text_sha256 = digest(text, algo = "sha256", serialize = FALSE))
}))
old <- fread(file.path(prior, "scope.tsv"), na.strings = "NA")
compared <- merge(old, catalogue, by = "path", suffixes = c("_prior", "_now"), all = TRUE)
compared[, status := fcase(is.na(scope_prior), "new", is.na(scope_now), "missing",
    scanned_text_sha256_prior != scanned_text_sha256_now, "changed", default = "identical")]
fwrite(compared, "verification/contacts/31_supplement_scope.tsv", sep = "\t")
print(compared[, .N, by = status])
print(compared[matches_now != "" & status != "identical", .(path, matches_now)])
# Inspect methods statements independently, then compare source hashes
# across the original, corrected and current copies.
doc <- file.path(paper, "METHODS_hic_analysis.docx")
connection <- unz(doc, "word/document.xml", open = "rb")
body <- xml_ns_strip(read_xml(connection))
close(connection)
paragraphs <- xml_text(xml_find_all(body, ".//*[local-name()='p']"))
for (label in c("Fig1_P13_K27me3/K27ac_in_cmpt", "Welch two-sample t-test", "permutation")) {
    cat(label, "matches in current Methods:", sum(grepl(label, paragraphs, fixed = TRUE)), "\n")
}
inputs <- unique(rbindlist(lapply(c("scope_inputs.tsv", "scope_inputs_initial.tsv", "inputs.tsv", "stage_inputs.tsv"),
    function(file) fread(file.path(prior, file))[, .(path, sha256)])))
inputs[, present := file.exists(path)]
inputs[present == TRUE, current := vapply(path, function(p) digest(file = p, algo = "sha256"), character(1))]
inputs[, status := fcase(!present, "missing", sha256 == current, "identical", default = "changed")]
print(inputs[, .N, by = status])
fwrite(inputs, "verification/contacts/31_supplement_hashes.tsv", sep = "\t", na = "NA")
