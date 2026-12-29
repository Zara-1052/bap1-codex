# 37_nuclear/section_37a2_inventory.R
# Which public workbooks and samples supplied the external comparisons?
# Unit  one retained file or workbook sheet, before selecting a panel
# Inputs  37a series list, publisher HTML, PMC XML and cached GEO/ENA records
# Outputs  37_nuclear/tables/{nature,geo,supplements}_files.tsv, runs_sources.tsv,
#          mega_sheets.tsv and other_sheets.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37a2_inventory.R

suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
setDTthreads(1L)
root <- Sys.getenv("NUCLEAR_SOURCES", "/data2/codex/work/downloads/nuclear")
out <- "37_nuclear/tables"
publisher <- "https://www.nature.com/articles/s41556-026-02043-2"
pmc <- "https://pmc-oa-opendata.s3.amazonaws.com/"
ftp <- "https://ftp.ncbi.nlm.nih.gov/geo/series"
geo <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
ena <- "https://www.ebi.ac.uk/ena/portal/api/filereport"
series <- c("GSE339045", "GSE339012", "GSE339015", "GSE339018", "GSE339044", "GSE246785")
sources <- fread(file.path(out, "series_sources.tsv"))

# 37a2.1  Follow the publisher links and both PMC object lists -------------
record_files <- function(urls, files = basename(urls)) {
    paths <- file.path(root, files)
    stopifnot(all(file.exists(paths)))
    data.table(url = urls, name = files, size = file.size(paths),
               sha256 = vapply(paths, function(f) digest::digest(file = f, algo = "sha256"), ""))
}
html <- paste(readLines(file.path(root, "mega_landing.html"), warn = FALSE), collapse = "\n")
matches <- gregexpr("href=[\"']https://static-content.springer.com/esm/[^\"']+[.]xlsx", html)
links <- unique(sub("^href=[\"']", "", regmatches(html, matches)[[1L]]))
stopifnot(length(links) > 0, all(grepl("41556_2026_2043", links)))
nature <- rbind(record_files(publisher, "mega_landing.html"), record_files(links))
supplements <- rbindlist(lapply(c("PMC12091228", "PMC11059189"), function(key) {
    object <- paste0(key, ".xml")
    xml <- xml2::read_xml(file.path(root, object))
    keys <- xml2::xml_text(xml2::xml_find_all(xml, "//*[local-name()='Key']"))
    rbind(record_files(paste0(pmc, "?list-type=2&prefix=", key, "."), object),
          record_files(paste0(pmc, keys[endsWith(keys, ".xlsx")])))
}))

# 37a2.2  Record the exact text and run inventories before joining ---------
geo_files <- rbind(
    record_files(paste0(geo, "?acc=", series, "&targ=self&form=text&view=full"), paste0(series, ".txt")),
    record_files(sources[endsWith(name, ".txt"), source]),
    record_files(paste0(ftp, "/", substr(series[-1], 1, 6), "nnn/", series[-1], "/soft/", series[-1], "_family.soft.gz")))
runs <- rbindlist(lapply(c("GSE339012", "GSE339044", "GSE339018"), function(id) {
    lines <- readLines(file.path(root, paste0(id, ".txt")), warn = FALSE)
    project <- sub(".*bioproject/(PRJNA[0-9]+).*", "\\1", grep("BioProject: .*bioproject/PRJNA", lines, value = TRUE))
    fields <- c("run_accession", "sample_accession", "experiment_accession", "experiment_title", "library_layout",
                "fastq_ftp", "fastq_bytes", "fastq_md5", "read_count", "base_count")
    url <- paste0(ena, "?accession=", project, "&result=read_run&format=tsv&fields=", paste(fields, collapse = "%2C"))
    record_files(url, paste0(id, "_runs.tsv"))
}))
for (item in list(nature_files = nature, supplements_files = supplements, geo_files = geo_files, runs_sources = runs)) {
    print(item[, .(name, size)])
}
fwrite(nature, file.path(out, "nature_files.tsv"), sep = "\t")
fwrite(supplements, file.path(out, "supplements_files.tsv"), sep = "\t")
fwrite(geo_files, file.path(out, "geo_files.tsv"), sep = "\t")
fwrite(runs, file.path(out, "runs_sources.tsv"), sep = "\t")

# 37a2.3  Locate each figure by heading before reading numeric cells -------
# openpyxl decodes the first four rows and returns native cell values.
# Preserve the original string representation and its 500-character limit.
xlsx <- reticulate::import("openpyxl", convert = FALSE)
builtin <- reticulate::import_builtins(convert = FALSE)
sheet_headers <- function(file) {
    book <- xlsx$load_workbook(file.path(root, file), read_only = TRUE, data_only = TRUE)
    on.exit(book$close())
    labels <- unlist(reticulate::py_to_r(book$sheetnames))
    rbindlist(lapply(labels, function(label) {
        sheet <- book[[label]]
        cells <- sheet$iter_rows(max_row = 4L, max_col = 10L, values_only = TRUE)
        rows <- reticulate::iterate(cells, function(row) {
            values <- reticulate::iterate(row, function(cell) {
                if (inherits(cell, "python.builtin.NoneType")) return(NA_character_)
                substr(reticulate::py_to_r(builtin$str(cell)), 1L, 100L)
            }, simplify = TRUE)
            paste(values[!is.na(values)], collapse = " / ")
        }, simplify = TRUE)
        data.table(file = file, sheet = label, rows = reticulate::py_to_r(sheet$max_row),
                   cols = reticulate::py_to_r(sheet$max_column), first_rows = substr(paste(rows, collapse = " | "), 1L, 500L))
    }))
}
mega_sheets <- rbindlist(lapply(nature[endsWith(name, ".xlsx"), name], sheet_headers))
other_sheets <- rbindlist(lapply(supplements[endsWith(name, ".xlsx"), name], sheet_headers))
print(mega_sheets[sheet %in% c("Fig. 4e", "Fig. 4f", "Fig. 5j", "Extended Data Fig. 7e"), .(file, sheet, rows, cols)])
fwrite(mega_sheets, file.path(out, "mega_sheets.tsv"), sep = "\t")
fwrite(other_sheets, file.path(out, "other_sheets.tsv"), sep = "\t")
cat("Saved", nrow(mega_sheets) + nrow(other_sheets), "sheet records in", out, "\n")
