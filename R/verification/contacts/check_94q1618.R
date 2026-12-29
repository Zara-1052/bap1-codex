# Rscript verification/contacts/check_94q1618.R
# Exact path, checksum, file structure and release checks.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
source("shared/formats.R")
audit <- "../reviews/opus_audit"
doc <- file.path(audit, "docfix/verify")
read_new <- function(f) fread(file.path("94_claims/tables/records", f))
links <- function(f) fread(file.path("94_claims/tables/links", f))
checks <- list()
initial <- rbindlist(list(links("initial_links.tsv")[, .(file, line, target, status)], links("named_paths.tsv")))
setnames(initial, "file", "doc")
checks$initial <- check_columns(initial, fread(file.path(audit, "factcheck/links.tsv")), "initial links and paths")
second <- links("reviewer_links.tsv")
stopifnot(second[status == "ok", .N] == 130, second[status == "external", .N] == 5)
scripts <- links("script_locations.tsv")
stopifnot(!anyNA(scripts$resolved), scripts[first_search == FALSE, target] == "code/align_me3.py")
revised <- links("revised_links.tsv")
checks$revised <- check_columns(revised, fread(file.path(doc, "results/links.tsv")), "docfix hyperlinks")
own <- links("verification_links.tsv")
own[, file := basename(file)]
checks$own <- check_columns(own, fread(file.path(doc, "results/links_self.tsv")), "verifier hyperlinks")
final <- links("last_links.tsv")
reports <- readLines(file.path(audit, "final_factcheck/logs/check_links.log"))
checks$final <- check_columns(final[status != "external", .(n = .N, bad = sum(status != "ok")), by = file],
   data.frame(file = sub(" .*", "", reports), n = as.integer(sub(" links.*", "", sub("^.*md ", "", reports))),
              bad = ifelse(endsWith(reports, "bad: []"), 0, NA)), "final links", "file")

# Compare the edit locations from a line-by-line reconstruction with
# the verifier's independent difflib output and a read-only Git diff.
changes <- read_new("edited_lines.tsv")
stats <- git_read(c("diff", "--numstat", original_version("f00e3b7"), original_version("0de7162"),
                  "--", unique(changes$file)))
expected <- read.table(text = stats, sep = "\t", col.names = c("inserted", "removed", "file"))
checks$edits <- check_columns(changes[, .(inserted = sum(marker == "+"), removed = sum(marker == "-")), by = file],
                               expected, "edited file sizes", "file")
log <- readLines(file.path(doc, "logs/check_manifests.log"))
manifest <- read_new("manifest_shapes.tsv")[prefix == "0de7162"]
for (i in seq_len(nrow(manifest))) {
  m <- manifest[i]
  line <- log[match(m$file, log) + 1L]
  expected <- sprintf("  header fields %d; rows %d; CR bytes %d; final newline True; non-UTF8 none; rows with wrong field count none; rows with an empty field none", m$fields, m$records, m$CR_bytes)
  stopifnot(identical(line, expected), m$final_newline, m$empty == 0L)
}
locations <- changes[startsWith(file, "manifests/") & marker == "+"]
checks$locations <- check_columns(locations[, .(file, line = revised)],
    data.table(file = rep(c("manifests/inputs.tsv", "manifests/retained_files.tsv"), c(4,2)),
               line = c(142:145, 100L, 102L)), "revised manifest lines")
for (label in locations$first_field) stopifnot(any(grepl(label, log, fixed = TRUE)))
releases <- read_new("fragment_versions.tsv")
for (name in c("full", "earlier")) {
  label <- if (name == "full") "fullpair" else "halfpair_superseded"
  ref <- read.table(file.path(audit, "fix_rerun/results", paste0("md5_", label, "_fragments.txt")),
                   col.names = c("md5", "file"))
  selected <- releases[release == name]
  schema <- if (name == "full") "ch,left,span,mapq,tlen_pos" else "ch,left,span,mapq"
  stopifnot(nrow(selected) == 32L, all(selected$columns == schema))
  checks[[name]] <- check_columns(selected, ref, paste(label, "hashes"), "file")
}
prior <- readLines(file.path(doc, "logs/check_named_paths.log"))
entries <- strsplit(grep("^(OK|MISSING)\t", prior, value = TRUE), "\t", fixed = TRUE)
previous <- rbindlist(lapply(entries, function(x) data.table(path = x[2], old = x[1] == "OK", original_size = x[3])))
lookup <- merge(read_new("named_inputs.tsv"), previous, by = "path", all = TRUE)
stopifnot(!anyNA(lookup$exists), sum(is.na(lookup$old)) == 1L,
          endsWith(lookup[is.na(old), path], "/README.txt"))
lookup[, matched := old == exists]
lookup[!is.na(prior_files), matched := matched & original_size == paste("halfpair files:", prior_files)]
lookup[, changed_size := exists & is.na(prior_files) & !is.na(old) & original_size != size]
print(lookup[!matched | changed_size])
stopifnot(nrow(lookup[matched == FALSE]) == 1L, endsWith(lookup[matched == FALSE, path], "code_main/fragments_fixed"))
write_precise(lookup, "verification/contacts/94q18_paths.tsv")
igg <- read_new("IgG_md5.tsv")
stopifnot(igg[original_label == "ctrl", unique(md5)] == "a803d4e2b49b59c43e864af04b767dc0",
          igg[original_label == "mut", unique(md5)] == "84c59a53b55cc07c278adf44f003e015")
# Confirm software loaded in this calculation and record differences
# from the stated interpreter or package versions without installing anything.
metadata <- reticulate::import("importlib.metadata", convert = TRUE)
versions <- c(Python = reticulate::py_eval("__import__('platform').python_version()"),
   vapply(c("numpy","pandas","pyarrow","scipy","statsmodels","matplotlib","bioframe","pyBigWig"),
          function(x) metadata$version(x), ""))
mariner <- file.path(Sys.getenv("BAP1_WORK", "/data2/codex/work"), "environments/mariner_env/bin")
samtools <- system2(file.path(mariner, "samtools"), "--version", stdout = TRUE)
bowtie <- system2(file.path(mariner, "bowtie2"), "--version", stdout = TRUE)
versions <- c(versions, samtools = sub("^samtools ", "", samtools[1]), bowtie2 = sub("^.* version ", "", bowtie[1]))
expected <- c("3.12.16", "2.3.5", "2.3.3", "20.0.0", "1.18.1", "0.15.0", "3.11.2", "0.8.0", "0.3.30", "1.22", "2.5.4")
checks$software <- check_columns(data.frame(version = unname(versions)), data.frame(version = expected), "software versions")
write_precise(data.frame(software = names(versions), installed = unname(versions), expected),
              "verification/contacts/94q18_software.tsv")
write_comparisons(checks, "94q1618.tsv")
