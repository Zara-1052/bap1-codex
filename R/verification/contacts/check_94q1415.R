# Rscript verification/contacts/check_94q1415.R
# Compare the log's numerical precision, every Hox RNA ID and all 4,752
# threshold decisions. Original XML files are used only to check the
# historical source counts. No article material is copied or downloaded.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
audit <- "../reviews/opus_audit/factcheck"
numbers <- function(file) fread(file.path("94_claims/tables/numbers", file))
records <- function(file) fread(file.path("94_claims/tables/records", file))
checks <- list()
logged <- readLines(file.path(audit, "logs/extra_checks.log"))
history <- readLines(file.path(audit, "verify/logs/v_process_checks.log"))
power <- numbers("assumed_power.tsv")
target <- grep("^power [0-9]", logged, value = TRUE)
expected <- data.table(target = as.numeric(sub(" n.*", "", sub("^power ", "", target))),
                       n = as.numeric(sub("^.* ", "", target)))
checks$power <- check_columns(power[, .(target, n = round(n, 2))], expected, "logged sample sizes", "target")
independent <- vapply(power$target, function(p) power.t.test(delta = .12, sd = .10, power = p,
    type = "two.sample", alternative = "two.sided", sig.level = .05, strict = TRUE, tol = 1e-10)$n, numeric(1))
stopifnot(max(abs(power$n - independent)) < 1e-8, all(power$previous_power < power$target),
          all(power$achieved >= power$target))
checks$fold <- check_columns(data.table(value = round(numbers("scale_ratios.tsv")$ratio, 4)),
                            data.table(value = c(1.1173, .8925)), "fold changes")
original <- fread("../investigations/rna/tables/salmon_adult_adjusted_genes.tsv")
reference <- original[grepl("^Hox[a-d][0-9]+$", gene_symbol)]
rna <- numbers("Hox_RNA.tsv")
checks$rna <- check_columns(rna, reference, "all Hox symbols", "gene_id", names(rna),
     tolerance = 1e-8, exact = c("chrom", "start", "end", "in_model"))
i <- grep("^gene_symbol +baseMean", logged)
reported <- read.table(text = logged[i + 0:2], header = TRUE)
checks$coding <- check_columns(rna[in_model == TRUE, .(gene_symbol, baseMean = round(baseMean, 6),
   log2FoldChange = round(log2FoldChange, 6), padj = round(padj, 6))], reported, "tested RNA", "gene_symbol")
previous <- fread("../investigations/ub_composition/specific/results/hox_by_date.tsv")
checks$regions <- check_columns(numbers("Hox_dates.tsv")[version == "earlier"],
  previous[region == "me3_peak_bins"], "Hox date effects", c("date", "cluster"), "excess_local250", tolerance = 1e-12)
start <- grep("^cluster ", logged)
regions <- read.table(text = logged[start + 1:4], col.names = c("cluster", "mean", "negative"))
checks$summary <- check_columns(numbers("Hox_surround.tsv")[version == "earlier",
   .(cluster, mean = round(mean, 3), negative)], regions, "Hox local summaries", "cluster")

# The original marker table retains eight significant decimals. Compare
# every logical decision without inferring them again from rounded scores.
input <- records("change_and_endpoint.tsv.gz")
sites <- fread("../investigations/polycomb/results/raw_adult_site_map30.tsv.gz")[primary == TRUE]
checks$sites <- check_columns(input, sites, "change and endpoint decisions", "landmark",
   c("chrom", "start", "end", "gain", "below", "above", "uncertain", "untested", "new_site"))
stopifnot(nrow(input) == 4752L, sum(input$gain) == 1897L, sum(input$gain_and_low) == 1685L)
checks$tracks <- check_columns(records("track_copies.tsv"),
   read.table(file.path(audit, "logs/track_md5_5_6.log"), col.names = c("md5", "file")),
   "plot track versions", "file")
rows <- grep("^[^ ]+ [0-9]+ H2AK119ubCtrl", logged, value = TRUE)
checks$headers <- check_columns(records("heatmaps.tsv"),
  read.table(text = rows, col.names = c("folder", "n", "first", "spacer", "last")),
  "matrix labels", "folder", c("n", "first", "last"))
reference <- grep("^[^ ]+[.]md [a-f0-9]{32}$", history, value = TRUE)
files <- sub(" .*", "", reference)
checks$versions <- check_columns(data.frame(file = files, md5 = vapply(files, function(f)
  unname(tools::md5sum(archive_copy("37c62a1", f))), "")),
  data.frame(file = files, md5 = sub("^.* ", "", reference)), "verifier file hashes", "file")
revisions <- records("changed_records.tsv")
stopifnot(nrow(revisions) == 4, sum(revisions$added) == 141, sum(revisions$removed) == 0)
for (i in seq_len(nrow(revisions))) {
  line <- grep(revisions$path[i], history, fixed = TRUE, value = TRUE)
  stopifnot(any(grepl(paste0("[|] +", revisions$added[i], " "), line)))
}
for (row in records("review_folders.tsv")$path)
  stopifnot(any(grepl(paste0("'", basename(row), "'"), history, fixed = TRUE)))
stopifnot(nrow(records("review_folders.tsv")) == 10L,
          !any(records("IgG_in_manifests.tsv")$has_IgG),
          identical(records("review_entries.tsv")$number, 1:8))
advice <- archive_lines("37c62a1", "reviews/opus_fable/README.md")
stopifnot(grepl("Slack correction sent at 12:51", advice[records("review_entries.tsv")[number == 5, line]], fixed = TRUE))
static <- c("OPUS_REPORT.md", "investigations/ub_composition/README.md",
            "investigations/ub_composition/REPRODUCE.md")
for (j in 1:3) {
  lines <- archive_lines("37c62a1", static[j])
  prefix <- c("report", "README", "REPRODUCE")[j]
  evidence <- grep(paste0("^", prefix, " l[.]"), history, value = TRUE)
  for (txt in evidence) {
    number <- as.integer(sub(":.*", "", sub("^.*? l[.]", "", txt, perl = TRUE)))
    excerpt <- sub("^[^:]*: ", "", txt)
    stopifnot(startsWith(lines[number], excerpt))
  }
}
# Recheck names and identifiers against the recorded article copies
# when available. The Parmar publisher XML has a DOI and no PMID.
xml_locator <- readLines(file.path(audit, "verify/code/v_process_checks.py"))
folder <- sub('^lit = Path\\("([^"]+)"\\)$', "\\1", grep("^lit = Path", xml_locator, value = TRUE))
paths <- list.files(folder, "[.]xml$", full.names = TRUE)
items <- records("full_text_papers.tsv")
stopifnot(nrow(items) == 10L, nrow(records("heading_tokens.tsv")) == 12L,
          records("full_text_counts.tsv")$tags == 17)
xml <- rbindlist(lapply(paths, function(p) {
  start <- readChar(p, nchars = min(10000L, file.size(p)), useBytes = TRUE)
  field <- function(tag) {
    pattern <- paste0("<article-id pub-id-type=\"", tag, "\">[^<]+")
    value <- regmatches(start, regexpr(pattern, start, perl = TRUE))
    if (length(value)) sub("^.*>", "", value) else NA_character_
  }
  data.table(file = basename(p), PMID = as.integer(field("pmid")), DOI = field("doi"),
       sha256 = digest::digest(file = p, algo = "sha256"))
}))
if (length(paths)) {
  stopifnot(nrow(xml) == 10L, setequal(na.omit(xml$PMID), items[first_author != "Parmar", PMID]),
            xml[file == "parmar.xml", DOI] == "10.1371/journal.pgen.1011843")
  write_precise(xml, "verification/contacts/94q15_xml.tsv")
} else {
  cat("Literature scratch unavailable. Saved metadata remain in 94q15_xml.tsv.\n")
  xml <- fread("verification/contacts/94q15_xml.tsv")
}
xml_line <- grep("^full-text XML", history, value = TRUE)
stopifnot(all(vapply(xml$file, function(x) grepl(x, xml_line, fixed = TRUE), TRUE)))
for (author in items$first_author)
  stopifnot(any(grepl(paste0("'", author, "'"), logged, fixed = TRUE)))
print(xml[, .(file, PMID, DOI)])
write_comparisons(checks, "94q1415.tsv")
