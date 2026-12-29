# 94_claims/section_94q15_source_counts.R
# What do the counts of sources, controls and sub-threshold gains actually measure?
# Unit    One primary peak, track, matrix header or independent source record
# Inputs  29r18 change and endpoint tests, 92r5 matrix headers, original records at 37c62a1
# Outputs 94_claims/tables/records/ with the two denominators and source status at the first review
# From research/R on EC2 run   Rscript 94_claims/section_94q15_source_counts.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
source("shared/precision.R")
out <- "94_claims/tables/records"
versions <- read.delim(file.path(out, "versions.tsv"))
freeze <- versions$prefix[versions$step == "freeze"]
review <- versions$prefix[versions$step == "verifier"]
track_table <- read.delim("92_provenance/tables/read_scope/track_checks.tsv")
header <- read.delim("92_provenance/tables/read_scope/matrix_columns.tsv")
windows <- as.data.frame(readRDS("29_raw/tables/precision/raw_adult_site_map30.rds"))

# 94q15.1  A supported increase need not be below a benchmark
# The report collapsed two tests into one count. Keep the FDR test
# for a change and the separate FDR test at the endpoint side by side.
primary <- windows %>% filter(primary) %>% select(landmark, chrom, start, end, gain, below, above,
  uncertain, untested, new_site, FDR, logFC, level, endpoint_fdr, cutoff) %>%
  mutate(gain_and_low = gain & below)
stopifnot(!anyDuplicated(primary$landmark),
          all(primary$below + primary$above + primary$uncertain + primary$untested == 1L))
print(with(primary, c(primary = nrow(primary), gain = sum(gain), gain_and_low = sum(gain_and_low),
                      gain_new_peak = sum(gain & new_site))))
write_precise(primary, file.path(out, "change_and_endpoint.tsv.gz"))

# 94q15.2  Which H2AK119ub heatmaps contain controls 5 and 6?
# The earlier check took the first compressed matrix in each comparably
# named directory. Retain its two printed endpoints and the actual labels.
heatmaps <- header %>% mutate(folder = basename(dirname(file))) %>%
  filter(grepl("h2ak119ub", folder, ignore.case = TRUE)) %>%
  group_by(folder) %>% filter(file == sort(unique(file), method = "radix")[1]) %>%
  arrange(column, .by_group = TRUE) %>% summarise(n = n(), first = first(label), last = last(label),
    includes5 = any(grepl("Ctrl5", label)), includes6 = any(grepl("Ctrl6", label)),
    labels = paste(label, collapse = ","), .groups = "drop")
print(select(heatmaps, folder, n, includes5, includes6))
# The historical MD5 probe used Ctrl5ab and three hyphenated copies.
copies <- track_table %>% filter(number %in% 5:6, file != "H2AK119ubCtrl5-ab.bw") %>%
  select(file, sample, path, ending, same_as_original)
copies$md5 <- unname(tools::md5sum(copies$path))
print(select(copies, file, md5))
write_review(heatmaps, file.path(out, "heatmaps.tsv"))
write_review(copies, file.path(out, "track_copies.tsv"))

# 94q15.3  Count full-text tags separately from distinct papers
# A report can refer to one source several times. Keep the earlier name
# query and the broader heading query alongside the unique PubMed IDs.
note <- archive_lines(review, "literature/opus_novelty.md")
tagged <- which(grepl("[F]", note, fixed = TRUE) & !startsWith(note, "- [F] means"))
label_pattern <- "(*UCP)Lov\\w+|Egan|Reske|Parmar|Fursova|Kolovos|Conway|Campagne|Wang|Kang"
authors <- regmatches(note[tagged], gregexpr(label_pattern, note[tagged], perl = TRUE))
name_rows <- bind_rows(lapply(seq_along(tagged), function(i) {
  line <- tagged[i]
  if (!length(authors[[i]])) return(NULL)
  names <- if (grepl("Kolovos reports", note[line], fixed = TRUE)) authors[[i]] else authors[[i]][1]
  data.frame(line, first_author = names)
}))
headings <- function(pattern) {
  hits <- regmatches(note, gregexpr(pattern, note, perl = TRUE))
  sub("^(?:\\*\\*|- )([A-Z][\\p{L}0-9_]+).*", "\\1", unlist(hits), perl = TRUE)
}
tokens <- sort(unique(c(headings("\\*\\*[A-Z][\\p{L}0-9_]+[^*]*?\\[F\\]"),
                        headings("- [A-Z][\\p{L}0-9_]+ [^\\n]*?\\[F\\]"))))
ids <- tagged[grepl("PMID [0-9]+", note[tagged])]
papers <- data.frame(line = ids, PMID = sub("^.*PMID ([0-9]+).*$", "\\1", note[ids])) %>%
  left_join(name_rows, by = "line", relationship = "one-to-one")
print(papers)
tag_counts <- data.frame(tagged_lines = length(tagged),
     tags = sum(lengths(regmatches(note[tagged], gregexpr("[F]", note[tagged], fixed = TRUE)))),
     names = n_distinct(name_rows$first_author), heading_tokens = length(tokens), papers = n_distinct(papers$PMID))
print(tag_counts)
write_review(name_rows, file.path(out, "tagged_sources.tsv"))
write_review(data.frame(token = tokens), file.path(out, "heading_tokens.tsv"))
write_review(papers, file.path(out, "full_text_papers.tsv"))
write_review(tag_counts, file.path(out, "full_text_counts.tsv"))

# 94q15.4  Trace withdrawn interpretations without treating a later note
# as evidence that a biological measurement was repeated.
register <- archive_lines(review, "memory/hypotheses.md")
advice <- archive_lines(review, "reviews/opus_fable/README.md")
advice_rows <- grep("^\\| [0-9]+ \\|", advice)
number <- as.integer(sub("^\\| ([0-9]+) .*", "\\1", advice[advice_rows]))
stopifnot(!anyDuplicated(number))
withdrawn <- c("Correction to the H3K27me3 reading (13:51 UTC",
               "Revision of O5 and of the signal-versus-background crux", "Superseded wording")
references <- bind_rows(lapply(withdrawn, function(term) {
  lines <- grep(term, register, fixed = TRUE)
  data.frame(term, line = lines, text = register[lines])
}))
print(select(references, term, line))
write_review(references, file.path(out, "withdrawal_lines.tsv"))
write_review(data.frame(number, line = advice_rows), file.path(out, "review_entries.tsv"))

# The original file counts used only these named roots and the frozen
# revisions. They cannot establish whether an external communication occurred.
changes <- git_read(c("diff", "--numstat", original_version("d125803"), original_version(freeze),
  "--", "STATUS.md", "CONTINUATION.md", "FINDINGS.md", "memory/", "README.md", "literature/README.md"))
difference <- read.table(text = changes, sep = "\t", col.names = c("added", "removed", "path"))
tree <- git_read(c("ls-tree", "-r", "--name-only", original_version(review)))
folder <- "investigations/ub_composition"
readmes <- grep("^investigations/ub_composition/[^/]+/README[.]md$", tree, value = TRUE)
delegated <- vapply(readmes, function(f) {
  opening <- substr(paste(archive_lines(review, f), collapse = "\n"), 1, 600)
  grepl("Delegated", opening, fixed = TRUE)
}, TRUE)
# The verification folder was counted independently of its name in the opening.
directories <- unique(dirname(tree))
verification <- file.path(folder, "verify")
other <- unique(sub("^(reviews/opus_[^/]+)/.*", "\\1", grep("^reviews/opus_[^/]+/", tree, value = TRUE)))
other <- setdiff(other, c("reviews/opus_audit", "reviews/opus_fable"))
listed <- unique(c(dirname(readmes[delegated]), intersect(verification, directories), other))
files <- grep("^manifests/[^/]+[.]tsv$", tree, value = TRUE)
manifest <- data.frame(file = files, has_IgG = vapply(files, function(f) {
  any(grepl("IgG_aligned|pearson_corr", archive_lines(review, f)))
}, TRUE))
print(difference)
print(listed)
write_review(difference, file.path(out, "changed_records.tsv"))
write_review(data.frame(path = listed), file.path(out, "review_folders.tsv"))
write_review(manifest, file.path(out, "IgG_in_manifests.tsv"))
cat("Saved original source, roster and endpoint checks in", out, "\n")
