# Rscript verification/chromatin/check_24am2.R from research/R
# Independently enumerate word-bounded suffix hits in all three source
# repositories. Only the available repository lists can be checked.
source("verification/chromatin/compare_tables.R")
out <- "24_consumers/tables/search/suffix"
src <- "../reviews/opus_audit/offset_consumers/results/search"
repos <- file.path("/data2/codex/repos", c("mariner_hi-c", "early-modality", "emseq-repo"))
types <- c("py", "R", "r", "Rmd", "sh", "sb", "smk", "ipynb", "yaml", "yml", "tsv", "json")
args <- c("--hidden", "--no-ignore", "--files-with-matches", "--threads=2",
          paste0("--glob=", shQuote(paste0("*.", types))), "--glob='!.git/**'", "--glob='!**/.git/**'",
          "--glob='!**/ALLCools/**'", shQuote("[.]bw\\b"), shQuote(repos))
paths <- system2("rg", args, stdout = TRUE)
stopifnot(is.null(attr(paths, "status")))
seen <- fread(file.path(out, "coverage.tsv"))
target <- readLines(file.path(src, "repo_candidates.txt"))
old <- readLines("24_consumers/tables/search/repo_candidates.txt")
other <- sub("^/data2/codex/", "", paths)
id <- unique(c(target, old, other))
control <- data.table(path = id, recorded = id %in% target, literal = id %in% old,
                      suffix = id %in% other, expanded = id %in% union(old, other))
compare_tables("24am2_suffix", seen, control, "path")
evidence <- fread(file.path(out, "added_paths.tsv"))
for (i in seq_len(nrow(evidence))) {
  numbers <- as.integer(strsplit(evidence$lines[i], ",", fixed = TRUE)[[1]])
  lines <- readLines(evidence$file[i], warn = FALSE)
  stopifnot(all(grepl("[.]bw([^a-zA-Z_0-9]|$)", lines[numbers])))
}
review <- fread(file.path(out, "launchers.tsv"))
stopifnot(setequal(review$documented_as, c("C09", "C24")),
          all(review$ctrl_and_mut == "H2AK119ub_ctrl_merged.bw|H2AK119ub_mut_merged.bw"),
          all(basename(review$candidate) == review$script))
tagged <- fread("24_consumers/tables/consumers.tsv")
stopifnot(all(tagged$file[match(review$documented_as, tagged$id)] == review$candidate))
cat(sum(seen$literal), "literal candidates,", sum(seen$recorded), "historical,",
    sum(seen$expanded), "expanded,", sum(seen$recorded & !seen$expanded), "lost\n")
print(evidence[, .N, by = .(recorded, disposition)])
cat("Two flagged launchers call the R scripts already associated with C09 and C24.\n")
