# 24_consumers/section_24am2_track_suffix.R
# Would screening for a .bw filename find the repository files missed by the recorded searches?
# Unit    one path in the three source repositories, preserving spaces
# Inputs  24al manual uses, 24am literal scan, the original 197 names, current repositories
# Outputs tables/search/suffix sensitivity and all code locations added by that rule
# From research/R in mariner_env run
# Rscript 24_consumers/section_24am2_track_suffix.R

library(data.table)
setDTthreads(1L)
source("24_consumers/readers.R")
base <- "/data2/codex"
repos <- file.path(base, "repos", c("early-modality", "mariner_hi-c", "emseq-repo"))
original <- "../reviews/opus_audit/offset_consumers/results/search"
before <- readLines(file.path(original, "repo_candidates.txt"))
literal <- readLines("24_consumers/tables/search/repo_candidates.txt")
manual <- fread("24_consumers/tables/consumers.tsv")
out <- "24_consumers/tables/search/suffix"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 1. Inspect one missing case. These archived names are available on
# this machine but do not match the explicit track patterns. Seeing a
# generic suffix motivated a broader, retrospective search.
missed <- setdiff(before, literal)
example <- file.path(base, missed[1])
print(missed[1])
print(grep("[.]bw\\b", readLines(example, warn = FALSE), perl = TRUE))

# 2. Apply the same extension and vendor limits to every repository.
# The word boundary rules out names that merely start with '.bw'.
# A file can write a signal or set a path without consuming a value.
extensions <- c("py", "R", "r", "Rmd", "sh", "sb", "smk", "ipynb", "yaml", "yml", "tsv", "json")
args <- c("-rIlE", "--exclude-dir=.git", paste0("--include=", shQuote(paste0("*.", extensions))),
          shQuote("[.]bw\\b"), shQuote(repos))
matches <- system2("grep", args, stdout = TRUE)
if (!is.null(attr(matches, "status"))) stop("Inspect repository scan")
suffix <- sub("^/data2/codex/", "", matches[!grepl("/ALLCools/", matches, fixed = TRUE)])
paths <- sort(unique(c(before, literal, suffix)), method = "radix")
membership <- data.table(path = paths, recorded = paths %in% before,
                         literal = paths %in% literal, suffix = paths %in% suffix)
membership[, expanded := literal | suffix]
print(membership[, .N, by = .(recorded, literal, suffix, expanded)])
fwrite(membership, file.path(out, "coverage.tsv"), sep = "\t")

# 3. Apply 24al's path-safe rules only after enumerating the whole set.
# Keep the line indices to inspect the use without copying source code.
added <- membership[expanded & !literal]
files <- file.path(base, added$path)
review <- classify_files(files, manual$file)
stopifnot(identical(review$file, files))
review[, recorded := added$recorded]
review[, lines := vapply(file, function(f) {
  hits <- grep("[.]bw\\b", readLines(f, warn = FALSE), perl = TRUE, useBytes = TRUE)
  paste(hits, collapse = ",")
}, "")]
print(review[, .N, by = .(recorded, disposition)])
print(review[disposition %in% c("in_consumers_tsv", "reads_lab_tracks_unlisted")])
fwrite(review, file.path(out, "added_paths.tsv"), sep = "\t", na = "NA")
cat(sum(membership$expanded), "candidates,",
    sum(membership$recorded & !membership$expanded), "recorded paths missed. Saved in", out, "\n")

# 4. Do any flagged laboratory paths name an additional numerical
# calculation? Inspect the actual call line in each job script. Match
# the R filename and both input aliases, without executing a launcher.
unlisted <- review[disposition == "reads_lab_tracks_unlisted"]
links <- rbindlist(lapply(unlisted$file, function(path) {
  lines <- readLines(path, warn = FALSE)
  call <- grep("^Rscript .*preprocess_k119ub_.*[.]R", lines)
  if (length(call) != 1L) stop("Inspect launcher ", path)
  script <- sub("^.*/(preprocess_k119ub_[A-Za-z_]+[.]R).*", "\\1", lines[call])
  linked <- manual[basename(file) == script]
  if (nrow(linked) != 1L) stop("Inspect possible source match for ", path)
  input <- lines[grepl("^(CTRL|MUT)_BW=", lines)]
  stopifnot(length(input) == 2L, all(grepl("H2AK119ub_(ctrl|mut)_merged[.]bw", input)))
  data.table(launcher = path, line = call, script, documented_as = linked$id,
             candidate = linked$file, ctrl_and_mut = paste(basename(gsub('"', '', input)), collapse = "|"))
}))
print(links[, .(script, documented_as, line)])
fwrite(links, file.path(out, "launchers.tsv"), sep = "\t")
cat("These filename matches identify the intended script, without verifying the original cluster path.\n")
