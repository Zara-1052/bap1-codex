# 94_claims/section_94q17_manifest_revisions.R
# Which inputs and figure definitions changed in the documentation revision?
# Unit    An inserted, deleted or preserved line in one of the seven files
# Inputs  Archived pre-edit files, the seven docfix diffs and the stored Git versions
# Outputs 94_claims/tables/records/ with exact edit spans, scope and manifest field checks
# From research/R run   Rscript 94_claims/section_94q17_manifest_revisions.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
out <- "94_claims/tables/records"
docfix <- "../reviews/opus_audit/docfix"
diffs <- list.files(file.path(docfix, "diffs"), pattern = "[.]diff$", full.names = TRUE)
before <- "f00e3b7"
after <- "0de7162"
stopifnot(length(diffs) == 7L)

# 94q17.1  Apply one recorded edit in memory
# A line beginning with a space must agree in both versions. A minus
# line removes only the indicated old line and a plus line inserts one.
reconstruct <- function(path) {
  diff <- readLines(path, encoding = "UTF-8")
  key <- sub("\t.*", "", substring(diff[1:2], 5))
  earlier <- readLines(file.path("..", key[1]), encoding = "UTF-8")
  starts <- grep("^@@ -", diff)
  ends <- c(starts[-1] - 1L, length(diff))
  kept <- character()
  cursor <- 1L
  edits <- list()
  for (i in seq_along(starts)) {
    header <- diff[starts[i]]
    bounds <- as.integer(regmatches(header, gregexpr("[0-9]+", header))[[1]])
    stopifnot(length(bounds) == 4L, bounds[1] >= cursor)
    if (bounds[1] > cursor) kept <- c(kept, earlier[cursor:(bounds[1] - 1L)])
    stopifnot(length(kept) + 1L == bounds[3])
    cursor <- bounds[1]
    for (line in diff[(starts[i] + 1L):ends[i]]) {
      instruction <- substr(line, 1, 1)
      text <- substring(line, 2)
      if (!instruction %in% c("-", "+", " ")) stop("Unexpected hunk marker in ", path)
      if (instruction != "+" && !identical(earlier[cursor], text)) {
        print(data.frame(file = key[2], index = cursor, original = earlier[cursor], patch = text))
        stop("Original wording did not match the deletion")
      }
      if (instruction != " ") {
        edits[[length(edits) + 1L]] <- data.frame(file = key[2], hunk = i, marker = instruction,
           previous = cursor, revised = length(kept) + 1L,
           first_field = if (endsWith(key[2], ".tsv")) sub("\t.*", "", text) else NA_character_)
      }
      if (instruction != "-") kept <- c(kept, text)
      if (instruction != "+") cursor <- cursor + 1L
    }
    stopifnot(cursor == bounds[1] + bounds[2], length(kept) == bounds[3] + bounds[4] - 1L)
  }
  if (cursor <= length(earlier)) kept <- c(kept, earlier[cursor:length(earlier)])
  old_object <- archive_copy(before, key[2])
  new_object <- archive_copy(after, key[2])
  written <- tempfile()
  writeLines(kept, written, useBytes = TRUE)
  hashes <- unname(tools::md5sum(c(old_object, file.path("..", key[1]), new_object, written)))
  summary <- data.frame(file = key[2], before = length(earlier), after = length(kept),
    hunks = length(starts), previous_md5 = hashes[1], copy_md5 = hashes[2],
    revised_md5 = hashes[3], assembled_md5 = hashes[4])
  list(summary = summary, changes = bind_rows(edits))
}
first <- reconstruct(diffs[grepl("/inputs[.]tsv[.]diff$", diffs)])
print(first$changes)
files <- lapply(diffs, reconstruct)
scope <- bind_rows(lapply(files, "[[", "summary"))
changes <- bind_rows(lapply(files, "[[", "changes"))
print(select(scope, file, before, after, hunks))
if (any(scope$previous_md5 != scope$copy_md5 | scope$revised_md5 != scope$assembled_md5)) {
  print(filter(scope, previous_md5 != copy_md5 | revised_md5 != assembled_md5))
  stop("A pre-edit copy or reconstructed document differs from the archived object")
}
write_review(scope, file.path(out, "revision_scope.tsv"))
write_review(changes, file.path(out, "edited_lines.tsv"))

# 94q17.2  Check the boundaries and widths of the two tab-delimited manifests
# Blank fields and altered column counts could shift the identity of an
# input even if the row count were correct.
manifest <- function(file, prefix) {
  path <- archive_copy(prefix, file)
  raw <- readBin(path, "raw", n = file.size(path))
  z <- rawToChar(raw)
  stopifnot(validUTF8(z))
  lines <- strsplit(z, "\n", fixed = TRUE)[[1]]
  fields <- strsplit(paste0(lines, "\tEND"), "\t", fixed = TRUE)
  width <- lengths(fields) - 1L
  incomplete <- vapply(fields, function(x) any(!nzchar(trimws(x))), TRUE)
  if (any(width != width[1] | incomplete)) {
    i <- which(width != width[1] | incomplete)[1]
    print(data.frame(file, line = i, width = width[i], text = lines[i]))
    stop("Inspect manifest structure")
  }
  data.frame(file, prefix, fields = width[1], records = length(lines) - 1L,
             CR_bytes = sum(raw == as.raw(13)), final_newline = tail(raw, 1) == as.raw(10),
             empty = sum(incomplete))
}
manifests <- c("manifests/inputs.tsv", "manifests/retained_files.tsv")
shape <- bind_rows(lapply(manifests, function(file) {
  bind_rows(manifest(file, before), manifest(file, after))
}))
print(shape)
write_review(shape, file.path(out, "manifest_shapes.tsv"))

# 94q17.3  Keep later wording changes distinct from the original documentation pass
# Recheck the verifier's two independent diff copies against the actual patch.
copied <- list.files(file.path(docfix, "verify/diffs"), full.names = TRUE, pattern = "[.]diff$")
duplicate <- data.frame(file = basename(copied), original = unname(tools::md5sum(file.path(docfix, "diffs", basename(copied)))),
                        verifier_copy = unname(tools::md5sum(copied)))
stopifnot(nrow(duplicate) == 2L, all(duplicate$original == duplicate$verifier_copy))
write_review(duplicate, file.path(out, "repeated_diffs.tsv"))
cat("Saved edit and field boundaries in", out, "\n")
