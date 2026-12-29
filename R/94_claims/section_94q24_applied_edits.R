# 94_claims/section_94q24_applied_edits.R
# How did the applied corrections differ from the recommendations?
# Unit    A revised report line or table row, identified by its original location
# Inputs  94q23 matched recommendations and the dated report versions from 94q01
# Outputs 94_claims/tables/final/ with application details, later edits and unmatched wording
# From research/R run   Rscript 94_claims/section_94q24_applied_edits.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
out <- "94_claims/tables/final"
instructions <- read.delim(file.path(out, "recommendations.tsv"), comment.char = "", quote = "\"",
                           colClasses = "character", na.strings = NULL)
versions <- read.delim("94_claims/tables/records/versions.tsv")
codes <- setNames(versions$prefix, versions$step)
files <- unique(instructions$file)

# 94q24.1  Apply the reviewed recommendations to in-memory text
# Row S06 has an unchanged fragment. Its only effect comes from deleting
# the intervening blank line. R14b removes the repeated memory-file label.
apply_edits <- function(file) {
  before <- archive_lines(codes["final_read"], file)
  changes <- instructions[instructions$file == file, ]
  lines <- before
  for (i in seq_len(nrow(changes))) {
    item <- changes[i, ]
    j <- as.integer(item$line)
    if (!grepl(item$quote, lines[j], fixed = TRUE)) stop("Quote lost at ", item$id)
    lines[j] <- sub(item$quote, item$selected, lines[j], fixed = TRUE)
  }
  separate <- as.integer(changes$line[changes$kind == "join table rows"])
  if (length(separate)) {
    stopifnot(length(separate) == 1L, !nzchar(lines[separate - 1L]),
              startsWith(lines[separate - 2L], "|"), startsWith(lines[separate], "|"))
    lines <- lines[-(separate - 1L)]
  }
  lines
}
candidate <- setNames(lapply(files, apply_edits), files)

# 94q24.2  Compare the intended text with the application commit
# Differences identify additional author decisions. The exact candidate
# is retained as a digest, not written over an original document.
inspect_application <- function(file) {
  expected <- candidate[[file]]
  measured <- archive_lines(codes["changes"], file)
  stopifnot(length(measured) == length(expected))
  changed <- which(expected != measured)
  old <- paste0(paste(expected, collapse = "\n"), "\n")
  new <- paste0(paste(measured, collapse = "\n"), "\n")
  hash <- function(x) digest::digest(x, algo = "md5", serialize = FALSE)
  data.frame(file, lines = length(measured), candidate_md5 = hash(old), applied_md5 = hash(new),
             other_changes = length(changed))
}
audit <- bind_rows(lapply(files, inspect_application))
difference <- bind_rows(lapply(files, function(file) {
  original <- candidate[[file]]
  applied <- archive_lines(codes["changes"], file)
  i <- which(original != applied)
  if (!length(i)) return(NULL)
  data.frame(file, line = i, proposed = original[i], used = applied[i])
}))
print(audit)
print(select(difference, file, line))
write_review(audit, file.path(out, "application.tsv"))
write_review(difference, file.path(out, "additional_changes.tsv"))

# 94q24.3  Follow each phrase through later revisions
# Literals can be superseded by another correction. Compare both the
# original and revised wording separately, without a substring match
# to the empty replacement on a deletion row.
versions_to_compare <- c("final_first", "final_read", "before_changes", "changes", "last_report")
presence <- bind_rows(lapply(versions_to_compare, function(step) {
  bind_rows(lapply(files, function(file) {
    text <- paste(archive_lines(codes[step], file), collapse = "\n")
    x <- instructions[instructions$file == file, ]
    count <- function(query) vapply(query, function(s) {
      if (!nzchar(s)) return(NA_integer_)
      j <- gregexpr(s, text, fixed = TRUE)[[1]]
      if (j[1] < 0L) 0L else length(j)
    }, integer(1), USE.NAMES = FALSE)
    data.frame(id = x$id, file, step, original = count(x$quote), recommended = count(x$selected))
  }))
}))
print(filter(presence, step == "changes", is.na(recommended) | recommended != 1 | original != 0))
write_review(presence, file.path(out, "wording_by_version.tsv"))
cat("Saved the application comparison and later wording checks in", out, "\n")
