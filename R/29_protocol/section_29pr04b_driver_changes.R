# 29_protocol/section_29pr04b_driver_changes.R
# Which sample boundaries and analyses changed as the reconstruction instructions evolved?
# Unit    one saved source edition and one phase in its proposed order
# Inputs  16 historical driver files, final rebuild.sh and 29pr01 hashes
# Outputs versioned phases, explicit additional options and changed lines without running the drivers
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr04b_driver_changes.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
inventory <- fread(file.path(out, "sync.tsv"))
rebuild <- function(name) file.path("earlier/rebuild", paste0(name, ".sh"))
editions <- c(rebuild(c("initial", "before_history")), "earlier/closeout/rebuild.sh",
              rebuild(c("before_source_recount", "before_profile_proofs", "before_directory_check",
                        "before_endpoint_mask", "before_endpoint_review", "before_published_scale",
                        "before_figure8", "before_normal_site_qc", "before_source_rows", "before_esc_final")),
              "earlier/rebuild/ev_joint.bash", rebuild(c("before_source_plot", "normal_figures_complete")),
              "code/rebuild.sh")
changes <- c(
  "First serial instructions",
  "Add marker, DNA, position and within-gene comparisons",
  "Add history, complete profiles, reference settings and alternate ESC limits",
  "Restrict paired references to observed cohorts and make ub and complete optional",
  "Add independent source recount, refit and telomere restriction",
  "Audit normal and EV profiles",
  "Name both DiffBind software checks",
  "Add endpoint-restricted counts",
  "Add endpoint refit",
  "Recover the published normal-signal scale",
  "Add the normal age figure",
  "Check sites in the normal age panel",
  "Include source worksheet identities",
  "Add the first joint EV contrast",
  "Require both EV H3K27me3 pairs for the joint contrast",
  "Add the source worksheet figure",
  "Final copy")

# 1. Read phase names from the serial list, preserving order. Additional
# recognized sections do not become part of that list just because the
# branch remains in the file. In particular, ub and complete become
# conditional when the available ESC and paired-reference sets change.
phase_list <- function(path, version) {
  text <- readLines(path)
  i <- grep("^seq_stages=", text)
  j <- grep("^case .*mode.* in$", text)
  if (length(i) != 1L || length(j) != 1L || j <= i) stop("Inspect driver ", path)
  listing <- paste(trimws(text[i:(j - 1L)]), collapse = " ")
  order <- strsplit(sub("[)]$", "", sub("^seq_stages=[(]", "", listing)), " +")[[1]]
  branches <- grep("^[a-z0-9_]+[)]$", text, value = TRUE)
  names <- setdiff(sub("[)]$", "", branches), "help")
  if (anyDuplicated(order) || !all(order %in% names)) stop("Unknown phase in ", path)
  data.table(version, phase = names, sequence = match(names, order), default = names %in% order)
}
phases <- rbindlist(lapply(seq_along(editions), function(i) phase_list(file.path(original, editions[i]), i)))
versions <- data.table(version = seq_along(editions), source = editions, change = changes)
versions[, sha256 := inventory$sha256[match(source, inventory$path)]]
versions[, duplicate_of := match(sha256, sha256)]
versions[version == duplicate_of, duplicate_of := NA_integer_]
versions[phases[, .(included = sum(default), optional = sum(!default)), by = version],
         on = "version", c("included", "optional") := list(i.included, i.optional)]
print(versions[, .(version, change, included, optional, duplicate_of)])
stopifnot(!anyNA(versions$sha256))
fwrite(versions, file.path(out, "driver_versions.tsv"), sep = "\t", na = "NA")
fwrite(phases, file.path(out, "driver_phases.tsv"), sep = "\t", na = "NA")

# 2. A one-line change to a condition may matter despite no change in
# the number of commands. Keep the literal before and after lines,
# including the guard added to the two-pair EV comparison.
read_driver <- function(i) readLines(file.path(original, editions[i]))
difference <- function(i) {
  earlier <- read_driver(i - 1L)
  later <- read_driver(i)
  # Compare occurrences within a phase. Preserve repeated calls and
  # distinguish identical statements used in distinct phases.
  rows <- function(text) {
    labels <- grep("^[a-z0-9_]+[)]$", text)
    phase <- c("definitions", sub("[)]$", "", text[labels]))
    d <- data.table(phase = phase[findInterval(seq_along(text), labels) + 1L],
                    line = seq_along(text), statement = text)
    d[, occurrence := seq_len(.N), by = .(phase, statement)]
    d[nzchar(trimws(statement))]
  }
  a <- rows(earlier)
  b <- rows(later)
  key <- c("phase", "statement", "occurrence")
  dropped <- a[!b, on = key]
  added <- b[!a, on = key]
  dropped[, action := "removed"]
  added[, action := "added"]
  delta <- rbind(dropped, added)
  delta[, version := i]
  delta
}
differences <- rbindlist(lapply(2:nrow(versions), difference))
print(differences[version == 15L & grepl("COVERAGE|ev_compare", statement),
                  .(action, phase, line, statement)])
fwrite(differences, file.path(out, "driver_line_changes.tsv"), sep = "\t")
cat(nrow(versions), "recorded drivers with", uniqueN(versions$sha256),
    "distinct file hashes. Saved in", out, "\n")
