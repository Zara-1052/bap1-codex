# 29_protocol/section_29pr01_study_inputs.R
# Which files support the Polycomb measurements and which belong only to the record of execution?
# Unit    one file in the Polycomb study or its separate retained input collection
# Inputs  the original study and BAP1_WORK/retained/polycomb on EC2
# Outputs fresh SHA-256 inventories with component, file size and explicit exclusion counts
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr01_study_inputs.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
retained <- file.path(work, "retained/polycomb")

# 1. Keep original analysis inputs and published results separate.
# Exclude the historical inventories themselves, bytecode, logs and
# preflight records from the study manifest. Verify their contents
# separately in later sections.
inventory_paths <- function(root, group) {
  paths <- list.files(root, all.files = TRUE, recursive = TRUE, include.dirs = FALSE)
  component <- sub("/.*", "", paths)
  nested <- grepl("/", paths)
  component[!nested] <- "top_level"
  result <- data.table(tree = group, path = paths, component)
  result[, exclusion := fcase(
    grepl("(^|/)__pycache__/", path), "bytecode",
    tree == "sync" & startsWith(path, "results/records/"), "derived index",
    tree == "sync" & component %in% c("logs", "preflight"), "execution history",
    default = "included")]
  # Match the component-by-component order used in the recorded index.
  result[order(gsub("/", "\001", path, fixed = TRUE), method = "radix")]
}
study <- inventory_paths(original, "sync")
inputs <- inventory_paths(retained, "retained")
roster <- rbind(study, inputs)
selection <- roster[, .N, by = .(tree, exclusion)]
print(selection)
fwrite(selection, file.path(out, "inventory_rules.tsv"), sep = "\t")
if (!nrow(inputs)) stop("No retained files under ", retained)

# 2. Check the entire file before and after hashing. GNU stat retains
# nanosecond timestamps. Do not accept a link or a changed file as a
# stable record. Hash bytes as stored, including any gzip container.
file_stamp <- function(files) {
  blocks <- split(files, ceiling(seq_along(files) / 100))
  unlist(lapply(blocks, function(batch) {
    result <- system2("stat", c("-c", shQuote("%s %y"), "--", shQuote(batch)), stdout = TRUE)
    if (!is.null(attr(result, "status")) || length(result) != length(batch)) stop("Inspect file metadata")
    result
  }), use.names = FALSE)
}
inventory <- function(paths, root) {
  rows <- paths[exclusion == "included", !"exclusion"]
  files <- file.path(root, rows$path)
  links <- Sys.readlink(files)
  if (any(nzchar(links))) stop("Unexpected link ", files[which(nzchar(links))[1]])
  start <- file_stamp(files)
  bytes <- as.numeric(sub(" .*", "", start))
  digests <- vapply(files, function(path) digest::digest(file = path, algo = "sha256"), "")
  finish <- file_stamp(files)
  if (!identical(start, finish)) stop("File changed during read ", files[which(start != finish)[1]])
  rows[, c("nbytes", "sha256") := list(bytes, unname(digests))]
  rows
}
study_files <- inventory(study, original)
print(study_files[, .(files = .N, bytes = sum(nbytes)), by = component])
fwrite(study_files, file.path(out, "sync.tsv"), sep = "\t")
retained_files <- inventory(inputs, retained)
print(retained_files[, .(files = .N, bytes = sum(nbytes)), by = component])
fwrite(retained_files, file.path(out, "retained.tsv"), sep = "\t")
cat(nrow(study_files), "study files and", nrow(retained_files), "input files inventoried in", out, "\n")
