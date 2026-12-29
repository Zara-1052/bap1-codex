# Rscript verification/contacts/check_94q41_sources.R
# Verify or capture original source fingerprints. The retained lists are
# read-only analysis inputs. Archived partial programs live as text in
# verification. Neither links nor track measurements require scratch.
suppressPackageStartupMessages(library(data.table))
out <- "verification/contacts/94q41"
data <- "94_claims/inputs"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(data, recursive = TRUE, showWarnings = FALSE)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
earlier <- file.path(work,"scratch/opus_audit_aborted_first_launch")
checks <- file.path(earlier,"research_folders/factcheck")
partial <- file.path(earlier,"scratch_folders")
prior <- file.path(work,"scratch/claude-1000/-data2-codex",
  "4632e8ff-15b6-45b6-9a22-f3e59eb1bde7/scratchpad")
paths <- c(file.path(checks, c("check_links.py","links.tsv","links_summary.log")),
           file.path(partial,"offset_marks",c("probe.py","bw_index.tsv")),
           file.path(partial,"provenance/igg_files.txt"),
           file.path(earlier,c("research_folders","scratch_folders"),"snp_blocks/.w"),
           file.path(prior,c("links.py","linkcheck.py")))
outputs <- c(file.path(out,c("check_links.py.txt","links.tsv","links_summary.log","probe.py.txt")),
             file.path(data,c("bw_index.tsv","igg_files.txt")), NA_character_,NA_character_,
             file.path(out,c("links.py.txt","linkcheck.py.txt")))
hash <- function(file) digest::digest(file=file,algo="sha256")
if (all(file.exists(paths))) {
  for (i in which(!is.na(outputs))) {
    if (!file.exists(outputs[i])) stopifnot(file.copy(paths[i],outputs[i],overwrite=FALSE))
    stopifnot(hash(outputs[i]) == hash(paths[i]))
  }
  records <- data.frame(path = paths, bytes = file.size(paths),
    timestamp = format(file.mtime(paths),"%Y-%m-%d %H:%M:%S", tz="UTC"),
    sha256 = vapply(paths, hash, ""), copy = outputs)
  stopifnot(all(records$bytes[is.na(outputs)] == 0))
  fwrite(records,file.path(out,"source_files.tsv"),sep="\t",na="NA")
  archived <- lapply(c("research_folders", "scratch_folders"), function(name) {
    entries <- list.dirs(file.path(earlier,name),recursive=FALSE,full.names=FALSE)
    data.table(root=name, entry=entries)
  })
  entries <- rbindlist(archived)
  stopifnot(identical(archived[[1]]$entry, archived[[2]]$entry))
  fwrite(entries,file.path(out,"folders.tsv"),sep="\t")
} else {
  records <- fread(file.path(out,"source_files.tsv"))
  stopifnot(all(records$bytes[is.na(records$copy)] == 0L))
  copied <- subset(records, !is.na(copy))
  stopifnot(all(copied$sha256 == vapply(copied$copy, hash, "")))
  entries <- fread(file.path(out,"folders.tsv"))
  cat("Checking archived copy fingerprints only. Original private scratch is unavailable.\n")
}
print(records[, c("sha256","copy")])
print(entries[, .N, by=root])
cat("Source inventory and historical attachment checks complete.\n")
