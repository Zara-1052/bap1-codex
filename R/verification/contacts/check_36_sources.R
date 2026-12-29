# Rscript verification/contacts/check_36_sources.R
# Read all identified source and result versions, without writing in
# their directories. Retained map files are reference comparisons only.
source("verification/contacts/compare.R")
investigation <- "../investigations/architecture"
root <- "/data2/codex"
catalog <- list(inputs = root, retained = file.path(root, "work/retained/architecture"), hashes = investigation)
manifests <- list()
for (group in names(catalog)) {
    inventory <- fread(file.path(investigation, "results", paste0(group, ".tsv")))
    paths <- file.path(catalog[[group]], inventory$path)
    inventory[, `:=`(group = group, present = file.exists(paths), bytes_now = file.size(paths))]
    inventory[, sha_now := vapply(paths, function(path) {
        if (file.exists(path)) digest::digest(file = path, algo = "sha256") else ""
    }, "")]
    inventory[, equal := present & bytes_now == bytes & sha_now == sha256]
    manifests[[group]] <- inventory
    cat(group, sum(inventory$equal), "of", nrow(inventory), "same bytes\n")
}
files <- rbindlist(manifests, use.names = TRUE)
print(files[equal == FALSE, .(group, path, bytes, bytes_now)])
write_precise(files, "verification/contacts/36_sources.tsv")
prefix <- file.path(root, "work/scratch/architecture/part")
history <- fread(file.path(investigation, "results/archive_members.tsv.gz"))
cat("Archive members excluding bulk", history[in_s4 == TRUE, .N],
    "all recorded members", nrow(history), "\n")
stream <- file.path(investigation, "logs", c("stream_initial.log","stream.log"))
expected <- "bb3faab1b0d77ddeb71ba43c24e518739f2421135c12ed8970146d4fda7c633f"
stopifnot(all(vapply(stream, function(f) any(grepl(expected, readLines(f), fixed = TRUE)), TRUE)))
info <- data.table(partial_file = basename(prefix), bytes = file.size(prefix),
             sha256 = digest::digest(file = prefix, algo = "sha256"),
             archived_bytes = 29511305995, historical_stream_sha = expected)
write_precise(info, "verification/contacts/36_stream.tsv")
stopifnot(all(files$equal))
